"""Core nascent-chain MD machinery (``topo.csp.core``).

This module holds the **per-length / per-stage molecular-dynamics building blocks**
for protein synthesis — the foundation that the higher-level runners build
on. It is a *library*, not a runner: it exposes no CLI and no outer loop.

Its consumers are:

* :mod:`topo.csp.protocol` — the O'Brien Continuous Synthesis Protocol (CSP), which
  calls :func:`run_length` three times per residue (one per kinetic sub-stage), and
* the ``topo-cylinder`` runner (:mod:`topo.csp.cylinder`), which reuses these blocks
  with the ribosome modelled as an analytic cylinder.

(The standalone fixed-rate elongation runner — ``run_elongation`` / the
``topo-elongate`` CLI — was removed: a fixed per-residue step count is not a
physically meaningful synthesis model. Use CSP (``topo-csp``) for codon-resolved
kinetics.)

The central primitive is :func:`run_length`, which builds, seeds, restrains, runs
and finalizes **one length-``L`` segment** of nascent-chain MD:

1. **Build** the length-``L`` TOPO model on native residues ``1..L`` (bonds,
   angles, torsions, Yukawa, contacts), injecting the precomputed ``L x L`` contact
   subset instead of recomputing (``buildCoarseGrainModel(precomputed_contacts=...)``).
2. **Seed coordinates.** ``L == L0``: lay residues ``1..L0`` extended along the
   tunnel axis (+x) from the P-anchor, one CG bond length apart. ``L > L0``:
   residues ``1..L-1`` from the previous segment's final structure; the new residue
   ``L`` at the optimal A-site target (one equilibrium peptide bond from residue L-1).
3. **Restrain only residue ``L``** (the current C-terminus) to a chosen anchor with
   a harmonic ``CustomExternalForce`` (``k = restraint_k``).
4. **Minimize**, draw Boltzmann velocities at ``ref_t``, **run the requested step
   count** under the per-stage *stability guard* (see :data:`STABILITY_POTE_LIMIT_KJ`),
   write the per-segment outputs, and return the final NASCENT coordinates to seed
   the next segment.

Contacts are precomputed **once** on the full native PDB (:func:`precompute_contacts`);
STRIDE / heavy-atom analysis are never re-run per length. The optional rigid ribosome
scenery and tunnel wall are wired up via :mod:`topo.csp.ribosome`. Build / setup /
finalize are reused from :mod:`topo.engine`.
"""
from __future__ import annotations

import math
import os
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional, Tuple

import numpy as np
import openmm as mm
from openmm import unit

import topo
from topo import engine
from topo.core.system import system as TopoSystem
from topo.csp.ribosome import (Ribosome, load_ribosome, append_ribosome,
                                       append_flexible_l24_loop, nonbonded_method,
                                       add_trna_tether, add_tunnel_wall,
                                       TRNA_TETHER_BOND_NM,
                                       TUNNEL_WALL_K)
from topo.parameters.beads import make_registry
from topo.utils.nonbonded import build_nonbonded_interaction, pair_lambdas

# --- console verbosity -----------------------------------------------------
# Continuous synthesis runs ~3 short MD stages per residue, so the per-stage
# banners (build block, "chains=...", "Running simulation...", "[tracking]...",
# "Minimizing...", "Wrote last...", "Finished in...") add up to tens of lines per
# amino acid. By default we print one concise summary line per stage instead.
# Set TOPO_CSP_VERBOSE=1 to restore the full per-stage detail (e.g. when debugging
# a single length). Stability-guard warnings are always printed regardless.
VERBOSE = os.environ.get("TOPO_CSP_VERBOSE", "").strip().lower() in ("1", "true", "yes", "on")


def _vprint(*args, **kwargs) -> None:
    """print() only when TOPO_CSP_VERBOSE is set (see :data:`VERBOSE`)."""
    if VERBOSE:
        print(*args, **kwargs)


# --- physical constants / conversions -------------------------------------
# CG protein bond length (nm); cold-start beads are laid one bond length apart so
# no bond is pre-stretched (matches model_parameters['topo']['bond_length_protein']).
CG_BOND_LENGTH_NM = 0.381
# Tunnel / exit axis: the working ribosome is X-aligned (oriented by the
# assets/csp/prepare_ribosome pipeline), so the chain extrudes toward +x.
TUNNEL_AXIS = np.array([1.0, 0.0, 0.0])
# Every harmonic term of TOPO is E = 1/2 k x^2. O'Brien's constants are printed for E = K x^2,
# so k = 2 K here.
# Default C-terminus position-restraint force constant, in kJ/mol/nm^2:
# 2 * 200 kcal/mol/A^2 * 418.4. Used only in the non-tether (position-restraint) mode.
RESTRAINT_K_KJ = 167360.0

# --- per-stage stability guard --------------------------------------------
# The seeded structure is integrated at a 15 fs timestep with flexible (un-
# constrained) bonds. For a few configurations -- when a newly formed native
# contact introduces a stiff Go well -- 15 fs is too large and the dynamics diverge
# (potential energy -> ~1e13 kJ/mol), corrupting that stage's trajectory frames.
# O'Brien's reference v6 avoids this with rigid AllBonds constraints; topo keeps
# flexible bonds (needed to seed
# the far-placed new residue at the A-site) and instead detects a diverging stage
# and re-runs it with a halved timestep and proportionally more steps -- which
# preserves the physical in-vivo dwell time (dwell = n_steps * dt) exactly while
# stabilising the integration. Up to STABILITY_MAX_ATTEMPTS halvings are tried
# (dt -> dt/2^k). A finite, physically sane CG stage has |PotE| of order 1e1-1e4
# kJ/mol, so the 1e9 limit cleanly separates "diverged" from "fine" with margin.
STABILITY_POTE_LIMIT_KJ = 1.0e9
STABILITY_MAX_ATTEMPTS = 6


# --------------------------------------------------------------------------
# Optimal PTC restraint-target geometry (step 2 -- equilibrium-bond seeding)
# --------------------------------------------------------------------------
# All quantities here are in OpenMM default units: length nm, energy kJ/mol, angle rad.
# O'Brien resting-geometry restraint parameters (continuous_synthesis_v6.py), in nm:
#   aminoacyl/peptidyl-tRNA bond lengths + the equilibrium peptide bond.
_PTC_D_A_NM, _PTC_D_P_NM = 0.427, 0.476        # tRNA bond lengths (nm; O'Brien 4.27/4.76 A)
_PTC_PEPTIDE_NM = 0.381                          # equilibrium peptide bond (nm; 3.81 A)
# Orienting-angle / improper force constant, E = 1/2 k x^2: 2 * O'Brien's 25 kcal/mol/rad^2.
_PTC_ANGLE_K_KJ = 2.0 * 25.0 * 4.184             # = 209.2 kJ/mol/rad^2
# Excluded volume of this placement only: O'Brien's 12-10-6 with 0.000132 kcal/mol. The dynamics use
# the Ashbaugh-Hatch form; the 12-10-6 is kept here so that the target points stay the same.
_PTC_EPS_KJ = 0.000132 * 4.184


def _ptc_bead_index(ribo, segid: str, resid: int, name: str) -> int:
    """Index of one named ribosome bead in a :class:`Ribosome` (or raise)."""
    for i in range(ribo.n):
        if ribo.segids[i] == segid and ribo.resids[i] == resid and ribo.names[i] == name:
            return i
    raise ValueError(f"ribosome bead {segid}:{resid}@{name} not found.")


# Only ribosome beads this close (nm) to the R bead of one of the two tRNAs are used to find the PTC
# targets, which lie within 0.5 nm of these beads. The rest adds almost nothing to the excluded
# volume, and summing over it took minutes with a whole 80S.
PTC_BEAD_RANGE_NM = 3.0
# So many of the best ends of the search for the PTC targets are refined.
_PTC_REFINE = 12


def optimal_ptc_targets(ribo, *, aa_rmin_2_nm: float = 0.5,
                        n_starts: int = 60, bead_range_nm: float = PTC_BEAD_RANGE_NM
                        ) -> Tuple[np.ndarray, np.ndarray]:
    """Optimal A-site / P-site C-terminus restraint **target points** (nm).

    Returns ``(a_target, p_target)`` -- two **fixed points in space** (nm; NOT bonds;
    the CSP path restrains the C-terminus to a fixed point via
    :func:`add_cterm_restraint`) that sit exactly one peptide bond
    (``_PTC_PEPTIDE_NM`` = 0.381 nm) apart and clear of the ribosome excluded volume.
    Seeding the new residue at ``a_target`` while the previous residue rests at
    ``p_target`` makes the always-present peptide bond start at its equilibrium
    length, so a rigid ``AllBonds`` constraint seeds/minimizes cleanly at 15 fs and
    the dt-halving stability guard is not triggered.

    The points are found (all in OpenMM units: nm, kJ/mol, rad) by minimizing the soft
    O'Brien restraint energy -- the **A/P tRNA bonds** (``_PTC_D_A_NM`` / ``_PTC_D_P_NM``,
    harmonic ``kb = RESTRAINT_K_KJ``) and orienting **angles/improper**
    (``_PTC_ANGLE_K_KJ``; ``continuous_synthesis_v6.py``) -- plus the ribosome
    ``eps*(Rmin/r)^12`` excluded volume (``eps = _PTC_EPS_KJ``,
    ``Rmin_ij = (Rmin/2)_AA + (Rmin/2)_bead`` sum rule), subject to:

    - the **peptide bond** as the only **hard** distance constraint
      (``_PTC_PEPTIDE_NM`` = 0.381 nm -- it is topo's AllBonds constraint length, so it
      must hold exactly);
    - an **exit-side inequality** keeping each point at ``x >= x`` of its tRNA R bead
      (between the tRNA and the +x exit port, not buried in the ribosome); and
    - O'Brien's two excluded-volume exclusions (new AA<->AtR:76@R, prev AA<->PtR:76@R),

    over ``n_starts`` deterministic full-sphere starts. The tRNA bond lengths are soft
    (finite-k, as in O'Brien's model), so ``|A-RA|`` / ``|P-RP|`` come out *near*
    0.427 / 0.476 nm rather than exactly -- and the solve stays feasible even on
    geometries where those distances cannot be met exactly together with the peptide bond.

    Parameters
    ----------
    ribo : Ribosome
        The parsed rigid CG ribosome (supplies the AtR/PtR 76 R/P/BR2 beads, all bead
        coordinates and the excluded-volume radii).
    aa_rmin_2_nm : float, optional
        Nascent-bead Rmin/2 (nm) used in the seed excluded-volume term, combined with the
        ribosome per-bead Rmin/2 by O'Brien's SUM rule (R = aa_rmin_2_nm + Rmin/2_ribo).
        Default 0.5 nm -- a deliberately conservative CONSTANT, *not* the simulation's
        per-residue value. In the simulation the nascent chain's non-native Rmin/2 is set
        by the Karanicolas-Brooks rule from the **native structure**, so it is
        structure-dependent: there is no universal per-residue-type radius to look up when
        seeding a not-yet-placed residue. 0.5 nm exceeds every amino acid's Rmin/2 (largest
        is TRP = 0.382 nm), so seeding against this larger radius places the new residue
        clear of the ribosome wall for *every* residue -- the peptide bond then starts near
        its equilibrium length and dt-halving blow-ups are avoided. The seed EV is thus a
        conservative **superset** of the simulation EV, not identical to it.
    n_starts : int, optional
        Number of deterministic multistart initial orientations (default 60).
    bead_range_nm : float, optional
        Ribosome beads farther than this from both tRNA R beads are left out of the excluded
        volume (default :data:`PTC_BEAD_RANGE_NM`).

    Returns
    -------
    (numpy.ndarray, numpy.ndarray)
        ``a_target`` and ``p_target``, each a ``(3,)`` coordinate in nm.
    """
    from scipy.optimize import minimize  # lazy: only needed for this geometry mode

    RB = ribo.coords_nm                                     # all bead coords (nm)
    RBr = np.asarray(ribo.Rmin_2_nm)                        # bead Rmin/2 (nm)
    iRA = _ptc_bead_index(ribo, "AtR", 76, "R"); RA = RB[iRA]
    iRP = _ptc_bead_index(ribo, "PtR", 76, "R"); RP = RB[iRP]
    PA = RB[_ptc_bead_index(ribo, "AtR", 76, "P")]
    PP = RB[_ptc_bead_index(ribo, "PtR", 76, "P")]
    U2A = RB[_ptc_bead_index(ribo, "AtR", 76, "BR2")]       # topo BR2 == O'Brien PU2
    U2P = RB[_ptc_bead_index(ribo, "PtR", 76, "BR2")]

    # Pair contact distance for the seed EV: O'Brien's SUM rule R_ij = Rmin/2_nascent +
    # Rmin/2_ribo (NOT the average 0.5*(sig_i+sig_j)) -- the same combining rule as in the
    # simulation (topo.csp.ribosome.append_ribosome). The nascent
    # Rmin/2 here is a conservative CONSTANT (aa_rmin_2_nm = 0.5 nm), NOT the simulation's
    # per-residue value: that value is the Karanicolas-Brooks Rmin/2 derived from the native
    # structure (structure-dependent -- no universal per-residue-type number to use at seed
    # time), and 0.5 nm > every AA's Rmin/2 (max TRP 0.382 nm), so the seed clears the wall
    # for every residue. Conservative superset of the sim EV, not identical.
    R_pair = aa_rmin_2_nm + RBr                              # pair contact dist (nm), sum rule
    near = np.minimum(np.linalg.norm(RB - RA, axis=1),
                      np.linalg.norm(RB - RP, axis=1)) <= bead_range_nm
    mA = near.copy(); mA[iRA] = False                       # O'Brien exclusions
    mP = near.copy(); mP[iRP] = False
    beads_A, R_A = RB[mA], R_pair[mA]
    beads_P, R_P = RB[mP], R_pair[mP]
    ka, eps = _PTC_ANGLE_K_KJ, _PTC_EPS_KJ               # kJ/mol/rad^2 , kJ/mol
    kb = RESTRAINT_K_KJ                                      # tRNA bond k of 1/2 k x^2 (kJ/mol/nm^2)

    def _ang(p, q, r):
        """Bond angle p-q-r (rad), the angle at vertex ``q``.

        Parameters
        ----------
        p, q, r : numpy.ndarray
            ``(3,)`` coordinates; ``q`` is the central (vertex) point.

        Returns
        -------
        float
            Angle in radians, in ``[0, pi]``.
        """
        u = p - q; v = r - q
        return np.arccos(np.clip(u.dot(v) / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))

    def _dih(p, q, r, s):
        """Dihedral (torsion) angle p-q-r-s (rad).

        Parameters
        ----------
        p, q, r, s : numpy.ndarray
            The four ``(3,)`` coordinates defining the torsion.

        Returns
        -------
        float
            Signed dihedral angle in radians, in ``(-pi, pi]``.
        """
        b1, b2, b3 = q - p, r - q, s - r
        n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
        m = np.cross(n1, b2 / np.linalg.norm(b2))
        return np.arctan2(m.dot(n2), n1.dot(n2))

    def _ev(pt, beads, R):                                     # excluded volume (kJ/mol)
        """O'Brien 12-10-6 excluded-volume energy of one seed point vs. the ribosome.

        Parameters
        ----------
        pt : numpy.ndarray
            ``(3,)`` seed coordinate (nm) whose burial is scored.
        beads, R : numpy.ndarray
            Coordinates and contact distances (nm) of the ribosome beads to sum over (the
            point's own tRNA R bead is excluded, per O'Brien).

        Returns
        -------
        float
            Summed excluded-volume energy (kJ/mol); minimizing it places the seed
            at the least-buried point of the actual wall.
        """
        # O'Brien 12-10-6, summed over
        # ribosome beads. Minimizing it places the seed at the least-buried point of the
        # actual wall (the -18/+4 terms give a negligible eps-deep attractive tail).
        x = R / np.linalg.norm(beads - pt, axis=1)
        return np.sum(eps * (13.0 * x ** 12 - 18.0 * x ** 10 + 4.0 * x ** 6))

    d2r = np.deg2rad
    # Only the peptide bond is a HARD equality constraint -- it is topo's AllBonds
    # constraint length, so a_target/p_target MUST be exactly 0.381 nm apart or the
    # rigid bond is seeded stretched. The two tRNA bond lengths are SOFT harmonic
    # penalties in the objective (O'Brien's bonds are finite-k harmonic, not rigid):
    # they pull the pair toward the PTC but give a little, so the result stays feasible
    # even on geometries where 0.427/0.476 cannot be met exactly. Inequality
    # constraints keep each point on the EXIT side of its tRNA R bead (x >= x_tRNA),
    # i.e. between the tRNA and the +x exit port -- never buried back in the ribosome
    # (the working ribosome is +x-aligned; see assets/csp/prepare_ribosome). Without this a
    # feasible-but-buried minimum (A behind the A-tRNA) can win on excluded volume alone.
    cons = [{"type": "eq", "fun": lambda x: np.linalg.norm(x[:3] - x[3:]) - _PTC_PEPTIDE_NM},
            {"type": "ineq", "fun": lambda x: x[0] - RA[0]},   # A.x >= A-tRNA.x (exit side)
            {"type": "ineq", "fun": lambda x: x[3] - RP[0]}]   # P.x >= P-tRNA.x (exit side)

    def _obj(x):                                            # kJ/mol
        """Total restraint energy to minimize for the A/P seed geometry.

        Sums the soft A-tRNA and P-tRNA bond penalties, the orienting
        angle/dihedral penalties about each tRNA, and the ribosome excluded
        volume of both seed points.

        Parameters
        ----------
        x : numpy.ndarray
            ``(6,)`` state vector: the A-site point ``x[:3]`` and the P-site
            point ``x[3:]`` (nm).

        Returns
        -------
        float
            Total energy (kJ/mol).
        """
        A, P = x[:3], x[3:]
        E = 0.5 * kb * (np.linalg.norm(A - RA) - _PTC_D_A_NM) ** 2     # soft A-tRNA bond
        E += 0.5 * kb * (np.linalg.norm(P - RP) - _PTC_D_P_NM) ** 2    # soft P-tRNA bond
        h = 0.5 * ka
        E += h * (_ang(A, RA, PA) - d2r(106)) ** 2 + h * (_ang(A, RA, U2A) - d2r(127)) ** 2
        E += h * (_ang(P, RP, PP) - d2r(117)) ** 2 + h * (_ang(P, RP, U2P) - d2r(130)) ** 2
        E += h * (_dih(A, RA, PA, U2A) - d2r(128)) ** 2 + h * (_dih(P, RP, PP, U2P) - d2r(-161)) ** 2
        return E + _ev(A, beads_A, R_A) + _ev(P, beads_P, R_P)

    # Deterministic full-sphere (Fibonacci) multistart over the new-residue offset
    # direction: covers out-of-plane orientations so the global minimum is found
    # robustly and unit-invariantly (a planar ring of starts misses it and makes the
    # result depend on the variable scale). The previous residue is seeded toward the
    # P-tRNA.
    ends = []
    golden = np.pi * (1.0 + 5.0 ** 0.5)
    for t in range(n_starts):
        z = 1.0 - 2.0 * (t + 0.5) / n_starts
        rho = np.sqrt(max(0.0, 1.0 - z * z))
        dirn = np.array([rho * np.cos(golden * t), rho * np.sin(golden * t), z])
        sA = RA + _PTC_D_A_NM * dirn
        sP = sA + _PTC_PEPTIDE_NM * (RP - sA) / np.linalg.norm(RP - sA)
        r = minimize(_obj, np.concatenate([sA, sP]), method="SLSQP",
                     constraints=cons, options={"maxiter": 300, "ftol": 1e-12})
        if np.all(np.isfinite(r.x)) and np.isfinite(r.fun):
            ends.append((float(r.fun), r.x))
    # SLSQP often stops before the minimum: the restraints are so stiff that the energy has a
    # narrow curved valley. On the human 60S its result was 0.5-1 A off and changed with the last
    # digits of the energy, so with the ribosome file and the TOPO version. The best ends are therefore refined without derivatives, in variables that keep
    # the peptide bond exact: A, and the direction from A to P.
    def _points(v):
        return np.concatenate([v[:3], v[:3] + _PTC_PEPTIDE_NM * v[3:] / np.linalg.norm(v[3:])])

    def _bounded(v):
        x = _points(v)
        return _obj(x) + 1e7 * (min(0.0, x[0] - RA[0]) ** 2 + min(0.0, x[3] - RP[0]) ** 2)

    best = None
    for _, x in sorted(ends, key=lambda end: end[0])[:_PTC_REFINE]:
        v, energy = np.concatenate([x[:3], (x[3:] - x[:3]) / _PTC_PEPTIDE_NM]), np.inf
        for _ in range(12):
            r = minimize(_bounded, v, method="Nelder-Mead",
                         options={"maxiter": 6000, "maxfev": 6000, "xatol": 1e-8, "fatol": 1e-8,
                                  "adaptive": True})
            v, gain, energy = r.x, energy - r.fun, r.fun
            if gain < 1e-6:
                break
        if np.isfinite(energy) and (best is None or energy < best[0]):
            best = (energy, _points(v))
    if best is None:
        raise RuntimeError("optimal_ptc_targets: no feasible restraint geometry found.")
    return best[1][:3], best[1][3:]                         # nm (already)


# --------------------------------------------------------------------------
# Anchors
# --------------------------------------------------------------------------
def read_anchor(pdb_file: str, segid: str, resid: int = 76,
                bead: str = "R") -> np.ndarray:
    """Return the coordinate (nm) of one ribosome bead, e.g. a tRNA anchor.

    Parses the (CG) ribosome PDB for the single atom whose **segID** (columns
    73-76), **residue number** and **atom name** match ``segid`` / ``resid`` /
    ``bead``. Used to pick the P-anchor (``segid='PtR'``) and A-anchor
    (``segid='AtR'``) from the truncated ribosome (both keep residue 76 — the
    truncation retains the tRNA acceptor ends). PDB coordinates are in angstrom;
    the returned vector is in nm.

    Raises
    ------
    ValueError
        If no matching atom (or more than one) is found.
    """
    matches = []
    with open(pdb_file) as fh:
        for line in fh:
            if not line.startswith(("ATOM", "HETATM")):
                continue
            name = line[12:16].strip()
            res_seq = line[22:26].strip()
            seg = line[72:76].strip()
            if name == bead and seg == segid and res_seq == str(resid):
                x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
                matches.append(np.array([x, y, z]) / 10.0)  # angstrom -> nm
    if len(matches) != 1:
        raise ValueError(
            f"expected exactly one atom (segid={segid!r}, resid={resid}, "
            f"name={bead!r}) in {pdb_file}, found {len(matches)}.")
    return matches[0]


# --------------------------------------------------------------------------
# Build-once-subset contacts
# --------------------------------------------------------------------------
def precompute_contacts(full_pdb: str,
                        domain_def: Optional[str] = None,
                        stride_output_file: Optional[str] = None
                        ) -> Tuple[np.ndarray, np.ndarray, np.ndarray, Optional[dict]]:
    """Run TOPO's contact builder once on the full native PDB (DESIGN §3.5).

    Returns ``(R_full, eps_full, rmin_2_full, idr_full)`` -- the ``N_full x N_full``
    well-position (nm) and well-depth (kJ/mol) matrices, the per-residue
    Karanicolas-Brooks collision radius ``Rmin/2`` (nm, shape ``(N_full,)``) that
    O'Brien uses as the nascent excluded-volume radius (the structure-derived ``A_i``
    values), and the disorder handle ``{'idx', 'epsilon_kj', 'model'}`` (``None`` when the
    domain_def has no ``disordered:`` section). STRIDE is run at most once here (and
    cached by :func:`build_nonbonded_interaction`); each length later reuses the
    top-left ``L x L`` block (and ``rmin_2_full[:L]``), so neither STRIDE nor the
    heavy-atom analysis is ever re-run per length.

    ``idr_full`` must be threaded through to :func:`build_length_model`. The contact
    builder applies the disorder transform whenever the domain_def carries a
    ``disordered:`` section, so dropping the handle would treat the attraction of
    disordered pairs as native contacts. Nothing would raise.
    """
    print("=" * 66)
    print("[ Precompute contacts (build-once-subset) ]")
    print("=" * 66)
    print(f"Running TOPO contact builder on full native structure: {full_pdb}")
    R_full, eps_full, rmin_2_full, idr_full = build_nonbonded_interaction(
        full_pdb, domain_def, stride_output_file, return_rmin_2=True, return_idr=True)
    print(f"  full contact matrices: {R_full.shape}; "
          f"Rmin/2 range {rmin_2_full.min():.3f}-{rmin_2_full.max():.3f} nm")
    if idr_full is not None:
        print(f"  disorder: {len(idr_full['idx'])} of {R_full.shape[0]} residues "
              f"(epsilon = {idr_full['epsilon_kj']} kJ/mol)")
    return R_full, eps_full, rmin_2_full, idr_full


# --------------------------------------------------------------------------
# Subset native structure (residues 1..L)
# --------------------------------------------------------------------------
def write_subset_structure(full_pdb: str, L: int, out_pdb: str) -> None:
    """Write a CA-only PDB of the first ``L`` residues of ``full_pdb``.

    This length-``L`` native structure supplies the bonded terms and per-residue
    mass/charge/radii for the length-``L`` build; its coordinates set the native
    contact distances and CG bond lengths only (the *simulated* coordinates come
    from the seeding scheme, not from here). Residues are taken in file order so
    particle ``i`` (``0..L-1``) corresponds to native residue ``i+1``, matching
    the ``L x L`` contact subset.

    Parameters
    ----------
    full_pdb : str
        Full native PDB of the target protein.
    L : int
        Number of N-terminal residues to keep (the current nascent length).
    out_pdb : str
        Path of the CA-only length-``L`` PDB to write.

    Returns
    -------
    None

    Raises
    ------
    ValueError
        If ``full_pdb`` has fewer than ``L`` CA atoms.
    """
    import MDAnalysis as mda  # local import: heavy, only needed for slicing

    u = mda.Universe(full_pdb)
    ca = u.select_atoms("protein and name CA")
    if len(ca) < L:
        raise ValueError(f"requested L={L} but {full_pdb} has only {len(ca)} CA atoms.")
    subset = ca[:L]
    subset.write(out_pdb)


# --------------------------------------------------------------------------
# Length-L model build (dedicated build-once-subset path)
# --------------------------------------------------------------------------
def build_length_model(sub_pdb: str, R_L: np.ndarray, eps_L: np.ndarray,
                       constraints=None, model: str = "topo",
                       *, nascent_rmin_2: np.ndarray,
                       idr: Optional[dict] = None, bead_files=None):
    """Build a length-``L`` TOPO model, injecting the ``L x L`` contact subset.

    This is the dedicated "build-once-subset" path the design anticipates
    (DESIGN §3.5 / PROMPT notes): it mirrors
    :meth:`topo.models.buildCoarseGrainModel` *exactly* — reusing the same
    :class:`topo.core.system.system` methods for bonds, angles, torsions, Yukawa
    electrostatics and per-residue mass/charge/radii — but **supplies the
    precomputed contact matrices directly** instead of recomputing them (so
    STRIDE / heavy-atom analysis are not re-run per length). PBC is off and the
    build-time large-force check is skipped (the simulated coordinates come from
    the seeding scheme and are minimized explicitly, so the native-structure
    energy is irrelevant here).

    Parameters
    ----------
    sub_pdb : str
        Length-``L`` native CA structure (bonded terms + per-residue properties).
    R_L, eps_L : numpy.ndarray
        The ``L x L`` contact well-position (nm) and well-depth (kJ/mol) blocks.
    constraints : str or None
        ``None`` (flexible harmonic bonds, default) or ``'AllBonds'`` (rigid) --
        same semantics as :meth:`buildCoarseGrainModel`.
    nascent_rmin_2 : numpy.ndarray
        Per-residue collision radius Rmin/2 (nm), length ``L``, for the nascent chain
        -- the structure-derived Karanicolas-Brooks values (Option A). Used as the
        radius of every nascent bead, toward the chain and the ribosome. This is deliberately
        **not** taken from ``model_parameters`` for folded residues (whose fixed per-AA Rmin_2
        is the rigid *ribosome* scenery value).
    idr : dict or None
        Disorder handle for **this length**: ``{'idx': ndarray, 'model': str}`` with ``idx``
        the 0-based indices of the disordered beads among the ``L`` emerged ones (the caller
        slices the full-chain mask). ``None``: no disordered bead has emerged yet, or the
        domain_def has no ``disordered:`` section.
    bead_files : str or list of str, optional
        New bead types and pair parameters, see :mod:`topo.parameters.beads`.

    Returns
    -------
    topo.core.system.system
        The built model (``.system``, ``.topology``, ``.positions`` ready to use).
    """
    _vprint("=" * 66)
    _vprint(f"[ Length-L build ] {sub_pdb}  (build-once-subset contacts)")
    _vprint("=" * 66)

    topo_model = TopoSystem(sub_pdb, model)

    # CA topology (atoms, bonds, angles) -- identical to buildCoarseGrainModel.
    topo_model.getCAlphaOnly()
    topo_model.getAtoms()
    topo_model.getBonds()
    topo_model.getAngles()

    n_ca = topo_model.n_atoms
    for nm, m in (("distance", R_L), ("energy", eps_L)):
        if m.shape != (n_ca, n_ca):
            raise ValueError(
                f"{nm} subset matrix has shape {m.shape} but the length-L model has "
                f"{n_ca} CA atoms; expected ({n_ca}, {n_ca}).")

    # Resolve the bond-constraint mode (same vocabulary as buildCoarseGrainModel).
    if constraints is None or str(constraints).strip().lower() == "none":
        use_constraints = False
    elif str(constraints).strip().lower() == "allbonds":
        use_constraints = True
    else:
        raise ValueError(f"Invalid constraints option: {constraints!r}. "
                         f"Expected 'AllBonds' or None.")
    _vprint(f"  chains={topo_model.n_chains}  CA atoms={n_ca}  "
            f"bonds={topo_model.n_bonds}  angles={topo_model.n_angles}  "
            f"bonds: {'rigid (AllBonds)' if use_constraints else 'flexible (harmonic)'}")

    if use_constraints:
        for bond in topo_model.bonds:
            topo_model.system.addConstraint(bond[0].index, bond[1].index,
                                            topo_model.bonds[bond][0])

    # Per-residue particle properties. Mass/charge are per-AA (from model_parameters).
    # The nascent excluded-volume radius is the per-residue K-B Rmin/2 (structure-derived,
    # Option A), NOT the fixed per-AA model_parameters value (that is the rigid ribosome
    # scenery radius).
    topo_model.setCAMassPerResidueType()
    topo_model.setCAChargePerResidueType()
    nascent_rmin_2 = np.asarray(nascent_rmin_2, dtype=float)
    if len(nascent_rmin_2) != n_ca:
        raise ValueError(f"nascent_rmin_2 has {len(nascent_rmin_2)} entries but L={n_ca}.")
    topo_model.setParticlesRadii(nascent_rmin_2.tolist())
    topo_model.n_protein = n_ca

    # Bonded terms.
    topo_model.setBondForceConstants()
    if not use_constraints:
        topo_model.addHarmonicBondForces()
    topo_model.addGaussianAngleForces()
    topo_model.getTorsions()
    topo_model.addPeriodicTorsionForce()

    # Native contacts come from the injected L x L subset (not recomputed); every other pair is
    # Ashbaugh-Hatch, as in buildCoarseGrainModel. No PBC for the nascent-chain runs.
    topo_model.rmin_matrix = R_L
    topo_model.energy_matrix = eps_L
    disordered = set() if idr is None else {int(i) for i in idr['idx']}
    kinds = ['idr' if i in disordered else 'folded' for i in range(n_ca)]
    if disordered:
        _vprint(f"  disorder: {len(disordered)} IDR bead(s), {n_ca - len(disordered)} folded")
    topo_model.addNativeContactForce(R_L, eps_L, [i for i in range(n_ca) if i not in disordered],
                                     use_pbc=False)
    topo_model.addYukawaForces(use_pbc=False)
    topo_model.addAshbaughHatchForce(
        [a.residue.name for a in topo_model.atoms], kinds, make_registry(bead_files=bead_files),
        pair_lambdas(None if idr is None else idr['model']), use_pbc=False)

    # Assemble the OpenMM System. Skip the large-force check (native-structure
    # energy is irrelevant; the seeded structure is minimized explicitly later).
    topo_model.createSystemObject(minimize=False, check_bond_distances=True,
                                  check_large_forces=False)
    return topo_model


# --------------------------------------------------------------------------
# Coordinate seeding
# --------------------------------------------------------------------------
# Cold-start chains are laid out as a planar zig-zag about the tunnel axis. A
# perfectly collinear chain makes every bond angle exactly 180 degrees, where the
# angle-force gradient is singular (-> NaN on the first minimization step). The
# zig-zag is built at theta_beta, the extended basin of the double-Gaussian angle
# potential, rather than at an arbitrarily small amplitude: successive beads advance
# COLD_START_ADVANCE_NM along the axis and alternate COLD_START_OFFSET_NM across it.
# The two components are the legs of one bond, so every bond is exactly
# CG_BOND_LENGTH_NM -- the layout satisfies a bond constraint as it stands, with
# nothing for the constraint solver to displace before the first step -- and every
# bond angle starts at a minimum of the angle term. The principal axis stays on +x,
# so the chain cannot curve back onto itself or onto the ribosome (Quyen, 2026-12-29).
COLD_START_ANGLE_DEG = 130.0
_HALF_ANGLE_RAD = math.radians(COLD_START_ANGLE_DEG) / 2.0
COLD_START_ADVANCE_NM = CG_BOND_LENGTH_NM * math.sin(_HALF_ANGLE_RAD)
COLD_START_OFFSET_NM = CG_BOND_LENGTH_NM * math.cos(_HALF_ANGLE_RAD)


def cold_start_positions(L0: int, p_anchor: np.ndarray) -> np.ndarray:
    """Extended cold-start layout for the first length ``L0`` (DESIGN §2.5).

    Residues ``1..L0`` are laid along the tunnel axis (+x) from the P-anchor:
    the C-terminus (residue ``L0``) sits *at* the P-anchor and the N-terminus
    (residue 1) points toward the exit (+x). Successive residues advance
    ``COLD_START_ADVANCE_NM`` along the axis and alternate ``COLD_START_OFFSET_NM``
    across it, which holds every bond at ``CG_BOND_LENGTH_NM`` and every bond angle
    at ``COLD_START_ANGLE_DEG``, clear of the singular force at 180 degrees. Returns
    an ``(L0, 3)`` array in nm (row ``i`` = residue ``i+1``).
    """
    positions = np.empty((L0, 3))
    for i in range(L0):  # i = 0..L0-1  -> native residue i+1
        # residue L0 (i = L0-1) at offset 0 (the P-anchor); residue 1 furthest +x.
        offset = (L0 - 1 - i) * COLD_START_ADVANCE_NM
        pos = p_anchor + offset * TUNNEL_AXIS
        # Alternate across the axis so every angle sits at theta_beta, not at 180 degrees.
        pos = pos + (i % 2) * COLD_START_OFFSET_NM * np.array([0.0, 1.0, 0.0])
        positions[i] = pos
    return positions


def seed_positions(prev_final: np.ndarray, seed_point: np.ndarray) -> np.ndarray:
    """Seed length ``L`` from the previous final structure + the new residue.

    Residues ``1..L-1`` keep their coordinates from step ``L-1``'s final
    structure (``prev_final``, shape ``(L-1, 3)`` nm). The new C-terminal residue
    ``L`` is placed at ``seed_point`` -- the equilibrium-bond A-site target from
    :func:`optimal_ptc_targets` -- so the always-present peptide bond ``L-1<->L``
    starts at its equilibrium length and a rigid ``AllBonds`` build seeds/minimizes
    cleanly. Returns an ``(L, 3)`` array in nm.
    """
    new_residue = np.asarray(seed_point, dtype=float)
    return np.vstack([prev_final, new_residue[None, :]])


# --------------------------------------------------------------------------
# C-terminus restraint
# --------------------------------------------------------------------------
def warn_old_force_constant(key: str, value: float, old_default: float) -> None:
    """Warn if a control file sets a force constant to its default from before 2026-12-30.

    ``restraint_k`` and ``tunnel_k`` were the k of ``k x^2`` until then and are the k of
    ``1/2 k x^2`` now, so an old value gives half of the old stiffness.
    """
    if value == old_default:
        print(f"[warning] {key} = {value:g} is the old default, for k x^2. The energy is now "
              f"1/2 k x^2: use {2 * value:g} for the same stiffness.")


def add_cterm_restraint(system: mm.System, particle_index: int,
                        anchor_nm: np.ndarray, k: float) -> mm.Force:
    """Add a harmonic restraint pulling one particle toward a fixed anchor.

    ``U = 1/2 k ((x-x0)^2 + (y-y0)^2 + (z-z0)^2)`` via a ``CustomExternalForce``.
    Only the current C-terminus (``particle_index = L-1``) is restrained -- to the
    P-anchor -- so the tether hand-off between lengths is automatic (each rebuilt
    step restrains only its own C-terminus). ``k`` is the force constant in OpenMM
    units (kJ/mol/nm^2).

    ``k`` is a **per-particle** parameter (not a global) so this force can coexist
    with other ``CustomExternalForce``\\s that also call their global constant ``k``
    -- e.g. the tunnel wall (:func:`topo.csp.ribosome.add_tunnel_wall`). Two
    forces sharing a global parameter name with different default values is an
    OpenMM error; per-particle ``k`` avoids the clash (this combination -- position
    restraint + tunnel wall -- is what :mod:`topo.csp` uses).

    Parameters
    ----------
    system : openmm.System
        The System to add the restraint force to (modified in place).
    particle_index : int
        Index of the restrained particle (the current C-terminus, ``L-1``).
    anchor_nm : numpy.ndarray
        The fixed anchor position ``(x0, y0, z0)`` in nm (the P-anchor target).
    k : float
        Force constant of ``U = 1/2 k |r - r0|^2``, in kJ/mol/nm^2.

    Returns
    -------
    openmm.Force
        The added ``CustomExternalForce`` restraint.
    """
    restraint = mm.CustomExternalForce("0.5*k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    for p in ("k", "x0", "y0", "z0"):
        restraint.addPerParticleParameter(p)
    restraint.addParticle(int(particle_index),
                          [float(k), float(anchor_nm[0]), float(anchor_nm[1]),
                           float(anchor_nm[2])])
    system.addForce(restraint)
    return restraint


# --------------------------------------------------------------------------
# PDB writing helper
# --------------------------------------------------------------------------
def _write_pdb(topology, positions_nm: np.ndarray, path: str) -> None:
    """Write a PDB from a topology and an ``(N, 3)`` nm coordinate array.

    Parameters
    ----------
    topology : openmm.app.Topology
        The topology describing the atoms to write.
    positions_nm : numpy.ndarray
        An ``(N, 3)`` array of coordinates in nm.
    path : str
        Output PDB path.

    Returns
    -------
    None
    """
    coords = [mm.Vec3(float(x), float(y), float(z)) for x, y, z in positions_nm] * unit.nanometer
    with open(path, "w") as fh:
        mm.app.PDBFile.writeFile(topology, coords, fh)


class NascentDCDReporter:
    """A DCD reporter that writes only the first ``n_keep`` atoms each frame.

    Used so the (large, static) ribosome beads are **not** written
    to the trajectory every frame -- only the nascent chain (indices ``0..n_keep-1``)
    is saved. Mirrors :class:`openmm.app.DCDReporter` but slices the positions and
    uses a fixed ``n_keep``-atom topology, so the DCD header records ``n_keep`` atoms
    and pairs with the nascent-only PSF.
    """

    def __init__(self, file, reportInterval, nascent_topology, n_keep, append=False):
        """Open the output DCD and store the reporting settings.

        Parameters
        ----------
        file : str
            Path of the DCD trajectory to write.
        reportInterval : int
            Number of integration steps between written frames.
        nascent_topology : openmm.app.Topology
            The ``n_keep``-atom (nascent-only) topology; sets the DCD atom count.
        n_keep : int
            Number of leading atoms (the nascent chain) to write each frame.
        append : bool, optional
            If True, open the file for appending instead of truncating.
        """
        self._reportInterval = reportInterval
        self._topology = nascent_topology
        self._n = n_keep
        self._append = append
        self._out = open(file, "r+b" if append else "wb")
        self._dcd = None

    def describeNextReport(self, simulation):
        """Tell the simulation when and what this reporter needs next.

        Parameters
        ----------
        simulation : openmm.app.Simulation
            The running simulation (queried for the current step).

        Returns
        -------
        dict
            ``{'steps', 'periodic', 'include'}`` -- steps until the next report,
            no PBC, positions only.
        """
        steps = self._reportInterval - simulation.currentStep % self._reportInterval
        # No PBC in these runs; positions only.
        return {"steps": steps, "periodic": False, "include": ["positions"]}

    def report(self, simulation, state):
        """Write one frame of the first ``n_keep`` atoms to the DCD.

        Lazily creates the underlying :class:`openmm.app.DCDFile` on the first
        call, then writes the sliced (nascent-only) positions.

        Parameters
        ----------
        simulation : openmm.app.Simulation
            The running simulation (supplies the integrator / step info).
        state : openmm.State
            The current state (source of the positions).

        Returns
        -------
        None
        """
        if self._dcd is None:
            self._dcd = mm.app.DCDFile(
                self._out, self._topology, simulation.integrator.getStepSize(),
                simulation.currentStep, self._reportInterval, self._append)
        positions = state.getPositions(asNumpy=True)[:self._n]
        self._dcd.writeModel(positions)

    def __del__(self):
        """Close the output file handle when the reporter is garbage-collected."""
        try:
            self._out.close()
        except Exception:
            pass


def _dump_topology_psf(cgModel, path: str) -> None:
    """Write a PSF for the (nascent + ribosome) system via parmed.

    The model's own ``dumpTopology`` keys per-atom mass/charge off its nascent-only
    lists, so it cannot describe the full system. parmed reads masses/bonds straight
    from the OpenMM topology + System instead (charges default to 0 in the PSF --
    cosmetic; the real electrostatics live in the Yukawa force).

    Parameters
    ----------
    cgModel : topo.core.system.system
        The built (nascent + ribosome) model providing ``.topology`` and
        ``.system``.
    path : str
        Output PSF path.

    Returns
    -------
    None
    """
    import parmed as pmd
    pmd.openmm.load_topology(cgModel.topology, system=cgModel.system).save(
        path, overwrite=True)


def _finalize_nascent(cfg, ctx, nascent_topology, n_keep: int,
                      start_epoch: float, *, final_pdb: Optional[str] = None) -> np.ndarray:
    """Finalize a nascent stage: append its run-info section, optionally write its final.

    Returns the final **nascent** ``(n_keep, 3)`` nm coordinates, read directly from the
    context state -- so the return value is independent of whether ``final_pdb`` is
    written. Under the consolidated CSP layout there is no per-stage checkpoint (per-
    residue resume reloads ``traj_final.pdb``), so none is saved here.

    Parameters
    ----------
    cfg : topo.SimulationConfig
        The per-stage config (supplies the folded run-info result-section label).
    ctx : topo.engine.SimulationContext
        The active simulation context (simulation + runinfo path).
    nascent_topology : openmm.app.Topology
        The ``n_keep``-atom nascent-only topology for the written final structure.
    n_keep : int
        Number of leading (nascent) atoms to keep.
    start_epoch : float
        Wall-clock start time (``time.time()``) for the elapsed-time report.
    final_pdb : str or None, optional
        Path to write the nascent final structure to, or ``None`` to skip the write
        (stages 1/2, whose final already lives as their DCD's last frame).

    Returns
    -------
    numpy.ndarray
        The final nascent ``(n_keep, 3)`` nm coordinates.
    """
    sim = ctx.simulation
    pos = sim.context.getState(getPositions=True).getPositions(asNumpy=True)
    pos = np.asarray(pos[:n_keep].value_in_unit(unit.nanometer))
    if final_pdb is not None:
        _write_pdb(nascent_topology, pos, final_pdb)
        _vprint(f"Wrote last nascent conformation to {final_pdb}")
    topo.runinfo.write_run_end(ctx.runinfo_path, simulation=sim,
                               start_epoch=start_epoch,
                               final_structure=(final_pdb if final_pdb else "(not written)"),
                               section_label=getattr(cfg, 'runinfo_result_section', None))
    _vprint("--- Finished in %s seconds ---" % (time.time() - start_epoch))
    return pos


# --------------------------------------------------------------------------
# Per-length configuration
# --------------------------------------------------------------------------
@dataclass
class RunParams:
    """All run parameters, set once from the CLI/INI — the single CSP + elongation
    parameter block.

    Holds both the **MD / ribosome** knobs consumed by the per-length helpers
    (:func:`run_length` / :func:`build_length_model`: timestep, temperature, rigid
    ribosome tunnel wall, C-terminus restraint, ...) **and** the **O'Brien kinetic**
    knobs consumed by the high-level :func:`topo.csp.run_continuous_synthesis`
    (per-codon timing, stage dwell means, post-synthesis phases). This was formerly
    split across ``ElongationParams`` (MD) and ``CSPParams`` (kinetics); the two were
    merged into this one flat class so there is a single source of truth. The
    low-level per-length helpers simply ignore the kinetic fields.
    """
    n_steps: int = 1000
    dt_ps: float = 0.015
    ref_t: float = 310.0
    tau_t: float = 0.05
    nstout: int = 5000
    device: str = "CPU"
    ppn: int = 1
    # Flexible harmonic bonds by default (None). The CSP runner always seeds each new residue
    # at the optimal A-site target -- one equilibrium peptide bond (0.381 nm) from the
    # previous C-terminus (:func:`optimal_ptc_targets`, the PTC-geometry optimization is
    # always on) -- so the always-present bond starts at its equilibrium length and the
    # chain seeds/minimizes cleanly at 15 fs. Set to ``'AllBonds'`` for rigid bonds; the
    # equilibrium seeding keeps either stable. The PTC optimization also supplies the
    # C-terminus restraint targets (a_target/p_target) and the tunnel-wall plane, and requires the ribosome to carry
    # tRNA beads under the expected names (segids ``AtR``/``PtR``, resid 76, beads
    # ``R``/``P``/``BR2``); a ribosome without a well-formed PTC makes it fail.
    constraints: object = None
    restraint_k: float = RESTRAINT_K_KJ   # E = 1/2 k |r-r0|^2; kJ/mol/nm^2
    minimize: bool = True
    # NOTE: whether to append the truncated ribosome as rigid (mass-0) scenery is no
    # longer a flag here -- the CSP runner always loads the supplied ribosome PDB as
    # rigid scenery (passed to run_length via its `ribo` argument). run_length itself
    # keys off that `ribo` argument, not a field.
    # C-terminus restraint mode. **Default False = the validated position-restraint path**
    # (a moving harmonic spring to the A/P target point, a->a->p migration over the 3
    # stages) -- matches the CSP runner's INI default, so RunParams-direct callers and
    # `topo-csp` agree. Set True for O'Brien's tRNA tether: a bond + two orienting
    # angles + an improper + a backbone angle to the current-stage tRNA beads (A-site in
    # stages 1-2, P-site in stage 3), which aims the nascent chain down the tunnel
    # (extrudes N-first, folds outside) rather than balling up at the PTC. The tether
    # needs the real tRNA beads.
    trna_tether: bool = False
    # Files with new bead types and pair parameters (topo.parameters.beads).
    bead_files: Optional[List[str]] = None
    # How pairs are found with a ribosome: auto, groups or list (topo.csp.ribosome.nonbonded_method).
    nonbonded_method: str = "auto"
    # O'Brien's one-sided planar tunnel wall on the nascent chain -- keeps beads
    # at x >= tunnel_wall_x0, so the chain can only extrude forward (+x, toward the
    # exit) and cannot fold back past the synthesis point into the truncated-ribosome
    # void below the PTC. Applied throughout synthesis + post-phase. Neither the plane
    # nor the stiffness is a user/INI knob: x0_nm is **auto-derived from the ribosome
    # structure** by the CSP runner (the lower C-terminus hold plane =
    # min(A-target.x, P-target.x)) so it can never go stale when the structure
    # changes (left None here; the runner fills it in before run_length), and
    # tunnel_wall_k is a **fixed model constant** (O'Brien's 20 kcal/mol/A^2 of K x^2, k = 2 K). Only the
    # `tunnel_wall` on/off toggle is exposed.
    tunnel_wall: bool = True
    tunnel_wall_x0_nm: Optional[float] = None
    tunnel_wall_k: float = TUNNEL_WALL_K
    # Flexible ribosomal-protein loop (ribo_free_mask). When ribo_free_seg is set,
    # residues ribo_free_lo..ribo_free_hi (inclusive) of that segment are freed as a
    # topo-style Go loop (append_flexible_l24_loop); the rest of the ribosome stays
    # mass-0. ribo_free_pdb is the all-atom PDB of that protein chain (native-contact
    # source). All None -> whole ribosome frozen (default). Parsed/validated by
    # read_csp_config from the `ribo_free_mask` + `ribo_free_pdb` INI keys.
    ribo_free_seg: Optional[str] = None
    ribo_free_lo: Optional[int] = None
    ribo_free_hi: Optional[int] = None
    ribo_free_pdb: Optional[str] = None
    # Note: when a ribosome is present the output is **always nascent-only** -- only the
    # nascent chain is written to the trajectory / PSF / final structure (the rigid
    # ribosome is static, so writing it every frame would waste storage; the checkpoint
    # still holds the full system, and the movie overlays the ribosome separately). This
    # is the default CSP behavior and is no longer a flag (keyed off `ribo is not None`).
    # ------------------------------------------------------------------
    # O'Brien continuous-synthesis kinetics. Used only by
    # run_continuous_synthesis; ignored by the per-length run_length helper.
    # ------------------------------------------------------------------
    scale_factor: float = 4331293.0     # in-vivo seconds -> in-silico ns compressor
    time_stage_1: float = 0.00034       # mean peptidyl-transfer dwell (s)
    time_stage_2: float = 0.004201      # mean translocation dwell (s)
    # Uniform-timing mean codon time (s), or None for per-codon timing from the mRNA.
    # Set from the `codon_times` INI key (a number -> uniform; a path/blank -> per-codon).
    uniform_codon_time: Optional[float] = None
    # ribosome_traffic / initiation_rate: HIDDEN/deferred (off by default; not exposed
    # in the docs or example csp.ini -- see review/TODO.md B). Still parsed if present.
    ribosome_traffic: bool = False      # apply the external traffic correction if available
    initiation_rate: float = 0.083333   # translation initiation rate (1/s), traffic only
    random_seed: Optional[int] = None   # seed for the FPT sampler (reproducibility)
    # Resume policy (see topo.csp.resume): "auto" (resume iff a progress.log exists,
    # else fresh), "yes" (resume; error if no progress.log), "no" (always fresh).
    resume: str = "auto"
    # --- cold start (see topo.csp.coldstart); only used when L0 > 1 ---
    cold_start_pdb: Optional[str] = None   # template; default: beside the ribosome.
    #: Naming one also makes its ribosome checksum advisory rather than fatal.
    # --- test clamps (production: leave both at their defaults / None) ---
    max_steps_per_stage: Optional[int] = None  # cap each stage (tutorial: small)
    min_steps_per_stage: int = 1               # floor each stage
    # --- post-synthesis phases (steps; 0 = skip; run in order stall -> ejection) ---
    stall_steps: int = 0                # hold at the PTC (restraint/tether still ON) -- ribosome stalling
    ejection_steps: int = 0             # release the restraint; the finished chain diffuses free
    # Ejection restart policy (INI key: 'restart'; default False = no). Gates whether a
    # re-invocation *continues* the ejection free run from its checkpoint instead of
    # re-running it. When True AND a prior ejection checkpoint exists on a resumed run:
    # continue from that checkpoint (positions + velocities + step count) and append only
    # the steps needed to reach the cumulative `ejection_steps` target; if the checkpoint
    # already reached `ejection_steps`, report it and run nothing. When False (default):
    # the ejection phase is always a fresh full run from step 0 to `ejection_steps` (any
    # prior checkpoint is ignored / overwritten). Raising `ejection_steps` alone no longer
    # implies a restart -- that now requires `restart = yes`.
    ejection_restart: bool = False


def _make_cfg(out_dir: Path, sub_pdb: str, seed_pdb: str,
              params: RunParams, outname: str = "traj") -> topo.SimulationConfig:
    """Build a per-length :class:`SimulationConfig` for the engine helpers.

    Each length is a self-contained standalone run (its own output folder), so
    this mirrors a single ``topo-mdrun`` invocation: a constant-temperature
    production run of ``n_steps`` at ``ref_t``. The contact matrices are injected
    at build time (not via this config), so ``domain_def`` is left unset here.

    Parameters
    ----------
    out_dir : pathlib.Path
        Output directory for this length's run.
    sub_pdb : str
        Length-``L`` native CA PDB (the model's ``pdb_file``).
    seed_pdb : str or None
        Seed-coordinate PDB fed via ``init_position``, or ``None`` where the
        seed coordinates are set directly on ``built.positions``.
    params : RunParams
        Shared per-length run parameters (steps, dt, temperature, device, ...).

    Returns
    -------
    topo.SimulationConfig
        The configured per-length simulation config.
    """
    cfg = topo.SimulationConfig()
    cfg.md_steps = params.n_steps
    cfg.dt = params.dt_ps * unit.picoseconds
    cfg.nstxout = params.nstout
    cfg.nstlog = params.nstout
    cfg.nstchk = params.nstout
    cfg.tcoupl = True
    cfg.ref_t = params.ref_t * unit.kelvin
    cfg.tau_t = params.tau_t / unit.picoseconds
    cfg.pbc = False
    cfg.box_dimension = None
    cfg.pdb_file = sub_pdb
    cfg.init_position = seed_pdb
    cfg.constraints = params.constraints
    cfg.output_dir = str(out_dir)
    cfg.outname = outname
    cfg.device = params.device
    cfg.ppn = params.ppn
    cfg.restart = False
    cfg.minimize = False  # we minimize the seeded structure explicitly below
    # CSP runs one config per stage; silence the engine's per-run platform /
    # metadata banners unless TOPO_CSP_VERBOSE restores full detail.
    cfg.quiet = not VERBOSE
    return cfg


# --------------------------------------------------------------------------
# Single length step
# --------------------------------------------------------------------------
def recorded_nonbonded_method(runinfo: Path) -> str:
    """Nonbonded method of the last run recorded in a run-info file.

    Runs of earlier versions have no record; they used interaction groups.
    """
    method = "groups"
    if Path(runinfo).is_file():
        for line in Path(runinfo).read_text().splitlines():
            key, _, value = line.partition(":")
            if key.strip() == "nonbonded_method":
                method = value.strip()
    return method


def run_length(L: int, *, full_pdb: str, R_full: np.ndarray, eps_full: np.ndarray,
               p_anchor: np.ndarray, a_anchor: np.ndarray,
               prev_final: Optional[np.ndarray], out_root: Path,
               params: RunParams,
               ribo: Optional[Ribosome] = None,
               seed_override: Optional[np.ndarray] = None,
               restrain: bool = True,
               out_subdir: Optional[str] = None,
               n_steps_override: Optional[int] = None,
               seed_point: Optional[np.ndarray] = None,
               cold_start_coords: Optional[np.ndarray] = None,
               tether_segid: str = "PtR",
               tether_prev_segid: Optional[str] = None,
               nascent_rmin_2: np.ndarray,
               idr_full: Optional[dict] = None,
               minimize_override: Optional[bool] = None,
               outname: str = "traj",
               persist_final: bool = True,
               checkpoint: bool = False,
               restart: bool = False,
               append: bool = False,
               label: Optional[str] = None) -> np.ndarray:
    """Build, seed, (restrain,) minimize and run one length-``L`` system.

    Used both for an elongation step and for the post-synthesis phase (§post-
    synthesis below). When ``ribo`` is given, the rigid ribosome is
    appended as fixed (mass-0) scenery with the ribosome<->nascent cross-interactions
    (:func:`topo.csp.ribosome.append_ribosome`).

    Parameters that tailor the standard elongation step into the post-synthesis
    phase:

    - ``seed_override`` : use these ``(L, 3)`` nm nascent coordinates directly
      (no cold-start / new-residue placement) -- e.g. the fully-synthesized
      structure for an ejection / stall run.
    - ``restrain`` : if False, do **not** add the C-terminus restraint (ejection
      = the tether is released and the chain is free to move).
    - ``out_subdir`` : output folder name under ``out_root`` (default
      ``L_<L>``); e.g. ``ejection`` / ``stall``.
    - ``n_steps_override`` : run this many steps instead of ``params.n_steps``.
    - ``outname`` : output basename for this call's per-stage files -- the DCD / log
      (``<outname>.dcd`` / ``.log``). The CSP runner passes ``"traj_s{1,2,3}"`` so a
      residue's three stages share one directory (§3.5 consolidated layout) with
      per-stage trajectories, while the **shared** files ``traj.psf`` /
      ``native_1_L.pdb`` (both functions of ``L`` only) are written once, and the
      folded ``traj_runinfo.log`` gets one section per stage. Default ``"traj"``.
    - ``persist_final`` : write ``traj_final.pdb`` (the seed for the next residue /
      the resume-reload target). The CSP runner sets it True only for the last stage
      (and the post-synthesis phases); stages 1/2 skip the write -- their final
      conformation already lives as the last frame of their DCD -- and still return
      their coords in memory. Default True.
    - ``checkpoint`` / ``restart`` / ``append`` : the ejection phase sets these so it can
      be **extended** like a resumed simulation. ``checkpoint`` writes ``traj.chk`` (the
      per-residue stages skip it). ``restart`` loads that checkpoint (positions +
      velocities + step count) and runs only the *remaining* steps to reach the
      cumulative ``n_steps_override`` target (0 remaining -> no-op), forcing minimize off.
      ``append`` continues the same ``traj.dcd`` / ``.log`` instead of truncating. Default
      all ``False`` (a plain, self-contained run).
    - ``label`` : short stage tag (e.g. ``"stage 1 peptidyl-transfer"``) shown in
      the concise per-stage summary line and, under ``TOPO_CSP_VERBOSE``, in the
      verbose console banner.
    - ``idr_full`` : the disorder handle from :func:`precompute_contacts`, for the
      **full** chain. Sliced here to the emerged chain (``idx[idx < L]``); an empty
      slice takes the single-force path. Pass it whenever the domain_def has a
      ``disordered:`` section -- the contact matrices are IDR-aware either way, so
      omitting it would leave those pairs to the wrong force, silently.

    Returns the final **nascent** ``(L, 3)`` nm coordinate array (read from the
    context state, independent of whether ``traj_final.pdb`` was written).
    """
    _vprint()
    _vprint("#" * 66)
    _vprint("# " + (f"L={L}  {label}" if label else
                    (f"Nascent length L = {L}"
                     + ("  (+ rigid ribosome)" if ribo else ""))))
    _vprint("#" * 66)

    out_dir = out_root / (out_subdir or f"L_{L:03d}")
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. length-L native structure (bonded terms + per-residue properties) ---
    # native_1_L.pdb is a pure function of L (identical across a residue's stages), so
    # under the consolidated layout it is written once and reused by later stages.
    sub_pdb = str(out_dir / f"native_1_{L}.pdb")
    if not os.path.isfile(sub_pdb):
        write_subset_structure(full_pdb, L, sub_pdb)

    # 2. inject the L x L contact subset (build-once-subset) -----------------
    R_L = np.ascontiguousarray(R_full[:L, :L])
    eps_L = np.ascontiguousarray(eps_full[:L, :L])
    # Nascent per-residue K-B Rmin/2 (Option A), sliced to length L. Used both for the
    # nascent particle excluded-volume radius (in build_length_model) and for the nascent
    # side of the NC<->ribosome EV (append_ribosome below).
    nasc_rm = np.asarray(nascent_rmin_2)[:L]
    # Slice the full-chain disorder mask to the emerged chain, using the same
    # correspondence as the L x L contact block: particle i (0..L-1) is native residue
    # i+1, so a full-chain 0-based index is an emerged index iff it is < L. An empty
    # slice (no disordered residue has emerged yet) yields None and the single-force
    # path -- correct, not a special case.
    idr_L = None
    if idr_full is not None:
        idx = np.asarray(idr_full['idx'], dtype=int)
        idx = idx[idx < L]
        if idx.size:
            idr_L = {'idx': idx, 'model': idr_full['model']}
    cgModel = build_length_model(sub_pdb, R_L, eps_L, constraints=params.constraints,
                                 nascent_rmin_2=nasc_rm, idr=idr_L,
                                 bead_files=params.bead_files)

    # 3. seed nascent coordinates --------------------------------------------
    if seed_override is not None:   # post-synthesis: use the given structure as-is
        if seed_override.shape[0] != L:
            raise ValueError(
                f"seed_override has {seed_override.shape[0]} residues but L = {L}.")
        nascent_pos = seed_override
    elif prev_final is None:        # cold start (L == L0)
        if cold_start_coords is not None:
            # An equilibrated template (topo.csp.coldstart). The straight layout below does
            # not fit a real exit tunnel, so it is only reached at L0 = 1.
            if cold_start_coords.shape[0] != L:
                raise ValueError(f"cold_start_coords has {cold_start_coords.shape[0]} "
                                 f"residues but L = {L}.")
            nascent_pos = np.asarray(cold_start_coords, float)
        else:
            nascent_pos = cold_start_positions(L, p_anchor)
    else:                           # continue from previous length + new residue
        if prev_final.shape[0] != L - 1:
            raise ValueError(
                f"prev_final has {prev_final.shape[0]} residues but L-1 = {L - 1}.")
        if seed_point is None:
            raise ValueError("seed_point is required to seed a continued length "
                             "(the PTC-geometry A-site target).")
        nascent_pos = seed_positions(prev_final, seed_point)

    # With a ribosome present, output is always nascent-only: write only the nascent
    # chain to the trajectory / PSF / final structure. Capture a nascent (L-atom)
    # topology BEFORE appending the ribosome (append mutates cgModel.topology), and
    # write the nascent PSF now (dumpTopology keys off its nascent-only per-atom lists).
    nascent_only = ribo is not None
    nascent_topology = None
    if nascent_only:
        nascent_topology = mm.app.PDBFile(sub_pdb).topology
        # traj.psf depends only on L (the A/P differences are forces, not atoms), so it
        # is shared across the residue's stages -- written once under the consolidated layout.
        psf_shared = out_dir / "traj.psf"
        if not psf_shared.is_file():
            cgModel.dumpTopology(str(psf_shared))

    # 3b. append the rigid ribosome (mass-0 scenery + cross-interactions).
    if ribo is not None:
        method = nonbonded_method(params.nonbonded_method, cgModel.n_atoms,
                                  flexible_loop=params.ribo_free_seg is not None)
        if restart:
            # A checkpoint belongs to the system that wrote it.
            method = recorded_nonbonded_method(out_dir / "traj_runinfo.log")
        _, ribo_idx = append_ribosome(cgModel, ribo, method=method)
        # Optional: free a loop of one ribosomal protein (ribo_free_mask) as a
        # topo-style Go loop; the rest of the ribosome stays mass-0 scenery.
        if params.ribo_free_seg is not None:
            append_flexible_l24_loop(cgModel, ribo, ribo_idx,
                                     params.ribo_free_seg, params.ribo_free_lo,
                                     params.ribo_free_hi, params.ribo_free_pdb)
        positions = np.vstack([nascent_pos, ribo.coords_nm])
    else:
        positions = nascent_pos

    # 4. tether the current C-terminus (residue L) ---------------------------
    # (skipped for an ejection run: restrain=False -> the tether is released).
    # trna_tether: peptidyl-tRNA linkage (bond + 2 orienting angles + improper +
    # backbone angle to the current-stage A/P tRNA beads) -- aims the chain down the
    # tunnel. Otherwise a generic harmonic position restraint of residue L to the P-target point.
    if restrain:
        if ribo is not None and params.trna_tether:
            # tRNA tether for the current C-terminus (residue L) to this
            # stage's site (A-site stages 1-2, P-site stage 3): bond + 2 orienting
            # angles + improper + a backbone angle aiming the chain down the tunnel.
            prev_index = (L - 2) if L >= 2 else None
            add_trna_tether(cgModel, L - 1, prev_index, ribo, L, segid=tether_segid)
            # Optionally also tether the previous residue L-1 to its site (the P-site
            # in stage 1, where L sits at A and L-1 rests at P) -- pins both
            # ends of the new peptide bond at the equilibrium-PTC geometry (feature 3).
            if tether_prev_segid is not None and L >= 2:
                pprev_index = (L - 3) if L >= 3 else None
                add_trna_tether(cgModel, L - 2, pprev_index, ribo, L,
                                segid=tether_prev_segid)
        else:
            add_cterm_restraint(cgModel.system, L - 1, p_anchor, params.restraint_k)

    # 4b. tunnel wall: keep nascent beads at x >= x0 (no leaking through the
    # truncated-ribosome cutout). Applied in elongation and post-elongation alike.
    if ribo is not None and params.tunnel_wall:
        if params.tunnel_wall_x0_nm is None:
            raise ValueError(
                "tunnel_wall is on but tunnel_wall_x0_nm is unset -- it is auto-derived "
                "from the ribosome structure by the CSP runner (run_continuous_synthesis); "
                "set params.tunnel_wall_x0_nm before calling run_length directly.")
        add_tunnel_wall(cgModel.system, range(L),
                        x0_nm=params.tunnel_wall_x0_nm, k=params.tunnel_wall_k)

    # 5. set up, minimize, run, finalize (reuse topo.engine) -----------------
    # Write a small seed PDB and feed it via init_position; or, when the full
    # system includes the (large, static) ribosome, set seed coordinates
    # directly on built.positions instead of writing an N-atom seed PDB.
    if ribo is None:
        seed_pdb = str(out_dir / "seed.pdb")
        _write_pdb(cgModel.topology, positions, seed_pdb)
        cfg = _make_cfg(out_dir, sub_pdb, seed_pdb, params, outname=outname)
        cgModel.dumpTopology(cfg.output_path(".psf"))
        built_positions = cgModel.positions
    else:
        cfg = _make_cfg(out_dir, sub_pdb, None, params, outname=outname)
        if not nascent_only:
            # Full-system PSF (nascent-only PSF was already written above).
            _dump_topology_psf(cgModel, cfg.output_path(".psf"))
        built_positions = ([mm.Vec3(*r) for r in positions]) * unit.nanometer

    if nascent_only:
        # Fold a residue's stages into one traj_runinfo.log (one section per stage): the
        # first stage writes the banner + software/hardware, later stages append their
        # own [run: ...]/[result: ...] sections. Keyed off the file's existence so it
        # composes with the shared-file write-once pattern above.
        runinfo_shared = out_dir / "traj_runinfo.log"
        cfg.runinfo_path = str(runinfo_shared)
        cfg.runinfo_append = runinfo_shared.is_file()
        cfg.runinfo_title = out_dir.name
        cfg.runinfo_extra = {"nonbonded_method": cgModel.nonbonded_method,
                             "mobile_beads": cgModel.n_atoms}
        cfg.runinfo_section = f"run: {label}" if label else "run"
        cfg.runinfo_result_section = f"result: {label}" if label else "result"

    # Post-synthesis phases run for their own step count.
    if n_steps_override is not None:
        cfg.md_steps = n_steps_override
    # Restart = extend a prior ejection: setup_simulation loads traj.chk and runs only the
    # steps remaining to reach the cumulative md_steps target (n_steps_override, not a delta).
    cfg.restart = bool(restart)

    built = engine.BuiltSystem(cgModel=cgModel, system=cgModel.system,
                               topology=cgModel.topology, positions=built_positions)

    start = time.time()
    # Stability-guarded stage run. A few configurations are unstable at the
    # configured 15 fs timestep with flexible bonds: when a new native contact
    # forms a stiff Go well, the dynamics diverge (PotE -> ~1e13) and corrupt the
    # stage's frames (OBSERVATIONS.md #1). Rigid AllBonds constraints sidestep this
    # by removing the fast bond mode; topo keeps flexible bonds (needed to seed
    # the far-placed new residue), so instead -- *only if a stage diverges* -- we
    # re-run it with a halved timestep and proportionally more steps. That keeps
    # the physical in-vivo dwell time identical (dwell = n_steps * dt) while making
    # the integration stable. The common case runs once at the configured dt.
    # Divergence is judged from the **maximum** |PotE| over the whole stage (a
    # mid-run blow-up can cool back below the limit by the final frame yet still
    # have ruined those frames), and the chunked stepping aborts a diverging stage
    # early. Each retry's fresh setup_simulation + attach_reporters truncates the
    # per-stage output, so a successful attempt cleanly overwrites the aborted one.
    base_dt = cfg.dt
    base_steps = cfg.md_steps
    ctx = None
    max_pe = float("nan")
    # Per-call minimize gate. Default = params.minimize; a caller may set minimize_override
    # to skip an unnecessary minimization -- e.g. CSP stage 2 continues from stage 1's already
    # relaxed final at the SAME restraint target, so re-minimizing is redundant (the seeded
    # structure setup_simulation loads is already at a local minimum). Retries still skip it
    # too; a diverging stage is instead stabilized by the dt-halving below.
    do_minimize = params.minimize if minimize_override is None else bool(minimize_override)
    if restart:
        do_minimize = False   # a restart continuation resumes dynamics -- never re-minimize
    # A restart/append continuation runs exactly once: a dt-halving retry would reload the
    # checkpoint and re-append duplicate frames, and an equilibrated ejection continuation
    # does not diverge anyway.
    max_attempts = 1 if (restart or append) else STABILITY_MAX_ATTEMPTS
    for attempt in range(max_attempts):
        cfg.dt = base_dt / (2 ** attempt)
        cfg.md_steps = base_steps * (2 ** attempt)
        if attempt > 0:
            print(f"[stability] stage diverged (max|PotE| = {max_pe:.3g} kJ/mol > "
                  f"{STABILITY_POTE_LIMIT_KJ:g}); re-running with dt = "
                  f"{cfg.dt.value_in_unit(unit.picoseconds):g} ps x {cfg.md_steps} "
                  f"steps (identical dwell time; attempt {attempt + 1}/"
                  f"{STABILITY_MAX_ATTEMPTS}).")
        ctx = engine.setup_simulation(cfg, built)
        diverged = False
        max_pe = 0.0
        if do_minimize:
            if attempt == 0:
                _vprint("Minimizing seeded structure (relax placement / new bond)...")
            try:
                ctx.simulation.minimizeEnergy()
                # Re-draw velocities for the relaxed structure.
                ctx.simulation.context.setVelocitiesToTemperature(cfg.ref_t)
            except Exception as exc:
                # A NaN during minimization (e.g. a bead seeded deep inside the stiff
                # ribosome 12-10-6 wall) -> treat as divergence and retry with a
                # halved timestep (the seeded geometry is the same; smaller dt + more steps
                # lets the wall push the bead out without overshooting).
                print(f"[stability] minimization failed ({type(exc).__name__}: "
                      f"{str(exc).splitlines()[0][:80]}); treating as divergence.")
                diverged = True

        if not diverged:
            # No per-stage checkpoint under the consolidated CSP layout: per-residue
            # resume reloads traj_final.pdb, never a .chk, so writing one per stage is
            # dead weight (§3.5). Non-nascent runs keep their checkpoint.
            # No per-stage checkpoint (per-residue resume reloads traj_final.pdb, §3.5),
            # and for nascent_only no full-system DCD reporter -- we attach a nascent-only
            # one directly below, so the DCD file is opened exactly once (no double-open /
            # orphaned handle across a stability retry).
            engine.attach_reporters(cfg, ctx.simulation, suffix="", total_steps=cfg.md_steps,
                                    append=append,
                                    checkpoint=(checkpoint or not nascent_only),
                                    trajectory=not nascent_only)
            if nascent_only:
                # Nascent-only DCD (the rigid ribosome is static -- no need to write its
                # ~thousands of beads/frame). Cap the output interval at this stage's step
                # count so even a short stage (n_steps < nstout, common for stage 1) still
                # records its final conformation; otherwise it would leave a 0-frame,
                # 0-byte (headerless, unreadable) DCD and the movie would lose that stage.
                # append=True continues the ejection DCD across an extend.
                dcd_every = max(1, min(cfg.nstxout, cfg.md_steps))
                ctx.simulation.reporters.append(NascentDCDReporter(
                    cfg.output_path(".dcd"), dcd_every, nascent_topology, L,
                    append=append))

            # Step in chunks so a divergence is caught (and the stage aborted) mid-run.
            # On a restart, setup_simulation loaded the checkpoint (ctx.done_steps); the
            # remaining steps reach the cumulative md_steps target (<= 0 = already there,
            # so nothing is stepped and the run just refreshes the final / checkpoint).
            steps_to_run = (cfg.md_steps - ctx.done_steps) if restart else cfg.md_steps
            chunk = max(cfg.nstxout, steps_to_run // 20, 1)
            done = 0
            while done < steps_to_run:
                n = min(chunk, steps_to_run - done)
                try:
                    ctx.simulation.step(n)
                except Exception as exc:
                    # OpenMM raises "Particle coordinate is NaN" when a stage blows up
                    # outright (stiff EV + 15 fs). Catch it so the dt-halving guard can
                    # retry instead of crashing the whole synthesis.
                    print(f"[stability] integration blew up ({type(exc).__name__}: "
                          f"{str(exc).splitlines()[0][:80]}).")
                    diverged = True
                    break
                done += n
                pe = abs(ctx.simulation.context.getState(getEnergy=True).getPotentialEnergy(
                    ).value_in_unit(unit.kilojoule_per_mole))
                max_pe = max(max_pe, pe)
                if not math.isfinite(pe) or pe > STABILITY_POTE_LIMIT_KJ:
                    diverged = True
                    break
        if not diverged:
            break
    else:
        print(f"[stability][warning] stage '{out_subdir or ('L_%03d' % L)}' still "
              f"diverges after {STABILITY_MAX_ATTEMPTS} attempts (max|PotE| = "
              f"{max_pe:.3g} kJ/mol). Continuing, but this stage's frames are suspect.")
    # Restore the configured values (cfg is per-call, but keep it tidy for finalize).
    cfg.dt = base_dt
    cfg.md_steps = base_steps

    # Potential energy of the last integrated step (informative per-stage health
    # check; queried before finalize while the context is still current).
    final_pe = ctx.simulation.context.getState(getEnergy=True).getPotentialEnergy(
        ).value_in_unit(unit.kilojoule_per_mole)

    # 6. finalize + final NASCENT coordinates that seed the next length ------
    if nascent_only:
        # Single per-residue final (traj_final.pdb), written only when persist_final
        # (stage 3 + post-synthesis phases); the coords are taken from the context
        # state either way, so stages 1/2 still return their final without a file.
        final_pdb = str(out_dir / "traj_final.pdb") if persist_final else None
        final = _finalize_nascent(cfg, ctx, nascent_topology, L, start, final_pdb=final_pdb)
        if checkpoint:
            # Persist the exact end state so a later run can restart/extend this phase
            # (the periodic CheckpointReporter may lag the final step by < nstchk).
            ctx.simulation.saveCheckpoint(ctx.checkpoint)
    else:
        engine.finalize_simulation(cfg, ctx, built.topology, start)
        final = mm.app.PDBFile(cfg.output_path("_final.pdb")).getPositions(
            asNumpy=True).value_in_unit(unit.nanometer)

    # One concise, column-aligned line per stage (verbose banners above are gated
    # on VERBOSE). Fixed-width fields so stacked stage lines line up:
    #   L, stage tag, steps, wall-time, final-step potential energy.
    # A restart whose checkpoint already reached the cumulative target stepped nothing --
    # say so explicitly rather than reporting the (unrun) step count.
    if restart and ctx.done_steps >= base_steps:
        print(f"  L={L:>3d}  {(label or 'run'):<26s}  cumulative {base_steps} steps already "
              f"met at checkpoint step {ctx.done_steps}; nothing to run  "
              f"PE={final_pe:>+13.4e} kJ/mol")
    else:
        print(f"  L={L:>3d}  {(label or 'run'):<26s}  {base_steps:>5d} steps  "
              f"{time.time() - start:>6.2f} s  PE={final_pe:>+13.4e} kJ/mol")

    return np.asarray(final)[:L]

