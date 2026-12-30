"""Shape of the Ashbaugh-Hatch potential, folded parameters beside an IDR, and copies.

``test_idr.py`` covers the matrices. Which pairs the force evaluates, and with which parameters,
is in ``test_unified_nonbonded.py``.

Fixture: ``tutorials/A1_single_domain_quickstart/P0CX28_clean.pdb`` (106 residues,
resids 1..106, so residue number == 0-based index + 1). STRIDE must be on PATH
(vendored under ``assets/``); the build is deterministic.
"""
import textwrap
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("openmm")
import openmm as mm
from openmm import unit

REPO_ROOT = Path(__file__).resolve().parents[1]
PDB = REPO_ROOT / "tutorials" / "A1_single_domain_quickstart" / "P0CX28_clean.pdb"

pytestmark = pytest.mark.skipif(not PDB.exists(), reason=f"fixture PDB missing: {PDB}")

N_RES = 106
MASK_END = 20                       # disorder residues 1..20 (0-based 0..19)
KT_310 = 8.314462618e-3 * 310.0     # kJ/mol


def _write_yaml(path, body):
    path.write_text(textwrap.dedent(body))
    return str(path)


def _idr_yaml(tmp_path, name="idr.yaml", end=MASK_END, **kv):
    """A domain_def whose IDR block is residues 1..end, plus any extra keys."""
    extra = "".join(f"          {k}: {v}\n" for k, v in kv.items())
    return _write_yaml(tmp_path / name, f"""
        n_residues: {N_RES}
        disordered:
          residues: [1-{end}]
{extra}""")


def _build(pdb, domain_def=None):
    """Build a coarse-grained model exactly as production does."""
    import topo
    return topo.models.buildCoarseGrainModel(
        str(pdb), domain_def=domain_def, check_forces=False)


# --------------------------------------------------------------------------- #
# Potential shape, evaluated from the expression of a built model
# --------------------------------------------------------------------------- #
def _shipped_idr_expression():
    """The energy expression of the force in a model that TOPO builds."""
    import topo
    model = topo.models.buildRNAModel("GACU", 300.0, seed=1, check_forces=False)
    return model.ah_force.getEnergyFunction()


def _ah_context(expr, R, eps, eps_ev):
    """A 2-particle OpenMM context evaluating ``expr`` for one pair."""
    f = mm.CustomNonbondedForce(expr)
    for name, value in (("epsilon_table", eps_ev), ("lambda_table", eps / eps_ev), ("R_table", 0.0)):
        f.addTabulatedFunction(name, mm.Discrete2DFunction(1, 1, [value]))
    f.addPerParticleParameter("bead")
    f.addPerParticleParameter("rmin_2")
    f.addParticle((0, 0.4 * R))
    f.addParticle((0, 0.6 * R))
    f.setNonbondedMethod(mm.CustomNonbondedForce.NoCutoff)
    s = mm.System()
    s.addParticle(1.0)
    s.addParticle(1.0)
    s.addForce(f)
    return mm.Context(s, mm.VerletIntegrator(1e-6),
                      mm.Platform.getPlatform("Reference"))


def _u_pair(expr, r_nm, R, eps, eps_ev):
    """U(r) for one pair, in kJ/mol."""
    ctx = _ah_context(expr, R, eps, eps_ev)
    out = []
    for r in np.atleast_1d(r_nm):
        ctx.setPositions([[0, 0, 0], [float(r), 0, 0]] * unit.nanometer)
        out.append(ctx.getState(getEnergy=True).getPotentialEnergy()
                   .value_in_unit(unit.kilojoule_per_mole))
    return np.array(out)


def _dudr(expr, r, R, eps, eps_ev):
    """dU/dr from OpenMM's analytic gradient (not a finite difference)."""
    ctx = _ah_context(expr, R, eps, eps_ev)
    ctx.setPositions([[0, 0, 0], [float(r), 0, 0]] * unit.nanometer)
    fx = ctx.getState(getForces=True).getForces(asNumpy=True).value_in_unit(
        unit.kilojoule_per_mole / unit.nanometer)[1][0]
    return -fx


def test_idr_potential_minimum_and_depth():
    """Minimum at ``r = R_ij`` with depth exactly ``-eps_ij``, for any ``eps_EV``.

    This is what makes the split a *decoupling*: the well depth is the parameter
    ``idr_scale * eps_BT`` and nothing else, whatever the core strength.
    """
    expr = _shipped_idr_expression()
    R = 0.60
    for eps_ev in (0.2, 0.8368, 3.0):
        for eps in (0.0, 0.25, 1.0, 2.0):
            rs = np.linspace(0.85 * R, 1.25 * R, 4001)
            u = _u_pair(expr, rs, R, eps, eps_ev)
            assert abs(rs[np.argmin(u)] - R) < 2e-4
            assert _u_pair(expr, [R], R, eps, eps_ev)[0] == pytest.approx(-eps, abs=1e-9)


def test_idr_potential_c1_at_rmin():
    """C¹ at the join: both one-sided analytic derivatives go to zero.

    A discontinuous force at ``r = R`` would be an energy leak the integrator turns
    into heat, so the join is not cosmetic.
    """
    expr = _shipped_idr_expression()
    R, eps_ev = 0.60, 0.8368
    for eps in (0.0, 0.5, 2.0):
        rows = [(d, _dudr(expr, R - d, R, eps, eps_ev),
                 _dudr(expr, R + d, R, eps, eps_ev))
                for d in (1e-3, 1e-4, 1e-5)]
        # Both sides are O(|r - R|) about a smooth minimum, so a 10x smaller offset
        # must shrink each by ~10x -- i.e. both one-sided limits are 0, and equal.
        for (_d0, l0, r0), (_d1, l1, r1) in zip(rows, rows[1:]):
            for a, b in ((l0, l1), (r0, r1)):
                if abs(a) > 1e-12:
                    assert 5 < abs(a) / max(abs(b), 1e-30) < 20


def test_idr_potential_zero_attraction_is_clean_wca():
    """``idr_scale = 0`` gives ``U ≡ 0`` beyond ``R`` and a repulsive core below it.

    Under the old coupled 12-10-6 "no attraction" also meant "no excluded volume":
    the bead went thin because it had no energy. Here the two are independent.
    """
    expr = _shipped_idr_expression()
    R, eps_ev = 0.60, 0.8368
    beyond = np.linspace(R, 3 * R, 200)
    assert np.allclose(_u_pair(expr, beyond, R, 0.0, eps_ev), 0.0, atol=1e-12)
    inside = np.linspace(0.7 * R, 0.999 * R, 60)
    u = _u_pair(expr, inside, R, 0.0, eps_ev)
    assert np.all(u > 0)
    assert np.all(np.diff(u) < 0)          # monotonically repulsive


def test_idr_potential_reduces_to_plain_12_6():
    """``eps_ij = eps_EV`` recovers the plain 12-6 with ``sigma = 2^(-1/6) R``."""
    expr = _shipped_idr_expression()
    R, eps_ev = 0.60, 0.8368
    rs = np.linspace(0.8 * R, 2.5 * R, 120)
    sigma = R * 2 ** (-1 / 6)
    lj = 4 * eps_ev * ((sigma / rs) ** 12 - (sigma / rs) ** 6)
    assert np.allclose(_u_pair(expr, rs, R, eps_ev, eps_ev), lj, atol=1e-9)


def test_idr_core_is_set_by_eps_ev_alone():
    """The core (``U = kT``) moves < 5 % as the well depth runs 0 -> 2 kJ/mol.

    The whole point of the change. Under the coupled 12-10-6 the same sweep moved the
    core ~56 % (~3.7x in excluded volume), which is why adding attraction made the
    chain *expand*.
    """
    expr = _shipped_idr_expression()
    R, eps_ev = 0.60, 0.8368
    cores = []
    for eps in (0.0, 0.5, 1.0, 2.0):
        rs = np.linspace(0.5 * R, R, 20001)
        u = _u_pair(expr, rs, R, eps, eps_ev)
        cores.append(rs[np.argmin(np.abs(u - KT_310))] / R)
    assert (max(cores) - min(cores)) / max(cores) < 0.05
    # ...and the residual runs the benign way: more attraction *softens* the core.
    assert cores == sorted(cores, reverse=True)


def test_folded_folded_energy_is_unchanged_by_declaring_an_idr(tmp_path, monkeypatch):
    """Folded–folded well depths survive a ``disordered:`` section intact; well
    positions too, except for the few folded residues whose nearest non-contact
    partner was an IDR bead (folded radii are derived from the folded residues alone).

    Note this is about the *parameters*, not the total energy: declaring an IDR also
    deletes every native contact that crosses the boundary (a disordered residue's
    crystal contacts are artifacts), so the folded remainder is a less stabilized fold.
    """
    from topo.utils.nonbonded import build_nonbonded_interaction

    monkeypatch.chdir(tmp_path)
    rf, ef, r2f = build_nonbonded_interaction(str(PDB), return_rmin_2=True)
    rm, em, r2m, idr = build_nonbonded_interaction(
        str(PDB), _idr_yaml(tmp_path), return_rmin_2=True, return_idr=True)

    mask = np.zeros(N_RES, dtype=bool)
    mask[list(idr["idx"])] = True
    ff = ~(mask[:, None] | mask[None, :])
    assert np.array_equal(em[ff], ef[ff])          # exact, not approximate
    changed = (r2m != r2f) & ~mask
    assert np.all(r2m[~mask] >= r2f[~mask])        # removing candidates only grows a radius
    assert changed.any()                           # the fixture exercises the rule
    keep = ff & ~(changed[:, None] | changed[None, :])
    assert np.array_equal(rm[keep], rf[keep])
    # Changed folded radii still enter non-native wells by the plain sum rule.
    cf = ff & (changed[:, None] | changed[None, :]) & (ef < 0.01)
    assert np.allclose(rm[cf], (r2m[:, None] + r2m[None, :])[cf])


# --------------------------------------------------------------------------- #
# Copies
# --------------------------------------------------------------------------- #
def _energy(system, positions):
    ctx = mm.Context(system, mm.VerletIntegrator(0.002 * unit.picoseconds),
                     mm.Platform.getPlatform("Reference"))
    ctx.setPositions(positions)
    return ctx.getState(getEnergy=True).getPotentialEnergy().value_in_unit(
        unit.kilojoule_per_mole)


@pytest.mark.parametrize("domain", ["idr", "hps_urry", "none"])
def test_replicated_energy_is_exactly_n_times_one_copy(tmp_path, monkeypatch, domain):
    """N non-interacting copies have exactly N x the single-copy energy.

    The cheapest check that no pair is double-counted: any force whose interaction
    groups were widened during replication re-admits pairs it does not own, and the
    identity breaks. Run for both the IDR build and the no-disorder build, so the
    fallback path is covered too.
    """
    from topo.utils.multichain import make_noninteracting_copies

    monkeypatch.chdir(tmp_path)
    dm = {"idr": lambda: _idr_yaml(tmp_path),
          "hps_urry": lambda: _idr_yaml(tmp_path, model="hps_urry"),
          "none": lambda: None}[domain]()
    m = _build(PDB, dm)

    n_copies = 3
    full_sys, _top, full_pos = make_noninteracting_copies(
        m.system, m.topology, m.positions, n_copies, shift=50.0 * unit.nanometer)

    e1 = _energy(m.system, m.positions)
    en = _energy(full_sys, full_pos)
    assert en == pytest.approx(n_copies * e1, rel=1e-9)


# --------------------------------------------------------------------------- #
# Pinned aggregate regression for a fully-IDR build
# --------------------------------------------------------------------------- #
def test_fully_idr_build_pinned(tmp_path, monkeypatch):
    """Fingerprints a fully-disordered build at the calibrated defaults.

    The counterpart of ``test_idr_baseline.test_nonbonded_interaction_baseline`` for
    the IDR path: deterministic given a fixed STRIDE + MDAnalysis, so a change here is
    a real change to the disordered physics and worth reviewing.
    """
    from topo.utils.nonbonded import (
        build_nonbonded_interaction, IDR_RMIN_2_NM, get_residue_mapping,
    )
    import MDAnalysis as mda
    import warnings

    monkeypatch.chdir(tmp_path)
    rmin, eps, r2, idr = build_nonbonded_interaction(
        str(PDB), _idr_yaml(tmp_path, "all.yaml", end=N_RES),
        return_rmin_2=True, return_idr=True)

    assert rmin.shape == (N_RES, N_RES) and eps.shape == (N_RES, N_RES)
    assert np.array_equal(idr["idx"], np.arange(N_RES))
    assert idr["epsilon_kj"] == 0.8368

    # Every radius is the per-AA table value, so the sum is a pure sequence property,
    # and every well sits at the plain sum rule.
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore")
        u = mda.Universe(str(PDB))
    _, index_to_resname, _ = get_residue_mapping(u)
    expected_r2 = np.array([IDR_RMIN_2_NM[index_to_resname[i]] for i in range(N_RES)])
    assert np.allclose(r2, expected_r2)
    assert np.allclose(rmin, expected_r2[:, None] + expected_r2[None, :])

    # No native contact survives; every well is the IDR-IDR depth at the calibrated scale.
    assert eps.max() < 1.0
    assert eps.min() > 0.0

    # Aggregate fingerprints (nm, kJ/mol).
    assert r2.sum() == pytest.approx(35.019857, rel=1e-6)
    assert rmin.sum() == pytest.approx(7424.2097, rel=1e-6)
    assert eps.sum() == pytest.approx(2724.9555, rel=1e-6)
