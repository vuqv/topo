r"""
Mobile, unstructured RNA chain with three beads per nucleotide.

Each nucleotide has a phosphate (P), a sugar (S) and a base (B). One more phosphate (PT)
follows the last nucleotide, because the last stacking term needs it. Bead order is
P(1) S(1) B(1) P(2) S(2) B(2) ... PT, so an RNA of N nucleotides has 3N + 1 beads and, with
0-based i, P(i) = 3i, S(i) = 3i + 1, B(i) = 3i + 2.

The chain has no native structure: everything is built from the sequence. Bonded terms are
harmonic bonds, harmonic angles and stacking between consecutive bases. Nonbonded terms
are TOPO's own Ashbaugh-Hatch force with lambda = 0 (excluded volume only) and its Yukawa
force. See :mod:`topo.parameters.rna_parameters` for the values and their source.
"""
import re
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit

from .system import system
from ..parameters import rna_parameters as mp

_KCAL = 4.184                  # kJ per kcal
_CARBON = mm.app.element.carbon
_FASTA_SUFFIXES = {".fa", ".fasta", ".fna", ".txt"}


# --------------------------------------------------------------------------- sequence
def read_sequence(source: str) -> str:
    """Return a clean RNA sequence from a string or a FASTA / plain-text file.

    Case and white space are ignored and T is read as U. A FASTA file must hold one
    record. Any other letter raises ``ValueError`` with the letter and its position.
    """
    text = str(source).strip()
    if Path(text).suffix.lower() in _FASTA_SUFFIXES:
        lines = Path(text).read_text().splitlines()
        if sum(line.startswith(">") for line in lines) > 1:
            raise ValueError(f"{text}: expected one sequence, found several.")
        text = "".join(line for line in lines if not line.startswith(">"))
    sequence = re.sub(r"\s+", "", text).upper()
    if not sequence:
        raise ValueError("The RNA sequence is empty.")
    n_t = sequence.count("T")
    if n_t:
        print(f"  RNA: read {n_t} T as U")
        sequence = sequence.replace("T", "U")
    for position, letter in enumerate(sequence, start=1):
        if letter not in mp.BASES:
            raise ValueError(f"Unknown base {letter!r} at position {position} of the RNA "
                             f"sequence; expected A, C, G or U.")
    return sequence


def bead_types(sequence: str) -> list:
    """Bead type of every bead: ``P``, ``S``, the base letter, ..., ``PT``."""
    types = []
    for base in sequence:
        types += ["P", "S", base]
    return types + ["PT"]


def contact_matrix(types) -> np.ndarray:
    """(n x n) matrix of RNA-RNA contact distances in nm."""
    unique = sorted(set(types))
    table = np.array([[mp.contact_distance(a, b) for b in unique] for a in unique]) / 10.0
    code = np.array([unique.index(t) for t in types])
    return table[np.ix_(code, code)]


# ------------------------------------------------------------------------ coordinates
def _unit(v):
    return v / np.linalg.norm(v)


def _place(a, b, c, length, angle, dihedral):
    """Position of d with |cd| = length, angle b-c-d and dihedral a-b-c-d."""
    bc = _unit(c - b)
    n = _unit(np.cross(b - a, bc))
    m = np.cross(n, bc)
    return c + length * (-np.cos(angle) * bc
                         + np.sin(angle) * (np.cos(dihedral) * m + np.sin(dihedral) * n))


def _place_base(p, s, p_next, base):
    """Base bead that satisfies the S-B bond and both of its angles."""
    length = mp.BOND_S_B[base][1]
    cos_p, cos_next = np.cos(mp.ANGLE_P_S_B[base][1]), np.cos(mp.ANGLE_B_S_P[base][1])
    a, b = _unit(p - s), _unit(p_next - s)
    g = a @ b
    alpha = (cos_p - g * cos_next) / (1 - g * g)
    beta = (cos_next - g * cos_p) / (1 - g * g)
    in_plane = alpha * a + beta * b
    out = np.sqrt(max(0.0, 1.0 - in_plane @ in_plane))
    return s + length * (in_plane + out * _unit(np.cross(a, b)))


def starting_coordinates(sequence: str, seed: int, spread: float = 0.6,
                         max_tries: int = 200, max_restarts: int = 50) -> np.ndarray:
    """Extended chain without overlaps, as an (3N + 1, 3) array in nm.

    Bonds and angles are at equilibrium. Backbone dihedrals are drawn within ``spread``
    (rad) of trans, so ``seed`` sets the shape. A nucleotide that would bring any two
    beads, other than directly bonded ones, closer than their contact distance is drawn
    again.
    """
    rng = np.random.default_rng(seed)
    n = len(sequence)
    types = bead_types(sequence)
    contact = contact_matrix(types) * 10.0             # A
    r_ps, r_sp = mp.BOND_P_S[1], mp.BOND_S_P[1]
    a_psp, a_sps = mp.ANGLE_P_S_P[1], mp.ANGLE_S_P_S[1]

    def clashes(x, new, placed):
        for i in new:
            others = [j for j in placed + new if j != i and not _bonded(i, j)]
            d = np.linalg.norm(x[others] - x[i], axis=1)
            if np.any(d < contact[i, others]):
                return True
        return False

    for _ in range(max_restarts):
        x = np.zeros((3 * n + 1, 3))
        x[1] = [r_ps, 0.0, 0.0]
        x[3] = x[1] + r_sp * np.array([-np.cos(a_psp), np.sin(a_psp), 0.0])
        x[2] = _place_base(x[0], x[1], x[3], sequence[0])
        placed = [0, 1, 2, 3]
        for i in range(1, n):
            p, s, b, p_next = 3 * i, 3 * i + 1, 3 * i + 2, 3 * i + 3
            for _ in range(max_tries):
                phi_1, phi_2 = np.pi + rng.uniform(-spread, spread, 2)
                x[s] = _place(x[p - 3], x[s - 3], x[p], r_ps, a_sps, phi_1)
                x[p_next] = _place(x[s - 3], x[p], x[s], r_sp, a_psp, phi_2)
                x[b] = _place_base(x[p], x[s], x[p_next], sequence[i])
                if not clashes(x, [s, b, p_next], placed):
                    placed += [s, b, p_next]
                    break
            else:
                break                                  # dead end: start again
        else:
            return (x - x.mean(axis=0)) / 10.0
    raise RuntimeError("Could not generate RNA coordinates without overlaps; "
                       "try another seed.")


def _bonded(i: int, j: int) -> bool:
    """True if beads i and j are directly bonded."""
    i, j = min(i, j), max(i, j)
    return (i % 3 == 0 and j == i + 1) or (i % 3 == 1 and j in (i + 1, i + 2))


# ------------------------------------------------------------------------------ model
class rna_system(system):
    """An RNA chain built from its sequence.

    Subclass of :class:`topo.core.system.system` that replaces the structure file with a
    sequence and adds the RNA's bonded terms. The nonbonded forces are the parent's.

    Parameters
    ----------
    sequence : str
        RNA sequence, 5' to 3', or the path of a FASTA / plain-text file.
    seed : int, optional
        Seed of the starting coordinates. Drawn at random when not given, and kept in the
        ``seed`` attribute.
    phosphate_charge, terminal_charge : float
        Charges of the phosphates and of the terminal phosphate.
    """

    def __init__(self, sequence: str, seed: int = None,
                 phosphate_charge: float = mp.PHOSPHATE_CHARGE,
                 terminal_charge: float = mp.TERMINAL_CHARGE):
        self.sequence = read_sequence(sequence)
        self.seed = int(np.random.SeedSequence().entropy % 2**31) if seed is None else int(seed)
        self.types = bead_types(self.sequence)

        self.structure_path = None
        self.structure = mm.app.PDBFile        # only its static writeFile is used
        self.topology = self._make_topology()
        self.positions = starting_coordinates(self.sequence, self.seed) * unit.nanometer
        self._init_attributes("topo")

        # Only directly bonded beads are excluded, so P(i) and P(i+1) repel each other.
        self.bonded_exclusions_index = 1
        self.idr_force_label = "RNA Excluded Volume Energy"

        self.getAtoms()
        self.getBonds()
        self.getAngles()
        self.n_chains = 1
        self.chains = list(self.topology.chains())
        for bond in self.bonds:
            k, r0 = self._bond_parameters(bond[0].index, bond[1].index)
            self.bonds[bond] = (r0 / 10.0 * unit.nanometer, 2 * k * _KCAL * 100.0)

        self.setParticlesMass([mp.MASS[t] for t in self.types])
        self.setParticlesRadii([mp.RMIN_2[t] / 10.0 for t in self.types])
        charge = {"P": float(phosphate_charge), "PT": float(terminal_charge)}
        self.setParticlesCharge([charge.get(t, 0.0) for t in self.types])

    def _make_topology(self):
        topology = mm.app.Topology()
        chain = topology.addChain(id="R")
        atoms = []
        for i, base in enumerate(self.sequence):
            residue = topology.addResidue(base, chain, id=str(i + 1))
            atoms += [topology.addAtom(name, _CARBON, residue) for name in ("P", "S", "B")]
        atoms.append(topology.addAtom("PT", _CARBON, residue))
        for i in range(len(self.sequence)):
            p, s, b, p_next = atoms[3 * i:3 * i + 4]
            topology.addBond(p, s)
            topology.addBond(s, b)
            topology.addBond(s, p_next)
        return topology

    def _bond_parameters(self, i, j):
        """(k, r0) in published units for the bond between beads i < j."""
        if i % 3 == 0:
            return mp.BOND_P_S
        return mp.BOND_S_B[self.types[j]] if j == i + 1 else mp.BOND_S_P

    def _angle_parameters(self, i, j, k):
        """(k, theta0) in published units for the angle i-j-k, with i < k."""
        if j % 3 == 0:
            return mp.ANGLE_S_P_S                      # S(i)-P(i+1)-S(i+1)
        if k == j + 1:
            return mp.ANGLE_P_S_B[self.types[k]]       # P(i)-S(i)-B(i)
        if i == j + 1:
            return mp.ANGLE_B_S_P[self.types[i]]       # B(i)-S(i)-P(i+1)
        return mp.ANGLE_P_S_P

    def addHarmonicAngleForces(self, use_pbc: bool = False) -> None:
        """Harmonic angles, k (theta - theta0)^2; OpenMM's own form has 1/2 k."""
        self.harmonicAngleForce = mm.HarmonicAngleForce()
        for i, j, k in self.angles_indexes:
            force_constant, theta0 = self._angle_parameters(i, j, k)
            self.harmonicAngleForce.addAngle(i, j, k, theta0, 2 * force_constant * _KCAL)
        self.harmonicAngleForce.setUsesPeriodicBoundaryConditions(use_pbc)

    def addStackingForce(self, temperature: float, use_pbc: bool = False) -> None:
        r"""Stacking between consecutive bases.

        .. math::

            U = \frac{U_0}{1 + k_r (r - r_0)^2 + k_\phi \Delta\phi_1^2 + k_\phi \Delta\phi_2^2},
            \qquad U_0 = -h + k_B (T - T_m)\, s

        ``temperature`` (K) is the global parameter ``stacking_T`` of the force. It must
        equal the temperature of the run. Dihedral differences are taken on the circle.
        """
        expression = (
            "U0/(1 + k_r*(distance(p6, p7) - r0)^2 + k_phi*(d1^2 + d2^2));"
            "U0 = -h + kB*(stacking_T - Tm)*s;"
            "d1 = pi - abs(pi - abs(dihedral(p1, p2, p3, p4) - phi1));"
            "d2 = pi - abs(pi - abs(dihedral(p5, p4, p3, p2) - phi2));"
            f"k_r = {mp.STACK_K_R * 100.0!r}; k_phi = {mp.STACK_K_PHI!r};"
            f"phi1 = {mp.STACK_PHI1!r}; phi2 = {mp.STACK_PHI2!r};"
            f"kB = {mp.KB_KCAL * _KCAL!r}; pi = {float(np.pi)!r}")
        force = mm.CustomCompoundBondForce(7, expression)
        force.addGlobalParameter("stacking_T", float(temperature))
        for name in ("h", "s", "Tm", "r0"):
            force.addPerBondParameter(name)
        for i in range(len(self.sequence) - 1):
            h, s, tm, r0 = mp.STACKING[self.sequence[i:i + 2]]
            p = 3 * i
            #          P(i)  S(i)   P(i+1) S(i+1) P(i+2) B(i)   B(i+1)
            particles = [p, p + 1, p + 3, p + 4, p + 6, p + 2, p + 5]
            force.addBond(particles, [h * _KCAL, s, tm, r0 / 10.0])
        force.setUsesPeriodicBoundaryConditions(use_pbc)
        self.stackingForce = force

    def addExcludedVolumeForce(self, use_pbc: bool = False) -> None:
        """Ashbaugh-Hatch force with lambda = 0 on every RNA-RNA pair."""
        rmin = contact_matrix(self.types)
        self.rmin_matrix = rmin
        self.addIDRNonBondedForce(rmin, np.zeros_like(rmin), use_pbc,
                                  range(self.n_atoms), [], mp.EPSILON_KJ)
