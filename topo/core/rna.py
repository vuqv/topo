r"""
Mobile, unstructured RNA chain with three beads per nucleotide.

The chain is built from a sequence, with generated coordinates, or read from an all-atom
structure (:func:`read_rna`), which sets the sequence and the starting coordinates only.

Each nucleotide has a phosphate (P), a sugar (S) and a base (B). One more phosphate (PT)
follows the last nucleotide, because the last stacking term needs it. Bead order is
P(1) S(1) B(1) P(2) S(2) B(2) ... PT, so an RNA of N nucleotides has 3N + 1 beads and, with
0-based i, P(i) = 3i, S(i) = 3i + 1, B(i) = 3i + 2.

The chain has no native structure: all energy terms follow from the sequence. Bonded terms are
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
    """Position of d, at ``length`` from c, with angle b-c-d and dihedral a-b-c-d."""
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


# -------------------------------------------------------------------------- structure
# Residue names of the four nucleotides: PDB, Amber and CHARMM.
_NUCLEOTIDES = {name: base for base, names in {
    "A": "A RA A5 A3 RA5 RA3 ADE", "C": "C RC C5 C3 RC5 RC3 CYT",
    "G": "G RG G5 G3 RG5 RG3 GUA", "U": "U RU U5 U3 RU5 RU3 URA"}.items() for name in names.split()}
_ATOM_ALIASES = {"O1P": "OP1", "O2P": "OP2"}
# Atoms of the beads. O5' belongs to the phosphate and O3' to the sugar: this gives the
# published bead masses (PO3 and C5H9O3).
_PHOSPHATE = ("P", "OP1", "OP2", "O5'")
_SUGAR = ("C1'", "C2'", "C3'", "C4'", "C5'", "O2'", "O3'", "O4'")
_PYRIMIDINE = ("N1", "C2", "O2", "N3", "C4", "C5", "C6")
_PURINE = ("N1", "C2", "N3", "C4", "C5", "C6", "N7", "C8", "N9")
_BASE_ATOMS = {"A": _PURINE + ("N6",), "G": _PURINE + ("N2", "O6"),
               "C": _PYRIMIDINE + ("N4",), "U": _PYRIMIDINE + ("O4",)}
_MAX_O3_P = 2.5                # A; a longer O3'-P distance is a chain break


def _load_structure(path: str):
    path = str(path)
    return (mm.app.PDBxFile if path.endswith(".cif") else mm.app.PDBFile)(path)


def has_rna(path: str) -> bool:
    """True if the structure file (PDB/CIF) contains A, C, G or U ribonucleotides."""
    if not str(path).endswith(".cif"):
        with open(path) as handle:                 # cheap: most files hold protein only
            if not any(line.startswith(("ATOM", "HETATM"))
                       and line[17:21].strip() in _NUCLEOTIDES for line in handle):
                return False
    return any(_is_ribonucleotide(r) for r in _load_structure(path).topology.residues())


def _atom_name(name: str) -> str:
    name = name.replace("*", "'")
    return _ATOM_ALIASES.get(name, name)


def _is_ribonucleotide(residue) -> bool:
    names = {_atom_name(a.name) for a in residue.atoms()}
    return residue.name in _NUCLEOTIDES and "C1'" in names and "O2'" in names


def _third_bead(center, first, base, length, cos_first, cos_base, next_phosphate: bool):
    """Phosphate that the structure lacks, bonded to the sugar at ``center``.

    It satisfies the bond length and the angles with the other phosphate and the base, on
    the side that the base has in RNA.
    """
    a, b = _unit(first - center), _unit(base - center)
    g = a @ b
    alpha = (cos_first - g * cos_base) / (1 - g * g)
    beta = (cos_base - g * cos_first) / (1 - g * g)
    in_plane = alpha * a + beta * b
    out = np.sqrt(max(0.0, 1.0 - in_plane @ in_plane))
    # The base lies on the side of (previous phosphate) x (next phosphate).
    normal = _unit(np.cross(b, a) if next_phosphate else np.cross(a, b))
    return center + length * _unit(in_plane + out * normal)


def read_rna(path: str):
    """Read one RNA chain from an all-atom structure file (PDB/CIF).

    Each bead is at the center of mass of its atoms: phosphate (P, OP1, OP2, O5'), sugar
    and base. Two phosphates may be absent and are then placed with ideal bonds and
    angles: that of the first nucleotide, and the terminal one after the last nucleotide,
    which a structure normally does not have.

    Returns
    -------
    sequence : str
    coordinates : numpy.ndarray
        (3N + 1, 3) bead coordinates in nm, in the frame of the file.
    chain_id : str
    residue_ids : list of str

    Raises
    ------
    ValueError
        If there is no RNA, more than one RNA chain, a chain break, a missing atom or a
        nucleotide other than A, C, G and U.
    """
    structure = _load_structure(path)
    xyz = np.array(structure.getPositions(asNumpy=True).value_in_unit(unit.angstrom))
    chains = [c for c in structure.topology.chains()
              if any(_is_ribonucleotide(r) for r in c.residues())]
    if not chains:
        raise ValueError(f"{path} contains no RNA.")
    if len(chains) > 1:
        raise ValueError(f"{path} contains {len(chains)} RNA chains "
                         f"({', '.join(c.id for c in chains)}); keep one.")
    chain = chains[0]
    residues = []
    for residue in chain.residues():
        names = {_atom_name(a.name) for a in residue.atoms()}
        if _is_ribonucleotide(residue):
            residues.append(residue)
        elif residue.name in _NUCLEOTIDES or {"C1'", "C4'"} <= names:
            raise ValueError(f"{path}: residue {residue.name} {residue.id} of RNA chain "
                             f"{chain.id} is not a complete A, C, G or U; rebuild, replace or "
                             f"remove it.")

    def center(residue, names):
        atoms = {_atom_name(a.name): a for a in residue.atoms()}
        missing = [name for name in names if name not in atoms]
        if missing:
            raise ValueError(f"{path}: residue {residue.name} {residue.id} of RNA chain {chain.id} "
                             f"lacks {', '.join(missing)}.")
        mass = np.array([mm.app.Element.getBySymbol(name[0]).mass.value_in_unit(unit.dalton)
                         for name in names])
        return mass @ xyz[[atoms[n].index for n in names]] / mass.sum()

    def atom(residue, name):
        return next((xyz[a.index] for a in residue.atoms() if _atom_name(a.name) == name), None)

    n = len(residues)
    sequence = "".join(_NUCLEOTIDES[r.name] for r in residues)
    x = np.full((3 * n + 1, 3), np.nan)
    for i, residue in enumerate(residues):
        x[3 * i + 1] = center(residue, _SUGAR)
        x[3 * i + 2] = center(residue, _BASE_ATOMS[sequence[i]])
        if i > 0 or atom(residue, "P") is not None:
            x[3 * i] = center(residue, _PHOSPHATE)
        if i > 0:
            gap = np.linalg.norm(atom(residue, "P") - atom(residues[i - 1], "O3'"))
            if gap > _MAX_O3_P:
                raise ValueError(f"{path}: RNA chain {chain.id} is broken between residues "
                                 f"{residues[i - 1].id} and {residue.id} (O3'-P {gap:.1f} A); "
                                 f"rebuild the missing nucleotides.")

    built = []
    if np.isnan(x[0, 0]):
        if n == 1:
            raise ValueError(f"{path}: a single nucleotide needs its phosphate.")
        base = sequence[0]
        x[0] = _third_bead(x[1], x[3], x[2], mp.BOND_P_S[1], np.cos(mp.ANGLE_P_S_P[1]),
                           np.cos(mp.ANGLE_P_S_B[base][1]), next_phosphate=False)
        built.append("first")
    base, last = sequence[-1], 3 * (n - 1)
    x[-1] = _third_bead(x[last + 1], x[last], x[last + 2], mp.BOND_S_P[1],
                        np.cos(mp.ANGLE_P_S_P[1]), np.cos(mp.ANGLE_B_S_P[base][1]),
                        next_phosphate=True)
    built.append("terminal")
    print(f"  RNA: read chain {chain.id}, {n} nucleotides ({sequence}); "
          f"placed the {' and '.join(built)} phosphate")
    return sequence, x / 10.0, chain.id, [r.id for r in residues]


# ------------------------------------------------------------------------------ model
class rna_system(system):
    """An RNA chain built from its sequence or read from a structure file.

    Subclass of :class:`topo.core.system.system` that takes a sequence and adds the RNA's bonded terms. The nonbonded forces are the parent's.

    Parameters
    ----------
    sequence : str
        RNA sequence, 5' to 3', or the path of a FASTA / plain-text file. ``None`` with
        ``structure_file``.
    seed : int, optional
        Seed of the starting coordinates. Drawn at random when not given, and kept in the
        ``seed`` attribute, which is ``None`` for coordinates read from a file.
    phosphate_charge, terminal_charge : float
        Charges of the phosphates and of the terminal phosphate.
    structure_file : str, optional
        Read the sequence and the coordinates from this file (:func:`read_rna`).
    """

    def __init__(self, sequence: str = None, seed: int = None,
                 phosphate_charge: float = mp.PHOSPHATE_CHARGE,
                 terminal_charge: float = mp.TERMINAL_CHARGE,
                 structure_file: str = None):
        if (sequence is None) == (structure_file is None):
            raise ValueError("Give either an RNA sequence or a structure file with RNA.")
        self.chain_id, self.residue_ids = "R", None
        if structure_file is not None:
            self.sequence, coordinates, self.chain_id, self.residue_ids = read_rna(structure_file)
            self.seed = None
        else:
            self.sequence = read_sequence(sequence)
            self.seed = (int(np.random.SeedSequence().entropy % 2**31) if seed is None
                         else int(seed))
            coordinates = starting_coordinates(self.sequence, self.seed)
        self.types = bead_types(self.sequence)

        self.structure_path = None
        self.structure = mm.app.PDBFile        # only its static writeFile is used
        self.topology = self._make_topology()
        self.positions = coordinates * unit.nanometer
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
        chain = topology.addChain(id=self.chain_id)
        atoms = []
        for i, base in enumerate(self.sequence):
            number = str(i + 1) if self.residue_ids is None else self.residue_ids[i]
            residue = topology.addResidue(base, chain, id=number)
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

    def addHarmonicAngleForces(self, use_pbc: bool = False, offset: int = 0) -> None:
        """Harmonic angles, k (theta - theta0)^2; OpenMM's own form has 1/2 k.

        ``offset`` is added to every bead index, for RNA appended to a protein.
        """
        self.harmonicAngleForce = mm.HarmonicAngleForce()
        for i, j, k in self.angles_indexes:
            force_constant, theta0 = self._angle_parameters(i, j, k)
            self.harmonicAngleForce.addAngle(i + offset, j + offset, k + offset, theta0,
                                             2 * force_constant * _KCAL)
        self.harmonicAngleForce.setUsesPeriodicBoundaryConditions(use_pbc)

    def addStackingForce(self, temperature: float, use_pbc: bool = False,
                         offset: int = 0) -> None:
        r"""Stacking between consecutive bases.

        .. math::

            U = \frac{U_0}{1 + k_r (r - r_0)^2 + k_\phi \Delta\phi_1^2 + k_\phi \Delta\phi_2^2},
            \qquad U_0 = -h + k_B (T - T_m)\, s

        ``temperature`` (K) is the global parameter ``stacking_T`` of the force. It must
        equal the temperature of the run. Dihedral differences are taken on the circle.
        ``offset`` is added to every bead index, for RNA appended to a protein.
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
            p = 3 * i + offset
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


# ------------------------------------------------------------------- RNA with a protein
def place_next_to(protein: np.ndarray, rna: np.ndarray, distance: float, seed: int) -> np.ndarray:
    """Move ``rna`` next to ``protein`` (coordinates in nm).

    The RNA gets a random orientation and approaches the protein along a random direction
    until its closest bead is ``distance`` away, to within 0.1 nm.
    """
    rng = np.random.default_rng([seed, 1])
    rotation, r = np.linalg.qr(rng.normal(size=(3, 3)))
    rotation = rotation * np.sign(np.diag(r))
    if np.linalg.det(rotation) < 0:
        rotation[:, 0] *= -1
    x = (rna - rna.mean(axis=0)) @ rotation.T
    direction = _unit(rng.normal(size=3))
    center = protein.mean(axis=0)

    def gap(shift):
        d2 = ((x + center + shift * direction)[:, None] - protein[None]) ** 2
        return np.sqrt(d2.sum(axis=-1).min())

    size = (np.linalg.norm(protein - center, axis=1).max() + np.linalg.norm(x, axis=1).max())
    shift = size + distance + 0.1
    while shift > 0 and gap(shift) > distance + 0.1:
        shift -= min(0.1, gap(shift) - distance)
    return x + center + shift * direction


def append_rna(model: system, rna: rna_system, temperature: float, distance: float = 1.0,
               use_pbc: bool = False) -> None:
    """Append an RNA chain to a protein model that already has its bonded forces.

    Extends the model's topology, coordinates and per-bead properties, and adds the RNA's
    bonds, angles and stacking. The nonbonded forces must be added afterwards, with the
    matrices from :func:`mixed_matrices`. An RNA read from a structure file keeps its
    coordinates; a generated one is placed at ``distance``.
    """
    start = model.n_atoms
    model.rna_start = start
    used = {chain.id for chain in model.topology.chains()}
    chain_id = next(c for c in rna.chain_id + "RSTUVWXYZABCDEFGHIJKLMNOPQ" if c not in used)
    chain = model.topology.addChain(id=chain_id)
    atoms = []
    for residue in rna.topology.residues():
        new = model.topology.addResidue(residue.name, chain, id=residue.id)
        atoms += [model.topology.addAtom(a.name, a.element, new) for a in residue.atoms()]
    model.atoms += atoms
    model.n_atoms += len(atoms)
    model.chains.append(chain)
    model.n_chains += 1

    protein = np.array([list(p) for p in model.positions.value_in_unit(unit.nanometer)])
    x = rna.positions.value_in_unit(unit.nanometer)
    if rna.seed is not None:
        x = place_next_to(protein, x, distance, rna.seed)
    model.positions = np.vstack([protein, x]) * unit.nanometer
    model.particles_mass = list(model.particles_mass) + list(rna.particles_mass)
    model.particles_charge = list(model.particles_charge) + list(rna.particles_charge)

    # The protein's bonds may be rigid (no harmonic force); the RNA's are always harmonic.
    if model.harmonicBondForce is None:
        model.harmonicBondForce = mm.HarmonicBondForce()
        model.harmonicBondForce.setUsesPeriodicBoundaryConditions(use_pbc)
    for (a, b), (r0, k) in rna.bonds.items():
        i, j = a.index + start, b.index + start
        model.topology.addBond(atoms[a.index], atoms[b.index])
        model.bonds[(atoms[a.index], atoms[b.index])] = (r0, k)
        model.bonds_indexes.append((i, j))
        model.harmonicBondForce.addBond(i, j, r0, k)
    model.n_bonds = len(model.bonds)
    rna.addHarmonicAngleForces(use_pbc, offset=start)
    rna.addStackingForce(temperature, use_pbc, offset=start)
    model.harmonicAngleForce = rna.harmonicAngleForce
    model.stackingForce = rna.stackingForce
    model.idr_force_label = "IDR and RNA Non-Bonded Energy"


def mixed_matrices(rmin: np.ndarray, well: np.ndarray, protein_rmin_2, rna: rna_system):
    """Extend the protein's contact matrices (nm, kJ/mol) by the RNA beads.

    RNA-RNA pairs take the RNA contact distances; RNA-protein pairs take the sum of the two
    Rmin/2 values. The well depth of every pair with an RNA bead is zero.
    """
    rna_rmin_2 = np.array(rna.particle_rmin_2)
    cross = np.asarray(protein_rmin_2)[:, None] + rna_rmin_2[None, :]
    n = len(rmin)
    well_out = np.zeros((n + len(rna_rmin_2),) * 2)
    well_out[:n, :n] = well
    return np.block([[rmin, cross], [cross.T, contact_matrix(rna.types)]]), well_out
