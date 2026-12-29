r"""
Mobile, unstructured RNA chain.

The chain is built from a sequence, with generated coordinates, or read from an all-atom
structure, which sets the sequence and the starting coordinates only. It has no native
structure: all energy terms follow from the sequence.

Each RNA model is a subclass of :class:`rna_system`, listed in :data:`RNA_MODELS` under the
name used for ``rna_model``. The class supplies the beads, the bonded terms, the excluded
pairs and the contact distances. Lambda, epsilon and the matching IDR model come from
``topo/parameters/data/rna/<rna_model>.yaml``. Nonbonded forces are TOPO's own
Ashbaugh-Hatch and Yukawa forces.

**TIS** (:class:`tis_rna`). Each nucleotide has a phosphate (P), a sugar (S) and a base (B).
One more phosphate (PT) follows the last nucleotide, because the last stacking term needs it.
Bead order is P(1) S(1) B(1) P(2) S(2) B(2) ... PT, so an RNA of N nucleotides has 3N + 1
beads and, with 0-based i, P(i) = 3i, S(i) = 3i + 1, B(i) = 3i + 2. Bonded terms are harmonic
bonds, harmonic angles and stacking between consecutive bases. Lambda is zero (excluded
volume only). See :class:`topo.parameters.rna.tis` for the values and their source.

**CALVADOS** (:class:`calvados2_rna`). Each nucleotide has a backbone bead (P) and a base bead
(B), in the order P(1) B(1) P(2) B(2) ..., so N nucleotides give 2N beads. Bonded terms are
harmonic bonds, a harmonic P-P-P angle and stacking between neighbouring bases. All bases are
alike. See :class:`topo.parameters.rna.calvados2`.

**HPS** (:class:`hps_urry_rna`). Each nucleotide is one bead at its phosphate, so N nucleotides
give N beads. The only bonded term is a harmonic bond. The nucleotide values are HPS-KR; the
option is named after the protein model it is used with. See
:class:`topo.parameters.rna.hps_urry`.
"""
import re
from pathlib import Path

import numpy as np
import openmm as mm
import yaml
from openmm import unit
from scipy.spatial import cKDTree

from .system import system
from ..parameters import nucleic_list
from ..parameters.rna import calvados2, hps_urry, tis
from ..utils.nonbonded import DEFAULT_IDR_MODEL, IDR_MODELS, load_rna_model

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
        if letter not in nucleic_list:
            raise ValueError(f"Unknown base {letter!r} at position {position} of the RNA "
                             f"sequence; expected A, C, G or U.")
    return sequence


def bead_types(sequence: str) -> list:
    """TIS bead type of every bead: ``P``, ``S``, the base letter, ..., ``PT``."""
    types = []
    for base in sequence:
        types += ["P", "S", base]
    return types + ["PT"]


def contact_matrix(types) -> np.ndarray:
    """(n x n) matrix of TIS RNA-RNA contact distances in nm."""
    unique = sorted(set(types))
    table = np.array([[tis.contact_distance(a, b) for b in unique] for a in unique])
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
    length = tis.BOND_S_B[base][0]
    cos_p, cos_next = np.cos(tis.ANGLE_P_S_B[base][0]), np.cos(tis.ANGLE_B_S_P[base][0])
    a, b = _unit(p - s), _unit(p_next - s)
    g = a @ b
    alpha = (cos_p - g * cos_next) / (1 - g * g)
    beta = (cos_next - g * cos_p) / (1 - g * g)
    in_plane = alpha * a + beta * b
    out = np.sqrt(max(0.0, 1.0 - in_plane @ in_plane))
    return s + length * (in_plane + out * _unit(np.cross(a, b)))


def starting_coordinates(sequence: str, seed: int, spread: float = 0.6,
                         max_tries: int = 200, max_restarts: int = 50) -> np.ndarray:
    """Extended TIS chain without overlaps, as an (3N + 1, 3) array in nm.

    Bonds and angles are at equilibrium. Backbone dihedrals are drawn within ``spread``
    (rad) of trans, so ``seed`` sets the shape. A nucleotide that would bring any two
    beads, other than directly bonded ones, closer than their contact distance is drawn
    again.
    """
    rng = np.random.default_rng(seed)
    n = len(sequence)
    types = bead_types(sequence)
    contact = contact_matrix(types)
    r_ps, r_sp = tis.BOND_P_S[0], tis.BOND_S_P[0]
    a_psp, a_sps = tis.ANGLE_P_S_P[0], tis.ANGLE_S_P_S[0]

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
            return x - x.mean(axis=0)
    raise RuntimeError("Could not generate RNA coordinates without overlaps; "
                       "try another seed.")


def _bonded(i: int, j: int) -> bool:
    """True if TIS beads i and j are directly bonded."""
    i, j = min(i, j), max(i, j)
    return (i % 3 == 0 and j == i + 1) or (i % 3 == 1 and j in (i + 1, i + 2))


# -------------------------------------------------------------------------- structure
# Residue names of the four nucleotides: PDB, Amber and CHARMM.
_NUCLEOTIDES = {name: base for base, names in {
    "A": "A RA A5 A3 RA5 RA3 ADE", "C": "C RC C5 C3 RC5 RC3 CYT",
    "G": "G RG G5 G3 RG5 RG3 GUA", "U": "U RU U5 U3 RU5 RU3 URA"}.items() for name in names.split()}
_ATOM_ALIASES = {"O1P": "OP1", "O2P": "OP2"}
# Atoms of the TIS beads. O5' belongs to the phosphate and O3' to the sugar: this gives the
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


def read_chain(path: str):
    """Read the one RNA chain of an all-atom structure file (PDB/CIF), for any RNA model.

    Returns
    -------
    sequence : str
    residues : list of (str, dict)
        For each nucleotide, a label for error messages and ``{atom name: position in A}``.
    chain_id : str
    residue_ids : list of str

    Raises
    ------
    ValueError
        If there is no RNA, more than one RNA chain, a chain break, or a nucleotide other
        than A, C, G and U.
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
    sequence, residues, ids = "", [], []
    for residue in chain.residues():
        atoms = {}
        for a in residue.atoms():
            atoms.setdefault(_atom_name(a.name), xyz[a.index])
        if _is_ribonucleotide(residue):
            sequence += _NUCLEOTIDES[residue.name]
            residues.append((f"{path}: residue {residue.name} {residue.id} of RNA chain {chain.id}",
                             atoms))
            ids.append(residue.id)
        elif residue.name in _NUCLEOTIDES or {"C1'", "C4'"} <= set(atoms):
            raise ValueError(f"{path}: residue {residue.name} {residue.id} of RNA chain "
                             f"{chain.id} is not a complete A, C, G or U; rebuild, replace or "
                             f"remove it.")
    for i in range(1, len(residues)):
        (before, a), (after, b) = residues[i - 1], residues[i]
        gap = np.linalg.norm(select_atoms(after, b, ["P"])[0] - select_atoms(before, a, ["O3'"])[0])
        if gap > _MAX_O3_P:
            raise ValueError(f"{path}: RNA chain {chain.id} is broken between residues "
                             f"{ids[i - 1]} and {ids[i]} (O3'-P {gap:.1f} A); "
                             f"rebuild the missing nucleotides.")
    return sequence, residues, chain.id, ids


def select_atoms(label: str, atoms: dict, names) -> np.ndarray:
    """Positions (A) of the named atoms of a nucleotide from :func:`read_chain`."""
    missing = [name for name in names if name not in atoms]
    if missing:
        raise ValueError(f"{label} lacks {', '.join(missing)}.")
    return np.array([atoms[name] for name in names])


def read_rna(path: str):
    """Read one RNA chain from an all-atom structure file (PDB/CIF), as TIS beads.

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
        For a file that :func:`read_chain` refuses, or a missing atom.
    """
    sequence, residues, chain_id, residue_ids = read_chain(path)

    def center(residue, names):
        mass = np.array([mm.app.Element.getBySymbol(name[0]).mass.value_in_unit(unit.dalton)
                         for name in names])
        return mass @ select_atoms(*residue, names) / mass.sum()

    n = len(residues)
    x = np.full((3 * n + 1, 3), np.nan)
    for i, residue in enumerate(residues):
        x[3 * i + 1] = center(residue, _SUGAR)
        x[3 * i + 2] = center(residue, _BASE_ATOMS[sequence[i]])
        if i > 0 or "P" in residue[1]:
            x[3 * i] = center(residue, _PHOSPHATE)
    x /= 10.0                                          # A to nm

    built = []
    if np.isnan(x[0, 0]):
        if n == 1:
            raise ValueError(f"{path}: a single nucleotide needs its phosphate.")
        base = sequence[0]
        x[0] = _third_bead(x[1], x[3], x[2], tis.BOND_P_S[0], np.cos(tis.ANGLE_P_S_P[0]),
                           np.cos(tis.ANGLE_P_S_B[base][0]), next_phosphate=False)
        built.append("first")
    base, last = sequence[-1], 3 * (n - 1)
    x[-1] = _third_bead(x[last + 1], x[last], x[last + 2], tis.BOND_S_P[0],
                        np.cos(tis.ANGLE_P_S_P[0]), np.cos(tis.ANGLE_B_S_P[base][0]),
                        next_phosphate=True)
    built.append("terminal")
    print(f"  RNA: read chain {chain_id}, {n} nucleotides ({sequence}); "
          f"placed the {' and '.join(built)} phosphate")
    return sequence, x, chain_id, residue_ids


# ------------------------------------------------------------------------------ model
class rna_system(system):
    """One RNA chain, built from its sequence or read from a structure file.

    Base class of the RNA models. A model sets the class attributes and the methods below,
    and is added to :data:`RNA_MODELS`:

    * ``read_structure(path)``, ``starting_coordinates(sequence, seed)``: coordinates in nm;
    * ``bead_types()``: the bead type of every bead, as named in the lambda file;
    * ``bead_names()``: ``(nucleotide index, atom name)`` of every bead;
    * ``bead_properties()``: lists of mass (Da), Rmin/2 (nm) and charge;
    * ``bonded_pairs()``, ``bond_parameters(i, j)``: harmonic bonds, as r0 (nm) and the k of
      1/2 k (r - r0)^2 (kJ/mol/nm^2);
    * ``excluded_pairs()``: the pairs that the nonbonded forces skip;
    * ``contact_distances()``: RNA-RNA matrix in nm;
    * ``addBondedForces()``: angles and stacking, if the model has them.

    Parameters
    ----------
    sequence : str
        RNA sequence, 5' to 3', or the path of a FASTA / plain-text file. ``None`` with
        ``structure_file``.
    seed : int, optional
        Seed of the starting coordinates. Drawn at random when not given, and kept in the
        ``seed`` attribute, which is ``None`` for coordinates read from a file.
    structure_file : str, optional
        Read the sequence and the coordinates from this file.
    """
    rna_model = None                    # the name used for ``rna_model``
    beads = ()                          # every bead type of the model
    options = ()                        # builder options that belong to this model only
    fixed_temperature = False           # True if a parameter depends on the temperature
    short_range_label = "RNA Non-Bonded Energy"

    def __init__(self, sequence: str = None, seed: int = None, structure_file: str = None):
        if (sequence is None) == (structure_file is None):
            raise ValueError("Give either an RNA sequence or a structure file with RNA.")
        self.lambda_table = load_rna_model(self.rna_model, self.beads)
        self.settings = {}              # values of the model's own options, for the record
        self.chain_id, self.residue_ids = "R", None
        if structure_file is not None:
            (self.sequence, coordinates, self.chain_id,
             self.residue_ids) = self.read_structure(structure_file)
            self.seed = None
        else:
            self.sequence = read_sequence(sequence)
            self.seed = (int(np.random.SeedSequence().entropy % 2**31) if seed is None
                         else int(seed))
            coordinates = self.starting_coordinates(self.sequence, self.seed)
        self.types = self.bead_types()

        self.structure_path = None
        self.structure = mm.app.PDBFile        # only its static writeFile is used
        self.topology = self._make_topology()
        self.positions = coordinates * unit.nanometer
        self._init_attributes("topo")
        self.idr_force_label = self.short_range_label

        self.getAtoms()
        self.getBonds()
        self.getAngles()
        self.n_chains = 1
        self.chains = list(self.topology.chains())
        for bond in self.bonds:
            r0, k = self.bond_parameters(bond[0].index, bond[1].index)
            self.bonds[bond] = (r0 * unit.nanometer, k)
        self.rna_exclusions = list(self.excluded_pairs())

        mass, rmin_2, charge = self.bead_properties()
        self.setParticlesMass(mass)
        self.setParticlesRadii(rmin_2)
        self.setParticlesCharge(charge)

    def _make_topology(self):
        topology = mm.app.Topology()
        chain = topology.addChain(id=self.chain_id)
        ids = self.residue_ids or [str(i + 1) for i in range(len(self.sequence))]
        residues = [topology.addResidue(base, chain, id=number)
                    for base, number in zip(self.sequence, ids)]
        atoms = [topology.addAtom(name, _CARBON, residues[i]) for i, name in self.bead_names()]
        for i, j in self.bonded_pairs():
            topology.addBond(atoms[i], atoms[j])
        return topology

    def lambda_rna(self) -> np.ndarray:
        """(n x n) RNA-RNA lambda, from the model's lambda file."""
        return self.lambda_table.rna.loc[self.types, self.types].to_numpy()

    def lambda_protein(self, residue_names) -> np.ndarray:
        """(residues x beads) protein-RNA lambda, from the model's lambda file."""
        return self.lambda_table.protein.loc[list(residue_names), self.types].to_numpy()

    def addBondedForces(self, temperature: float = None, use_pbc: bool = False,
                        offset: int = 0) -> None:
        """Set ``harmonicAngleForce`` and ``stackingForce``; nothing in the base class.

        ``offset`` is added to every bead index, for RNA appended to a protein.
        """

    def addShortRangeForce(self, use_pbc: bool = False) -> None:
        """Ashbaugh-Hatch force on every RNA-RNA pair."""
        self.rmin_matrix = self.contact_distances()
        self.addIDRNonBondedForce(self.rmin_matrix, self.lambda_rna(), use_pbc,
                                  range(self.n_atoms), [], self.lambda_table.epsilon_kj)


class tis_rna(rna_system):
    """The TIS chain: three beads per nucleotide, lambda = 0.

    Parameters
    ----------
    sequence, seed, structure_file
        See :class:`rna_system`. A structure is read with :func:`read_rna`.
    phosphate_charge, terminal_charge : float
        Charges of the phosphates and of the terminal phosphate.
    """
    rna_model = "tis"
    beads = ("P", "S", "A", "C", "G", "U", "PT")
    options = ("phosphate_charge", "terminal_charge")
    fixed_temperature = True            # the stacking depth
    short_range_label = "RNA Excluded Volume Energy"
    read_structure = staticmethod(read_rna)
    starting_coordinates = staticmethod(starting_coordinates)

    def __init__(self, sequence: str = None, seed: int = None, structure_file: str = None,
                 phosphate_charge: float = tis.PHOSPHATE_CHARGE,
                 terminal_charge: float = tis.TERMINAL_CHARGE):
        self._charge = {"P": float(phosphate_charge), "PT": float(terminal_charge)}
        super().__init__(sequence, seed=seed, structure_file=structure_file)
        self.settings = {"phosphate_charge": self._charge["P"],
                         "terminal_charge": self._charge["PT"]}

    def bead_types(self):
        return bead_types(self.sequence)

    def bead_names(self):
        n = len(self.sequence)
        return [(i, name) for i in range(n) for name in ("P", "S", "B")] + [(n - 1, "PT")]

    def bead_properties(self):
        return ([tis.MASS[t] for t in self.types], [tis.RMIN_2[t] for t in self.types],
                [self._charge.get(t, 0.0) for t in self.types])

    def bonded_pairs(self):
        return [(p + a, p + b) for p in range(0, 3 * len(self.sequence), 3)
                for a, b in ((0, 1), (1, 2), (1, 3))]

    def bond_parameters(self, i, j):
        if i % 3 == 0:
            return tis.BOND_P_S
        return tis.BOND_S_B[self.types[j]] if j == i + 1 else tis.BOND_S_P

    def excluded_pairs(self):
        """Directly bonded beads only, so P(i) and P(i+1) repel each other."""
        return self.bonded_pairs()

    def contact_distances(self):
        return contact_matrix(self.types)

    def _angle_parameters(self, i, j, k):
        """(theta0, k) of the angle i-j-k, with i < k."""
        if j % 3 == 0:
            return tis.ANGLE_S_P_S                      # S(i)-P(i+1)-S(i+1)
        if k == j + 1:
            return tis.ANGLE_P_S_B[self.types[k]]       # P(i)-S(i)-B(i)
        if i == j + 1:
            return tis.ANGLE_B_S_P[self.types[i]]       # B(i)-S(i)-P(i+1)
        return tis.ANGLE_P_S_P

    def addBondedForces(self, temperature: float = None, use_pbc: bool = False,
                        offset: int = 0) -> None:
        """Angles and stacking."""
        self.addHarmonicAngleForces(use_pbc, offset)
        self.addStackingForce(temperature, use_pbc, offset)

    def addHarmonicAngleForces(self, use_pbc: bool = False, offset: int = 0) -> None:
        """Harmonic angles, 1/2 k (theta - theta0)^2.

        ``offset`` is added to every bead index, for RNA appended to a protein.
        """
        self.harmonicAngleForce = mm.HarmonicAngleForce()
        for i, j, k in self.angles_indexes:
            theta0, force_constant = self._angle_parameters(i, j, k)
            self.harmonicAngleForce.addAngle(i + offset, j + offset, k + offset, theta0,
                                             force_constant)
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
            f"k_r = {tis.STACK_K_R!r}; k_phi = {tis.STACK_K_PHI!r};"
            f"phi1 = {tis.STACK_PHI1!r}; phi2 = {tis.STACK_PHI2!r};"
            f"kB = {tis.KB!r}; pi = {float(np.pi)!r}")
        force = mm.CustomCompoundBondForce(7, expression)
        force.addGlobalParameter("stacking_T", float(temperature))
        for name in ("h", "s", "Tm", "r0"):
            force.addPerBondParameter(name)
        for i in range(len(self.sequence) - 1):
            p = 3 * i + offset
            #          P(i)  S(i)   P(i+1) S(i+1) P(i+2) B(i)   B(i+1)
            particles = [p, p + 1, p + 3, p + 4, p + 6, p + 2, p + 5]
            force.addBond(particles, list(tis.STACKING[self.sequence[i:i + 2]]))
        force.setUsesPeriodicBoundaryConditions(use_pbc)
        self.stackingForce = force


class calvados2_rna(rna_system):
    """The CALVADOS chain: two beads per nucleotide, P(i) = 2i and B(i) = 2i + 1."""
    rna_model = "calvados2"
    beads = ("P", "B")

    @staticmethod
    def read_structure(path):
        """Backbone at atom P, base at N9 (A, G) or N1 (C, U). A first nucleotide without P
        takes its O5' position."""
        sequence, residues, chain_id, residue_ids = read_chain(path)
        x = []
        for i, (base, (label, atoms)) in enumerate(zip(sequence, residues)):
            names = ["O5'" if i == 0 and "P" not in atoms else "P", "N9" if base in "AG" else "N1"]
            x.append(select_atoms(label, atoms, names))
        print(f"  RNA: read chain {chain_id}, {len(sequence)} nucleotides ({sequence})")
        return sequence, np.concatenate(x) / 10.0, chain_id, residue_ids

    @staticmethod
    def starting_coordinates(sequence, seed, bend=0.25, max_restarts=50):
        """Extended chain (nm) with ideal bonds, bent by up to ``bend`` (rad) at each backbone
        bead. No pair is closer than its contact distance, except the excluded ones."""
        rng, n = np.random.default_rng(seed), len(sequence)
        for _ in range(max_restarts):
            x, d, u = np.zeros((2 * n, 3)), np.array([1.0, 0, 0]), np.array([0, 1.0, 0])
            for i in range(n):
                step = d
                side = _unit(np.cross(d, rng.normal(size=3)))
                angle = rng.uniform(0, bend)
                d = np.cos(angle) * d + np.sin(angle) * side
                if i:
                    x[2 * i] = x[2 * i - 2] + calvados2.BOND_P_P[0] * step
                # The base is perpendicular to the chain and turns slowly along it.
                axis = _unit(step + d)
                u = u + rng.uniform(-0.3, 0.3) * np.cross(axis, u)
                u = _unit(u - (u @ axis) * axis)
                x[2 * i + 1] = x[2 * i] + calvados2.BOND_P_B[0] * u
            gap = np.linalg.norm(x[:, None] - x[None], axis=-1) - _calvados2_contacts(n)
            for i, j in _calvados2_exclusions(n):
                gap[i, j] = np.inf
            if np.all(gap[np.triu_indices(2 * n, 1)] >= 0):
                return x - x.mean(axis=0)
        raise RuntimeError("Could not generate RNA coordinates without overlaps; "
                           "try another seed.")

    def bead_types(self):
        return ["P", "B"] * len(self.sequence)

    def bead_names(self):
        return [(i, name) for i in range(len(self.sequence)) for name in ("P", "B")]

    def bead_properties(self):
        return tuple([values[t] for t in self.types]
                     for values in (calvados2.MASS, calvados2.RMIN_2, calvados2.CHARGE))

    def bonded_pairs(self):
        return _calvados2_bonds(len(self.sequence))

    def bond_parameters(self, i, j):
        return calvados2.BOND_P_B if j == i + 1 else calvados2.BOND_P_P

    def excluded_pairs(self):
        return _calvados2_exclusions(len(self.sequence))

    def contact_distances(self):
        return _calvados2_contacts(len(self.sequence))

    def addBondedForces(self, temperature: float = None, use_pbc: bool = False,
                        offset: int = 0) -> None:
        """P-P-P angle, and stacking: the Ashbaugh-Hatch form with its own R, times a factor."""
        n, (theta0, k) = len(self.sequence), calvados2.ANGLE_P_P_P
        self.harmonicAngleForce = mm.HarmonicAngleForce()
        for p in range(offset, offset + 2 * (n - 2), 2):
            self.harmonicAngleForce.addAngle(p, p + 2, p + 4, theta0, k)
        self.harmonicAngleForce.setUsesPeriodicBoundaryConditions(use_pbc)

        # A two-bead compound force, because the multi-copy code handles that type.
        table = self.lambda_table
        force = mm.CustomCompoundBondForce(
            2, "scale*epsilon*select(step(r - R), lam*LJ, LJ + 1 - lam);"
               "LJ = x^2 - 2*x; x = (R/r)^6; r = distance(p1, p2);"
               f"scale = {calvados2.STACK_SCALE!r}; epsilon = {table.epsilon_kj!r};"
               f"R = {calvados2.STACK_RMIN!r}; lam = {float(table.rna.loc['B', 'B'])!r}")
        for b in range(offset + 1, offset + 2 * n - 1, 2):
            force.addBond([b, b + 2], [])
        force.setUsesPeriodicBoundaryConditions(use_pbc)
        self.stackingForce = force


def _calvados2_bonds(n: int) -> list:
    """P(i)-B(i) and P(i)-P(i+1)."""
    return [(2 * i, 2 * i + k) for i in range(n) for k in (1, 2) if 2 * i + k < 2 * n]


def _calvados2_exclusions(n: int) -> list:
    """Bonded pairs, P(i)-P(i+2) (the angle) and B(i)-B(i+1) (stacking)."""
    return (_calvados2_bonds(n) + [(2 * i, 2 * i + 4) for i in range(n - 2)]
            + [(2 * i + 1, 2 * i + 3) for i in range(n - 1)])


def _calvados2_contacts(n: int) -> np.ndarray:
    """(2n x 2n) matrix of contact distances in nm: the sum of the two Rmin/2."""
    radius = np.array([calvados2.RMIN_2["P"], calvados2.RMIN_2["B"]] * n)
    return radius[:, None] + radius[None]


class hps_urry_rna(rna_system):
    """The HPS chain: one bead per nucleotide, joined by harmonic bonds."""
    rna_model = "hps_urry"
    beads = hps_urry.BASES

    @staticmethod
    def read_structure(path):
        """Bead at atom P. A first nucleotide without P takes its O5' position."""
        sequence, residues, chain_id, residue_ids = read_chain(path)
        x = [select_atoms(label, atoms, ["O5'" if i == 0 and "P" not in atoms else "P"])
             for i, (label, atoms) in enumerate(residues)]
        print(f"  RNA: read chain {chain_id}, {len(sequence)} nucleotides ({sequence})")
        return sequence, np.concatenate(x) / 10.0, chain_id, residue_ids

    @staticmethod
    def starting_coordinates(sequence, seed, bend=0.25, max_restarts=50):
        """Extended chain (nm) with ideal bonds, bent by up to ``bend`` (rad) at each bead. No
        pair is closer than its contact distance, except the bonded ones."""
        rng, n = np.random.default_rng(seed), len(sequence)
        contact = _hps_contacts(sequence)
        for _ in range(max_restarts):
            x, d = np.zeros((n, 3)), np.array([1.0, 0, 0])
            for i in range(1, n):
                x[i] = x[i - 1] + hps_urry.BOND[0] * d
                angle = rng.uniform(0, bend)
                d = np.cos(angle) * d + np.sin(angle) * _unit(np.cross(d, rng.normal(size=3)))
            gap = np.linalg.norm(x[:, None] - x[None], axis=-1) - contact
            if np.all(gap[np.triu_indices(n, 2)] >= 0):
                return x - x.mean(axis=0)
        raise RuntimeError("Could not generate RNA coordinates without overlaps; "
                           "try another seed.")

    def bead_types(self):
        return list(self.sequence)

    def bead_names(self):
        return [(i, "P") for i in range(len(self.sequence))]

    def bead_properties(self):
        return ([hps_urry.MASS[b] for b in self.types], [hps_urry.RMIN_2[b] for b in self.types],
                [hps_urry.CHARGE] * len(self.types))

    def bonded_pairs(self):
        return [(i, i + 1) for i in range(len(self.sequence) - 1)]

    def bond_parameters(self, i, j):
        return hps_urry.BOND

    def excluded_pairs(self):
        return self.bonded_pairs()

    def contact_distances(self):
        return _hps_contacts(self.sequence)


def _hps_contacts(sequence: str) -> np.ndarray:
    """Matrix of contact distances in nm: the sum of the two Rmin/2."""
    radius = np.array([hps_urry.RMIN_2[b] for b in sequence])
    return radius[:, None] + radius[None]


# Every RNA model, by the name used for ``rna_model``. To add one, write its class and its
# lambda file, and list the class here.
RNA_MODELS = {cls.rna_model: cls for cls in (tis_rna, calvados2_rna, hps_urry_rna)}
DEFAULT_RNA_MODEL = "tis"


def rna_model_class(rna_model: str):
    """Class of the RNA model called ``rna_model``; ``ValueError`` for an unknown name."""
    if rna_model not in RNA_MODELS:
        raise ValueError(f"rna_model: unknown model {rna_model!r}; supported models are "
                         f"{', '.join(RNA_MODELS)}")
    return RNA_MODELS[rna_model]


def make_rna(rna_model: str = DEFAULT_RNA_MODEL, sequence: str = None, temperature: float = None,
             seed: int = None, structure_file: str = None, **options) -> rna_system:
    """Build the chain of an RNA model. Options that are ``None`` keep the model's default."""
    cls = rna_model_class(rna_model)
    options = {name: value for name, value in options.items() if value is not None}
    for name in options:
        if name not in cls.options:
            owners = " or ".join(m for m, c in RNA_MODELS.items() if name in c.options)
            raise ValueError(f"rna_{name} applies to rna_model = {owners} only; it is fixed in "
                             f"{rna_model}.")
    if cls.fixed_temperature and temperature is None:
        raise ValueError(f"rna_model = {rna_model} needs a temperature (K).")
    return cls(sequence, seed=seed, structure_file=structure_file, **options)


def check_idr_model(rna_model: str, domain_def: str = None) -> None:
    """Raise ``ValueError`` if the IDR model of ``domain_def`` does not go with ``rna_model``.

    The matching IDR model is ``pairs_with`` in the RNA model's lambda file. A protein without
    disordered residues goes with every RNA model.
    """
    def partner(name):
        return load_rna_model(name, RNA_MODELS[name].beads).pairs_with

    rna_model_class(rna_model)
    if domain_def is None:
        return
    with open(domain_def) as handle:
        section = yaml.safe_load(handle).get("disordered") or {}
    idr_model = section.get("model", DEFAULT_IDR_MODEL)
    # An unknown IDR model is reported by the domain reader.
    if not section.get("residues") or idr_model not in IDR_MODELS or idr_model == partner(rna_model):
        return
    needed = [name for name in RNA_MODELS if partner(name) == idr_model]
    if not needed:
        raise ValueError(f"disordered: model: {idr_model} has no RNA model; rna_model = {rna_model} "
                         f"needs model: {partner(rna_model)}.")
    raise ValueError(f"disordered: model: {idr_model} needs rna_model = {needed[0]} "
                     f"(found {rna_model}).")


# ------------------------------------------------------------------- RNA with a protein
def closest_distance(a: np.ndarray, b: np.ndarray, box=None) -> float:
    """Shortest distance (nm) between two sets of beads, over the periodic images if ``box``
    (three lengths in nm) is given."""
    if box is None:
        return float(cKDTree(a).query(b)[0].min())
    box = np.asarray(box, dtype=float)
    a, b = (np.mod(np.mod(x, box), box) for x in (a, b))       # twice: rounding can give x = box
    return float(cKDTree(a, boxsize=box).query(b)[0].min())


def place_next_to(protein: np.ndarray, rna: np.ndarray, distance: float, seed: int,
                  box=None, max_tries: int = 500) -> np.ndarray:
    """Move ``rna`` next to ``protein`` (coordinates in nm).

    The RNA gets a random orientation and approaches the protein along a random direction
    until its closest bead is between ``distance`` and ``distance`` + 0.1 nm away. That can
    fail in two ways: the RNA passes the protein without coming this close, or, in a periodic
    ``box``, it comes closer to an image of the protein. Another orientation and direction are
    then tried, up to ``max_tries`` times.
    """
    rng = np.random.default_rng([seed, 1])
    center = protein.mean(axis=0)
    tree = cKDTree(protein)
    for _ in range(max_tries):
        rotation, r = np.linalg.qr(rng.normal(size=(3, 3)))
        rotation = rotation * np.sign(np.diag(r))
        if np.linalg.det(rotation) < 0:
            rotation[:, 0] *= -1
        x = (rna - rna.mean(axis=0)) @ rotation.T
        direction = _unit(rng.normal(size=3))

        def gap(shift):
            return tree.query(x + center + shift * direction)[0].min()

        size = np.linalg.norm(protein - center, axis=1).max() + np.linalg.norm(x, axis=1).max()
        shift = size + distance + 0.1
        while shift > 0 and gap(shift) > distance + 0.1:
            shift -= min(0.1, gap(shift) - distance)
        placed = x + center + shift * direction
        if distance - 1e-6 <= closest_distance(protein, placed, box) <= distance + 0.1 + 1e-6:
            return placed
    if box is None:
        raise ValueError(f"Could not place the RNA {distance:g} nm from the protein. Use another "
                         f"rna_distance or rna_seed.")
    raise ValueError(f"Could not place the RNA {distance:g} nm from the protein in a box of "
                     f"{' x '.join(f'{v:g}' for v in box)} nm. If the distance is large, the RNA comes "
                     f"closer to a periodic image: use a larger box_dimension or a smaller rna_distance.")


def append_rna(model: system, rna: rna_system, temperature: float = None, distance: float = 1.0,
               box=None) -> None:
    """Append an RNA chain to a protein model that already has its bonded forces.

    Extends the model's topology, coordinates and per-bead properties, and adds the RNA's
    bonded forces and excluded pairs. The nonbonded forces must be added afterwards, with the
    matrices from :func:`mixed_matrices`. An RNA read from a structure file keeps its
    coordinates; a generated one is placed at ``distance``. ``box`` holds the three lengths of
    the periodic box in nm. ``model.rna_distance`` is the closest protein-RNA distance.
    """
    use_pbc = box is not None
    start = model.n_atoms
    model.rna_start = start
    model.rna_exclusions = [(i + start, j + start) for i, j in rna.rna_exclusions]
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
        x = place_next_to(protein, x, distance, rna.seed, box)
    model.rna_distance = round(closest_distance(protein, x, box), 3)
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
    rna.addBondedForces(temperature, use_pbc, offset=start)
    model.harmonicAngleForce = rna.harmonicAngleForce
    model.stackingForce = rna.stackingForce
    model.idr_force_label = "IDR and RNA Non-Bonded Energy"


def mixed_matrices(rmin: np.ndarray, well: np.ndarray, protein_rmin_2, residue_names,
                   rna: rna_system):
    """Extend the protein's contact matrices (nm, kJ/mol) by the RNA beads.

    RNA-RNA contact distances come from the RNA model; an RNA-protein pair takes the sum of
    the two Rmin/2 values. The well depth of a pair with an RNA bead is lambda * epsilon, with
    lambda from the RNA model for the residue type, folded or disordered.
    """
    cross = np.asarray(protein_rmin_2)[:, None] + np.array(rna.particle_rmin_2)[None, :]
    epsilon = rna.lambda_table.epsilon_kj
    cross_well = epsilon * rna.lambda_protein(residue_names)
    return (np.block([[rmin, cross], [cross.T, rna.contact_distances()]]),
            np.block([[well, cross_well], [cross_well.T, epsilon * rna.lambda_rna()]]))
