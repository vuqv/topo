"""Tests for the isolated RNA chain (three beads per nucleotide).

They follow the scenarios of the OpenSpec change ``add-tis-mrna-model`` (chaperna vault).
Energies are checked against a separate numpy calculation written from the published
equations, term by term, with the reference numbers typed in here rather than imported.
"""
import json

import numpy as np
import pytest

pytest.importorskip("openmm")
import openmm as mm
from openmm import unit

import topo
from topo.core import rna
from topo.parameters.rna import tis
from topo.parameters import parameters

KCAL = 4.184
KB = 0.001985875
SEQ = "GACUUGCAAG"              # contains stacks of several kinds, AG and CA included

# Published values, typed in independently of the shipped table.
BOND_SB = {"A": 4.8515, "C": 4.2738, "G": 4.9659, "U": 4.2733}
PSB = {"A": 1.7029, "C": 1.5803, "G": 1.7690, "U": 1.5735}
BSP = {"A": 1.9259, "C": 1.9655, "G": 1.9150, "U": 1.9663}
RADIUS = {"P": 1.89, "S": 2.61, "PT": 1.89, "A": 2.52, "C": 2.43, "G": 2.70, "U": 2.43}
STACK = {  # h, s, Tm (deg C), r0; SI Table S4 as printed
    "UU": (4.100, -3.563, -21, 4.245), "CC": (4.700, -1.567, 13, 4.250),
    "CU": (4.700, -1.567, 13, 4.227), "UC": (4.690, -1.567, 13, 4.268),
    "AA": (4.980, -0.309, 26, 4.181), "AC": (4.970, -0.700, 26, 3.826),
    "AU": (4.970, -0.289, 26, 3.826), "CA": (4.940, -0.309, 26, 4.701),
    "UA": (4.963, -0.319, 26, 4.701), "CG": (5.450, 0.300, 42, 4.979),
    "GU": (5.700, 2.200, 65, 3.661), "UG": (5.700, 2.200, 65, 4.998),
    "AG": (5.735, 5.280, 68, 4.426), "GA": (5.732, 5.240, 68, 4.013),
    "GC": (5.783, 4.000, 70, 3.678), "GG": (6.198, 7.346, 93, 4.243)}


def build(sequence=SEQ, temperature=300.0, **kwargs):
    kwargs.setdefault("seed", 1)
    return topo.models.buildRNAModel(sequence, temperature, check_forces=False, **kwargs)


def energies(system, positions, names):
    """Energy (kJ/mol) per force group, on the double-precision Reference platform."""
    context = mm.Context(system, mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName("Reference"))
    context.setPositions(np.asarray(positions))
    return {name: context.getState(getEnergy=True, groups={i}).getPotentialEnergy()
            .value_in_unit(unit.kilojoule_per_mole) for i, name in enumerate(names)}


def model_energies(model, positions):
    return energies(model.system, positions, model.forceGroups)


def coordinates(model):
    return np.array(model.positions.value_in_unit(unit.nanometer))


# ------------------------------------------------------------------ numpy reference
def _angle(x, i, j, k):
    a, b = x[i] - x[j], x[k] - x[j]
    return np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b))


def _dihedral(x, i, j, k, l):
    b1, b2, b3 = x[j] - x[i], x[k] - x[j], x[l] - x[k]
    n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
    return np.arctan2(np.linalg.norm(b2) * (b1 @ n2), n1 @ n2)


def _wrap(d):
    return (d + np.pi) % (2 * np.pi) - np.pi


def reference_energies(sequence, x_nm, temperature, charge=-1.0):
    """The five energy terms (kJ/mol) from the published equations."""
    x, n = x_nm * 10.0, len(sequence)
    dist = lambda i, j: np.linalg.norm(x[i] - x[j])
    bond = angle = stack = 0.0
    bonded = set()
    for i, base in enumerate(sequence):
        p, s, b, q = 3 * i, 3 * i + 1, 3 * i + 2, 3 * i + 3
        bond += 23 * (dist(p, s) - 4.601) ** 2 + 64 * (dist(s, q) - 3.8157) ** 2
        bond += 10 * (dist(s, b) - BOND_SB[base]) ** 2
        bonded |= {(p, s), (s, b), (s, q)}
        angle += 20 * (_angle(x, p, s, q) - 1.4440) ** 2
        angle += 5 * (_angle(x, p, s, b) - PSB[base]) ** 2
        angle += 5 * (_angle(x, b, s, q) - BSP[base]) ** 2
        if i < n - 1:
            angle += 20 * (_angle(x, s, q, q + 1) - 1.5256) ** 2
            h, entropy, tm, r0 = STACK[sequence[i:i + 2]]
            u0 = -h + KB * (temperature - tm - 273.15) * entropy
            d1 = _wrap(_dihedral(x, p, s, p + 3, s + 3) + 2.587)
            d2 = _wrap(_dihedral(x, p + 6, s + 3, p + 3, s) - 3.071)
            stack += u0 / (1 + 1.4 * (dist(b, b + 3) - r0) ** 2 + 4 * d1 ** 2 + 4 * d2 ** 2)
    types = [t for base in sequence for t in ("P", "S", base)] + ["PT"]
    volume = yukawa = 0.0
    for i in range(len(types)):
        for j in range(i + 1, len(types)):
            if (i, j) in bonded:
                continue
            r = dist(i, j)
            both_bases = types[i] in "ACGU" and types[j] in "ACGU"
            contact = 3.2 if both_bases else RADIUS[types[i]] + RADIUS[types[j]]
            if r < contact:
                volume += 0.8368 * ((contact / r) ** 12 - 2 * (contact / r) ** 6 + 1)
            if types[i] == types[j] == "P" and r < 20.0:
                u = 138.935458 / 78.5 * charge ** 2 / (r / 10) * np.exp(-r / 10)
                t = max(0.0, (r - 18.0) / 2.0)
                yukawa += u * (1 - 10 * t ** 3 + 15 * t ** 4 - 6 * t ** 5)
    return {"Harmonic Bond Energy": bond * KCAL, "Harmonic Angle Energy": angle * KCAL,
            "Stacking Energy": stack * KCAL, "RNA Excluded Volume Energy": volume,
            "Yukawa Energy": yukawa}


# --------------------------------------------------------------------------- beads
def test_bead_count_and_charges():
    model = build()
    n = len(SEQ)
    assert model.n_atoms == 3 * n + 1 == model.system.getNumParticles()
    assert model.types[-1] == "PT" and model.particles_charge[-1] == 0.0
    assert sum(model.particles_charge) == -n
    assert build(terminal_charge=-1).particles_charge[-1] == -1.0


def test_masses():
    model = build("ACGU")
    masses = [model.system.getParticleMass(i)._value for i in range(model.n_atoms)]
    p, s = 78.9596, 117.0557
    assert masses == pytest.approx([p, s, 134.0472, p, s, 110.036, p, s, 150.132,
                                    p, s, 111.02, 80.9742])


def test_ribosome_beads_unchanged():
    values = {k: (parameters["topo"][k]["mass"], parameters["topo"][k]["Rmin_2"],
                  parameters["topo"][k]["charge"]) for k in ("P", "R", "BR")}
    assert values == {"P": (95.0, 0.644766, -1.0), "R": (92.0, 0.523140, 0.0),
                      "BR": (64.0, 0.534244, 0.0)}


def test_sequence_input(tmp_path, capsys):
    assert rna.read_sequence("acg u\nA") == "ACGUA"
    assert rna.read_sequence("ATTG") == "AUUG"
    assert "2 T as U" in capsys.readouterr().out
    fasta = tmp_path / "utr.fasta"
    fasta.write_text(">utr\nACGT\nGG\n")
    assert rna.read_sequence(str(fasta)) == "ACGUGG"
    with pytest.raises(ValueError, match="'N' at position 3"):
        rna.read_sequence("ACNG")
    with pytest.raises(ValueError, match="empty"):
        rna.read_sequence("  ")
    fasta.write_text(">a\nAC\n>b\nGG\n")
    with pytest.raises(ValueError, match="one sequence"):
        rna.read_sequence(str(fasta))


# --------------------------------------------------------------------- coordinates
def test_start_is_reproducible_and_seeded():
    a, b, c = (coordinates(build(seed=s)) for s in (7, 7, 8))
    assert np.array_equal(a, b)
    assert not np.allclose(a, c)


@pytest.mark.parametrize("sequence", ["U" * 30, "A" * 30, "GACU" * 25])
def test_start_has_no_overlap_and_sits_at_the_bonded_minimum(sequence):
    model = build(sequence)
    x = coordinates(model)
    d = np.linalg.norm(x[:, None] - x[None], axis=-1)
    allowed = np.triu(np.ones_like(d, bool), 1)
    for i, j in model.bonds_indexes:
        allowed[i, j] = False
    assert np.all(d[allowed] >= rna.contact_matrix(model.types)[allowed] - 1e-9)
    e = model_energies(model, x)
    assert e["Harmonic Bond Energy"] == pytest.approx(0, abs=1e-6)
    assert e["Harmonic Angle Energy"] == pytest.approx(0, abs=1e-6)
    assert e["RNA Excluded Volume Energy"] == pytest.approx(0, abs=1e-6)


# --------------------------------------------------------------------- bonded terms
def test_bonds():
    model = build("GA")
    force = model.harmonicBondForce
    got = {tuple(force.getBondParameters(i)[:2]):
           tuple(v._value for v in force.getBondParameters(i)[2:]) for i in range(6)}
    assert force.getNumBonds() == 6
    assert got[(0, 1)][0] == pytest.approx(0.4601)          # P(i)-S(i): not as printed in S1
    assert got[(1, 3)][0] == pytest.approx(0.38157)         # S(i)-P(i+1)
    assert got[(4, 6)][0] == pytest.approx(0.38157)         # S-PT
    assert got[(1, 2)][0] == pytest.approx(0.49659)
    # Stretching P(i)-S(i) by 0.1 A costs 0.23 kcal/mol, so 1/2 k x^2 holds 2k.
    assert 0.5 * got[(0, 1)][1] * 0.01 ** 2 == pytest.approx(0.23 * KCAL)
    assert model.system.getNumConstraints() == 0


def test_angles():
    model = build("GA")
    force = model.harmonicAngleForce
    got = {tuple(force.getAngleParameters(i)[:3]):
           tuple(v._value for v in force.getAngleParameters(i)[3:])
           for i in range(force.getNumAngles())}
    assert len(got) == 7                                     # 3 per nucleotide + 1 S-P-S
    assert got[(0, 1, 3)][0] == pytest.approx(1.4440)
    assert got[(1, 3, 4)][0] == pytest.approx(1.5256)
    assert got[(0, 1, 2)][0] == pytest.approx(1.7690)
    assert got[(2, 1, 3)][0] == pytest.approx(1.9150)
    assert 0.5 * got[(0, 1, 3)][1] * 0.1 ** 2 == pytest.approx(0.2 * KCAL)


def test_stacking_depth():
    assert tis.stacking_depth("UU", 300) / KCAL == pytest.approx(-4.439, abs=1e-3)
    assert tis.stacking_depth("AA", 300) / KCAL == pytest.approx(-4.981, abs=1e-3)
    assert tis.stacking_depth("GG", 300) / KCAL == pytest.approx(-7.163, abs=1e-3)
    assert tis.STACKING["AG"] != tis.STACKING["GA"]
    for step, (h, s, tm, r0) in STACK.items():
        assert tis.STACKING[step] == (pytest.approx(h * KCAL), s, pytest.approx(tm + 273.15),
                                      pytest.approx(r0 / 10, abs=1.1e-4))


@pytest.mark.parametrize("step", sorted(STACK))
def test_stacking_minimum_and_periodicity(step):
    """At r0, phi1_0 and phi2_0 the energy is U0; a dihedral 2 pi away changes nothing."""
    model = build(step, temperature=310.0)
    assert model.stackingForce.getNumBonds() == 1

    def place(d1, d2):
        x = np.zeros((7, 3))
        x[1] = [4.601, 0, 0]
        x[3] = x[1] + 3.8157 * np.array([-np.cos(1.444), np.sin(1.444), 0])
        x[4] = rna._place(x[0], x[1], x[3], 4.601, 1.5256, tis.STACK_PHI1 + d1)
        x[6] = rna._place(x[1], x[3], x[4], 3.8157, 1.4440, tis.STACK_PHI2 + d2)
        x[2] = [0, 0, 9]
        x[5] = x[2] + [10 * tis.STACKING[step][3], 0, 0]
        return model_energies(model, x / 10)["Stacking Energy"] / KCAL

    u0 = tis.stacking_depth(step, 310.0) / KCAL
    assert place(0, 0) == pytest.approx(u0, abs=1e-6)
    for d in (0.5, -0.5, 3.0, -3.0):                         # crosses +-pi for both angles
        assert place(d, 0) == pytest.approx(u0 / (1 + 4 * d * d), abs=1e-6)
        assert place(0, d) == pytest.approx(u0 / (1 + 4 * d * d), abs=1e-6)


def test_stacking_uses_the_run_temperature():
    for temperature in (280.0, 310.0):
        model = build(temperature=temperature)               # owns the force: keep it alive
        force = model.stackingForce
        assert force.getNumBonds() == len(SEQ) - 1
        assert force.getGlobalParameterName(0) == "stacking_T"
        assert force.getGlobalParameterDefaultValue(0) == temperature


# ------------------------------------------------------------------ nonbonded terms
def test_contact_distances():
    types = ["P", "S", "G", "A", "U"]
    d = rna.contact_matrix(types) * 10
    assert d[0, 0] == pytest.approx(3.78)
    assert d[1, 1] == pytest.approx(5.22)
    assert d[2, 1] == pytest.approx(5.31)
    assert d[3, 4] == d[2, 2] == pytest.approx(3.20)


def _two_beads(i, j, r, sequence="U" * 6):
    """Nonbonded energies of beads i and j at distance r (nm), all others far away."""
    model = build(sequence)
    x = np.array([[100.0 * (k + 1), 0, 0] for k in range(model.n_atoms)])
    x[i], x[j] = [0, 0, 0], [0, r, 0]
    e = model_energies(model, x)
    return e["RNA Excluded Volume Energy"], e["Yukawa Energy"]


def test_excluded_volume_shape():
    contact = 0.378                                          # P-P
    assert _two_beads(0, 9, contact)[0] == pytest.approx(0, abs=1e-9)
    assert _two_beads(0, 9, contact * 1.2)[0] == 0
    assert _two_beads(0, 9, contact / 2 ** (1 / 6))[0] == pytest.approx(0.8368, rel=1e-6)


def test_yukawa():
    assert _two_beads(0, 9, 1.0)[1] == pytest.approx(0.651, abs=1e-3)
    assert _two_beads(0, 18, 1.0)[1] == 0                    # terminal phosphate is neutral
    assert _two_beads(1, 9, 1.0)[1] == 0                     # sugar


def test_only_bonded_pairs_are_excluded():
    model = build()
    bonds = {tuple(sorted(b)) for b in model.bonds_indexes}
    for force in (model.yukawaForce, model.idr_non_bonded_force):
        excluded = {tuple(sorted(force.getExclusionParticles(i)))
                    for i in range(force.getNumExclusions())}
        assert excluded == bonds
    volume, yukawa = _two_beads(0, 3, 0.35)                  # P(i) and P(i+1)
    assert volume > 0 and yukawa > 0


@pytest.mark.parametrize("seed", range(4))
@pytest.mark.parametrize("charge", [-1.0, -0.6])
def test_every_term_matches_the_reference(seed, charge):
    model = build(temperature=310.0, seed=seed, phosphate_charge=charge)
    rng = np.random.default_rng(seed)
    x = coordinates(model) * [0.75, 0.75, 0.75] + rng.normal(0, 0.05, (model.n_atoms, 3))
    got = model_energies(model, x)
    expected = reference_energies(SEQ, x, 310.0, charge)
    assert set(got) == set(expected)
    assert expected["RNA Excluded Volume Energy"] > 0       # the test covers the core
    for name, value in expected.items():
        # Table S4 is printed to 0.001 A, which limits the stacking comparison.
        tolerance = 5e-3 if name == "Stacking Energy" else 1e-6
        assert got[name] == pytest.approx(value, rel=tolerance), name


# -------------------------------------------------------------- copies and the runner
def test_two_copies_double_every_term():
    model = build()
    full, _, positions = topo.make_noninteracting_copies(
        model.system, model.topology, model.positions, n_copies=2,
        shift=0.0 * unit.nanometer)                          # copies fully overlap
    one = model_energies(model, coordinates(model))
    two = energies(full, positions.value_in_unit(unit.nanometer), model.forceGroups)
    for name in one:
        assert two[name] == pytest.approx(2 * one[name], rel=1e-9, abs=1e-9), name


def _config(tmp_path, extra=""):
    path = tmp_path / "md.ini"
    path.write_text(f"rna_sequence = {SEQ}\nrna_seed = 5\nref_t = 310\nminimize = no\n"
                    f"output_dir = {tmp_path / 'traj'}\n{extra}")
    return topo.read_simulation_config(str(path), verbose=False)


@pytest.mark.parametrize("extra, message", [
    ("anneal = yes\nt_high = 600\nanneal_steps = 100\n", "one temperature"),
    ("pdb_file = protein.pdb\nanneal = yes\nt_high = 600\nanneal_steps = 100\n",
     "one temperature"),
    ("tcoupl = no\n", "tcoupl"),
])
def test_refused_settings(tmp_path, extra, message):
    with pytest.raises(ValueError, match=message):
        _config(tmp_path, extra)


def test_runner_builds_and_records_the_rna(tmp_path):
    from openmm.app import CharmmPsfFile, PDBFile
    cfg = _config(tmp_path, "n_copies = 2\n")
    cfg.prepare_output_dir()
    built = topo.engine.build_system(cfg)
    topo.engine.setup_simulation(cfg, built)
    n = 3 * len(SEQ) + 1
    assert built.system.getNumParticles() == 2 * n
    record = json.loads((tmp_path / "traj" / "traj_rna.json").read_text())
    assert record["seed"] == 5 and record["sequence"] == SEQ and record["temperature_K"] == 310
    assert CharmmPsfFile(cfg.output_path(".psf")).topology.getNumAtoms() == n
    # The start structure can be read back as init_position.
    start = PDBFile(cfg.output_path("_start.pdb")).getPositions(asNumpy=True)
    assert np.allclose(start.value_in_unit(unit.nanometer),
                       coordinates(built.cgModel), atol=1e-3)
