"""The HPS RNA chain, ``rna_model = hps_urry`` (OpenSpec change ``add-rna-model-choice``).

Each term is checked against a separate numpy calculation with the numbers typed in here, and
all energies and forces against ``hps_kr`` of the ``cosmo`` package (commit 3b53b4e). The
reference file holds six chain shapes of 30 nucleotides, generated for this test.
"""
from pathlib import Path

import numpy as np
import pytest
import yaml

pytest.importorskip("openmm")
import openmm as mm
from openmm import unit

import topo
from topo.core import rna

DATA = Path(__file__).resolve().parent / "data"
PDB = DATA.parents[1] / "tutorials/A1_single_domain_quickstart/P0CX28_clean.pdb"
COMPLEX = DATA / "5EN1_complex.pdb"
MASS = {"A": 329.2, "C": 305.2, "G": 345.2, "U": 306.2}
SIGMA = {"A": 0.844, "C": 0.822, "G": 0.851, "U": 0.817}
LAMBDA = {"A": -0.054, "C": -0.027, "G": -0.189, "U": -0.027}
EPS = 0.8368


@pytest.fixture(autouse=True)
def in_tmp(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)                  # STRIDE writes its cache here


def build(sequence="GACUUGCAAG", **kwargs):
    kwargs.setdefault("seed", 1)
    return topo.models.buildRNAModel(sequence, rna_model="hps_urry", check_forces=False, **kwargs)


def coordinates(model):
    return np.array([list(p) for p in model.positions.value_in_unit(unit.nanometer)])


def evaluate(system, x, names):
    context = mm.Context(system, mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName("Reference"))
    context.setPositions(x)
    energy, forces = {}, {}
    for i, name in enumerate(names):
        state = context.getState(getEnergy=True, getForces=True, groups={i})
        energy[name] = state.getPotentialEnergy()._value
        forces[name] = np.array(state.getForces(asNumpy=True)._value)
    return energy, forces


def excluded(force):
    return {tuple(sorted(force.getExclusionParticles(i))) for i in range(force.getNumExclusions())}


def lj(r, sigma, lam):
    u = 4 * EPS * ((sigma / r) ** 12 - (sigma / r) ** 6)
    return u + (1 - lam) * EPS if r < 2 ** (1 / 6) * sigma else lam * u


def switch(r):
    t = min(max((r - 1.8) / 0.2, 0), 1)
    return 1 - 10 * t ** 3 + 15 * t ** 4 - 6 * t ** 5


def reference():
    with np.load(DATA / "hps_rna_reference.npz") as ref:
        return {key: ref[key] for key in ref.files}


# ------------------------------------------------------------------------- the chain
def test_beads():
    model = build("GACU")
    assert model.n_atoms == 4 and model.particles_charge == [-1.0] * 4
    assert model.particles_mass == [MASS[b] for b in "GACU"]
    assert model.particle_rmin_2 == pytest.approx([2 ** (1 / 6) * SIGMA[b] / 2 for b in "GACU"])
    assert list(model.forceGroups) == ["Harmonic Bond Energy", "Yukawa Energy",
                                       "Ashbaugh-Hatch Energy"]
    for force in (model.yukawaForce, model.ah_force):
        assert excluded(force) == {(0, 1), (1, 2), (2, 3)}


def test_lambda_file():
    table = build().lambda_table
    assert table.pairs_with == "hps_urry" and table.epsilon_kj == EPS
    assert "HPS-KR" in table.source and "no published validation" in table.source
    for a in "ACGU":
        for b in "ACGU":
            assert table.rna.loc[a, b] == pytest.approx((LAMBDA[a] + LAMBDA[b]) / 2, abs=5.1e-5)
    assert table.protein.loc["TRP", "G"] == pytest.approx((0.92 - 0.189) / 2, abs=5.1e-5)
    assert table.protein.loc["GLU", "A"] == pytest.approx((-0.08 - 0.054) / 2, abs=5.1e-5)


def test_bond_convention():
    model = build("GA")
    energy = evaluate(model.system, [[0, 0, 0], [0.51, 0, 0]], model.forceGroups)[0]
    assert energy == pytest.approx({"Harmonic Bond Energy": 0.4184, "Yukawa Energy": 0,
                                    "Ashbaugh-Hatch Energy": 0}, abs=1e-9)


def test_rna_pairs_repel():
    model = build("GUA")
    for r in np.linspace(0.6, 2.1, 40):
        x = [[0, 0, 0], [0, 5, 0], [r, 0, 0]]
        assert evaluate(model.system, x, model.forceGroups)[0]["Ashbaugh-Hatch Energy"] >= 0


@pytest.mark.parametrize("n, seed", [(30, 1), (30, 2), (200, 1), (1274, 1)])
def test_start_has_ideal_bonds_and_no_overlap(n, seed):
    sequence = ("GACU" * n)[:n]
    x = rna.hps_urry_rna.starting_coordinates(sequence, seed)
    assert np.allclose(np.linalg.norm(x[1:] - x[:-1], axis=1), 0.5)
    radius = np.array([2 ** (1 / 6) * SIGMA[b] / 2 for b in sequence])
    gap = np.linalg.norm(x[:, None] - x[None], axis=-1) - radius[:, None] - radius[None]
    assert gap[np.triu_indices(n, 2)].min() >= -1e-12
    assert np.array_equal(x, rna.hps_urry_rna.starting_coordinates(sequence, seed))


# -------------------------------------------------------------------------- energies
def test_every_term_matches_the_equations():
    ref = reference()
    sequence = str(ref["sequence"])
    model = build(sequence)
    for x in ref["x"]:
        bond = short = yukawa = 0.0
        for i in range(30):
            for j in range(i + 1, 30):
                r = np.linalg.norm(x[i] - x[j])
                a, b = sequence[i], sequence[j]
                if j == i + 1:
                    bond += 0.5 * 8368 * (r - 0.5) ** 2
                elif r < 2:
                    lam = (LAMBDA[a] + LAMBDA[b]) / 2
                    short += lj(r, (SIGMA[a] + SIGMA[b]) / 2, lam) * switch(r)
                    yukawa += 138.935458 / 78.5 / r * np.exp(-r) * switch(r)
        energy = evaluate(model.system, x, model.forceGroups)[0]
        assert energy["Harmonic Bond Energy"] == pytest.approx(bond, rel=1e-9)
        assert energy["Ashbaugh-Hatch Energy"] == pytest.approx(short, rel=1e-9)
        assert energy["Yukawa Energy"] == pytest.approx(yukawa, rel=1e-9)


def test_energies_and_forces_match_cosmo():
    ref = reference()
    model = build(str(ref["sequence"]))
    forces = {name: model.system.getForce(i) for i, name in enumerate(model.forceGroups)}
    yukawa = forces["Yukawa Energy"]
    names = [yukawa.getGlobalParameterName(i) for i in range(yukawa.getNumGlobalParameters())]
    yukawa.setGlobalParameterDefaultValue(names.index("epsilon_r"), 80.0)
    yukawa.setGlobalParameterDefaultValue(names.index("lD"), 1.0)
    yukawa.setCutoffDistance(3.5)
    for name in ("Yukawa Energy", "Ashbaugh-Hatch Energy"):
        forces[name].setUseSwitchingFunction(False)
    for k, x in enumerate(ref["x"]):
        energy, force = evaluate(model.system, x, model.forceGroups)
        for g, name in enumerate(ref["names"]):
            name = name.replace("RNA Non-Bonded Energy", "Ashbaugh-Hatch Energy")
            rel = 1e-6
            assert energy[name] == pytest.approx(ref["energy"][k, g], rel=rel), name
            size = np.abs(ref["forces"][k, g]).max()
            assert np.allclose(force[name], ref["forces"][k, g], rtol=0, atol=rel * size), name


def test_two_copies_double_every_term():
    model = build()
    full, _, positions = topo.make_noninteracting_copies(
        model.system, model.topology, model.positions, n_copies=2, shift=0.0 * unit.nanometer)
    one = evaluate(model.system, coordinates(model), model.forceGroups)[0]
    two = evaluate(full, positions.value_in_unit(unit.nanometer), model.forceGroups)[0]
    assert two == pytest.approx({k: 2 * v for k, v in one.items()}, rel=1e-9, abs=1e-9)


# --------------------------------------------------------------------- with a protein
def write_domain(last, model="hps_urry"):
    folded = f"intra_domains:\n  A: {{residues: [{last + 1}-106], nscale: 2.5}}\n" if last < 106 else ""
    idr = f"disordered:\n  residues: [1-{last}]\n  model: {model}\n" if last else ""
    Path("domain.yaml").write_text(f"n_residues: 106\n{folded}{idr}")
    return "domain.yaml"


@pytest.mark.parametrize("last", [0, 20, 106])
def test_protein_rna_pairs(last):
    """Folded, partly disordered and disordered protein: the protein-RNA energy equals a pair
    sum with (lambda_residue + lambda_nucleotide) / 2; the other terms are those of each
    molecule alone."""
    options = dict(domain_def=write_domain(last), check_forces=False)
    sequence = "GACUUGCA"
    model = topo.models.buildProteinRNAModel(str(PDB), sequence, seed=1, rna_model="hps_urry",
                                             **options)
    alone = topo.models.buildCoarseGrainModel(str(PDB), **options)
    chain = build(sequence)
    n = model.rna_start
    x = coordinates(model)
    x[n:] += x[:n].mean(0) - x[n:].mean(0)
    x += np.random.default_rng(3).normal(0, 0.02, x.shape)
    text = (DATA.parents[1] / "topo/parameters/data/idr/hps_urry.yaml").read_text()
    value = {name: row[name] for name, row in yaml.safe_load(text)["lambda"].items()}
    short = yukawa = 0.0
    contacts = 0
    for i, atom in enumerate(alone.atoms):
        for j, base in enumerate(sequence):
            r = np.linalg.norm(x[i] - x[n + j])
            if r >= 2:
                continue
            contact = alone.particle_rmin_2[i] + 2 ** (1 / 6) * SIGMA[base] / 2
            lam = (value[atom.residue.name] + LAMBDA[base]) / 2
            short += lj(r, contact / 2 ** (1 / 6), lam) * switch(r)
            yukawa -= 138.935458 / 78.5 * alone.particles_charge[i] / r * np.exp(-r) * switch(r)
            contacts += r < 1.2 * contact
    assert contacts > 30
    mixed = evaluate(model.system, x, model.forceGroups)[0]
    protein = evaluate(alone.system, x[:n], alone.forceGroups)[0]
    rna_only = evaluate(chain.system, x[n:], chain.forceGroups)[0]
    assert mixed.pop("Ashbaugh-Hatch Energy") == pytest.approx(
        protein.pop("Ashbaugh-Hatch Energy", 0) + rna_only.pop("Ashbaugh-Hatch Energy") + short,
        rel=1e-4)
    assert mixed.pop("Yukawa Energy") == pytest.approx(
        protein.pop("Yukawa Energy") + rna_only.pop("Yukawa Energy") + yukawa, rel=1e-6)
    for name, energy in mixed.items():
        assert energy == pytest.approx(protein.get(name, 0) + rna_only.get(name, 0), rel=1e-8,
                                       abs=1e-8), name
    expected = excluded(alone.yukawaForce) | {(a + n, a + n + 1) for a in range(7)}
    for force in (model.yukawaForce, model.ah_force):
        assert excluded(force) == expected


@pytest.mark.parametrize("idr", ["bt", "calvados2"])
def test_other_idr_models_are_refused(idr):
    with pytest.raises(ValueError, match=f"model: {idr} needs rna_model = "):
        topo.models.buildProteinRNAModel(str(PDB), "GACU", rna_model="hps_urry",
                                         domain_def=write_domain(20, idr), check_forces=False)


def test_beads_of_a_structure_file():
    model = topo.models.buildProteinRNAModel(str(COMPLEX), rna_model="hps_urry",
                                             check_forces=False)
    residues = {}
    for l in COMPLEX.read_text().splitlines():
        if l.startswith("ATOM") and l[17:20].strip() in "ACGU":
            atoms = residues.setdefault(int(l[22:26]), (l[17:20].strip(), {}))[1]
            atoms[l[12:16].strip()] = [float(l[k:k + 8]) for k in (30, 38, 46)]
    assert model.rna.sequence == "".join(base for base, _ in residues.values())
    expected = [atoms.get("P", atoms["O5'"]) for _, atoms in residues.values()]
    assert np.allclose(10 * coordinates(model)[model.rna_start:], expected, atol=1e-4)
    first = list(residues)[0]
    lines = [l for l in COMPLEX.read_text().splitlines()
             if not (l.startswith("ATOM") and l[17:20].strip() in "ACGU" and int(l[22:26]) == first
                     and l[12:16].strip() in ("P", "OP1", "OP2"))]
    Path("a.pdb").write_text("\n".join(lines) + "\n")
    x = rna.hps_urry_rna.read_structure("a.pdb")[1]
    assert np.allclose(10 * x[0], residues[first][1]["O5'"], atol=1e-4)


def test_run_records_the_model():
    Path("md.ini").write_text("rna_sequence = GACU\nrna_model = hps_urry\nref_t = 300\n"
                              "output_dir = traj\n")
    cfg = topo.read_simulation_config("md.ini", verbose=False)
    cfg.prepare_output_dir()
    built = topo.engine.build_system(cfg)
    topo.engine.setup_simulation(cfg, built)
    assert built.system.getNumParticles() == 4
    assert '"rna_model": "hps_urry"' in Path("traj/traj_rna.json").read_text()
