"""Choice of the RNA model (OpenSpec change ``add-rna-model-choice``).

The lambda files, the pairing of IDR and RNA models, the errors, and the interface that a
new RNA model has to fill. A small made-up model stands in for a second one, so the tests
do not depend on which models are shipped.
"""
import importlib.util
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

pytest.importorskip("openmm")
import openmm as mm
from openmm import unit

import topo
from topo.core import rna
from topo.parameters import protein_list
from topo.utils import nonbonded

ROOT = Path(__file__).resolve().parents[1]
PDB = ROOT / "tutorials/A1_single_domain_quickstart/P0CX28_clean.pdb"
N_RES = 106
needs_pdb = pytest.mark.skipif(not PDB.exists(), reason=f"fixture PDB missing: {PDB}")


@pytest.fixture(autouse=True)
def run_in_tmp(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)                              # STRIDE writes its cache here


def domain(model=None, residues="[1-20]"):
    text = f"n_residues: {N_RES}\n"
    if model:
        text += f"disordered:\n  residues: {residues}\n  model: {model}\n"
    Path("domain.yaml").write_text(text)
    return "domain.yaml"


def config(text):
    Path("md.ini").write_text(f"ref_t = 300\nminimize = no\noutput_dir = traj\n{text}")
    return topo.read_simulation_config("md.ini", verbose=False)


# ----------------------------------------------------------------------- lambda files
def _generator():
    path = ROOT / "scripts/make_idr_lambda_tables.py"
    spec = importlib.util.spec_from_file_location("make_idr_lambda_tables", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_every_model_has_a_file_from_the_generator():
    built = _generator().build_rna_tables()
    folder = ROOT / "topo/parameters/data/rna"
    assert set(built) == set(rna.RNA_MODELS) == {p.stem for p in folder.glob("*.yaml")}
    for name, expected in built.items():
        assert yaml.safe_load((folder / f"{name}.yaml").read_text()) == expected


def test_tis_file():
    table = nonbonded.load_rna_model("tis", rna.tis_rna.beads)
    assert table.pairs_with == "bt" and table.epsilon_kj == 0.8368
    assert "by design" in table.source
    assert table.protein.shape == (20, 7) and table.rna.shape == (7, 7)
    assert list(table.rna) == ["P", "S", "A", "C", "G", "U", "PT"]
    assert not table.protein.to_numpy().any() and not table.rna.to_numpy().any()


@pytest.mark.parametrize("damage, message", [
    (lambda d: d["lambda_protein_rna"].pop("TRP"), "lambda_protein_rna is missing 7"),
    (lambda d: d["lambda_protein_rna"]["ALA"].pop("PT"), r"\('ALA', 'PT'\)"),
    (lambda d: d["lambda_rna_rna"].pop("S"), "lambda_rna_rna is missing 7"),
    (lambda d: d["lambda_rna_rna"]["P"].update(S=0.5), "not symmetric")])
def test_a_damaged_file_is_refused(monkeypatch, damage, message):
    data = _generator().build_rna_tables()["tis"]
    damage(data)
    monkeypatch.setattr(nonbonded.yaml, "safe_load", lambda handle: data)
    with pytest.raises(ValueError, match=message):
        nonbonded.load_rna_model("tis", rna.tis_rna.beads)


# ---------------------------------------------------------------------------- choice
def test_default_and_name():
    a = topo.models.buildRNAModel("GACU", 300, seed=1, check_forces=False)
    b = topo.models.buildRNAModel("GACU", 300, seed=1, check_forces=False, rna_model="tis")
    assert type(a) is type(b) is rna.tis_rna and a.types == b.types
    assert config("rna_sequence = GACU\n").rna_model == "tis"


def test_unknown_model():
    message = "rna_model: unknown model 'abc'; supported models are tis"
    with pytest.raises(ValueError, match=message):
        config("rna_sequence = GACU\nrna_model = abc\n")
    with pytest.raises(ValueError, match=message):
        topo.models.buildRNAModel("GACU", 300, rna_model="abc")


def test_key_without_rna():
    with pytest.raises(ValueError, match="rna_model needs an RNA"):
        config("pdb_file = missing.pdb\nrna_model = tis\n")


def test_tis_needs_a_temperature():
    with pytest.raises(ValueError, match="needs a temperature"):
        topo.models.buildRNAModel("GACU")


@pytest.mark.parametrize("idr_model", ["calvados2", "hps_urry"])
def test_other_idr_models_are_refused_with_tis(idr_model):
    with pytest.raises(ValueError, match=f"disordered: model: {idr_model} "):
        topo.models.buildProteinRNAModel(str(PDB), "GACU", 300, domain_def=domain(idr_model))


def test_pairs_that_are_accepted():
    rna.check_idr_model("tis")                                # no domain file
    rna.check_idr_model("tis", domain())                      # no disordered residues
    rna.check_idr_model("tis", domain("bt"))
    rna.check_idr_model("tis", domain("calvados2", "[]"))     # empty list
    Path("domain.yaml").write_text(f"n_residues: {N_RES}\ndisordered:\n  residues: [1-20]\n")
    rna.check_idr_model("tis", "domain.yaml")                 # bt is the default


# ------------------------------------------------------ a second model, made up here
class toy_rna(rna.rna_system):
    """One bead per nucleotide; pairs up to two bonds apart are excluded; lambda is not 0."""
    rna_model = "toy"
    beads = ("A", "C", "G", "U")

    @staticmethod
    def read_structure(path):
        sequence, residues, chain_id, ids = rna.read_chain(path)
        x = [rna.select_atoms(label, atoms, ["C1'"])[0] for label, atoms in residues]
        return sequence, np.array(x) / 10, chain_id, ids

    @staticmethod
    def starting_coordinates(sequence, seed):
        return np.array([[0.5 * i, 0.1 * (i % 2), 0] for i in range(len(sequence))])

    def bead_types(self):
        return list(self.sequence)

    def bead_names(self):
        return [(i, "P") for i in range(len(self.sequence))]

    def bead_properties(self):
        n = len(self.sequence)
        return [300.0] * n, [0.45] * n, [-1.0] * n

    def bead_table(self):
        return {b: (300.0, -1.0, 0.45) for b in self.beads}

    def bonded_pairs(self):
        return [(i, i + 1) for i in range(len(self.sequence) - 1)]

    def bond_parameters(self, i, j):
        return 0.5, 1000.0

    def excluded_pairs(self):
        n = len(self.sequence)
        return [(i, i + k) for k in (1, 2) for i in range(n - k)]

    def contact_distances(self):
        return np.full((len(self.sequence),) * 2, 0.9)


VALUE = {"A": 0.1, "C": 0.2, "G": -0.3, "U": 0.4}
RESIDUE = {name: 0.05 * i for i, name in enumerate(protein_list)}


@pytest.fixture
def toy(monkeypatch):
    beads = list(VALUE)
    table = nonbonded.RNALambda(
        "hps_urry", 0.8368, "made up for the tests",
        pd.DataFrame({b: {a: (RESIDUE[a] + VALUE[b]) / 2 for a in protein_list} for b in beads}),
        pd.DataFrame({b: {a: (VALUE[a] + VALUE[b]) / 2 for a in beads} for b in beads}))
    load = nonbonded.load_rna_model
    monkeypatch.setattr(rna, "load_rna_model", lambda m, b: table if m == "toy" else load(m, b))
    monkeypatch.setattr(rna, "RNA_MODELS", {"tis": rna.tis_rna, "toy": toy_rna})


def energies(system, x, names):
    context = mm.Context(system, mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName("Reference"))
    context.setPositions(x)
    return {name: context.getState(getEnergy=True, groups={i}).getPotentialEnergy()
            .value_in_unit(unit.kilojoule_per_mole) for i, name in enumerate(names)}


def coordinates(model):
    return np.array([list(p) for p in model.positions.value_in_unit(unit.nanometer)])


def ashbaugh_hatch(r, contact, lam):
    lj = (contact / r) ** 12 - 2 * (contact / r) ** 6
    t = np.clip((r - 1.8) / 0.2, 0, 1)
    switch = 1 - 10 * t ** 3 + 15 * t ** 4 - 6 * t ** 5
    return 0.8368 * np.where(r < contact, lj + 1 - lam, lam * lj) * switch


SEQ = "GACUUGCA"


def test_second_model_alone(toy):
    """No temperature needed, no angle or stacking force; lambda and exclusions are its own."""
    model = topo.models.buildRNAModel(SEQ, rna_model="toy", check_forces=False)
    assert list(model.forceGroups) == ["Harmonic Bond Energy", "Yukawa Energy",
                                       "Ashbaugh-Hatch Energy"]
    x = coordinates(model) * 0.8 + np.random.default_rng(0).normal(0, 0.05, (len(SEQ), 3))
    expected = 0.0
    for i in range(len(SEQ)):
        for j in range(i + 3, len(SEQ)):
            lam = (VALUE[SEQ[i]] + VALUE[SEQ[j]]) / 2
            expected += ashbaugh_hatch(np.linalg.norm(x[i] - x[j]), 0.9, lam)
    one = energies(model.system, x, model.forceGroups)
    assert one["Ashbaugh-Hatch Energy"] == pytest.approx(float(expected), rel=1e-9)
    full, _, _ = topo.make_noninteracting_copies(model.system, model.topology, model.positions,
                                                 n_copies=2, shift=0 * unit.nanometer)
    two = energies(full, np.vstack([x, x]), model.forceGroups)
    assert two == pytest.approx({k: 2 * v for k, v in one.items()}, rel=1e-9)


@needs_pdb
@pytest.mark.parametrize("last", [0, 20, N_RES])
def test_second_model_with_a_protein(toy, last):
    """The protein-RNA term equals a pair sum with lambda by residue type, for folded, partly
    disordered and disordered protein; the protein's own terms do not change."""
    domain_def = domain("hps_urry", f"[1-{last}]") if last else domain()
    model = topo.models.buildProteinRNAModel(str(PDB), SEQ, seed=1, rna_model="toy",
                                             domain_def=domain_def, check_forces=False)
    alone = topo.models.buildCoarseGrainModel(str(PDB), domain_def=domain_def, check_forces=False)
    chain = topo.models.buildRNAModel(SEQ, rna_model="toy", check_forces=False)
    n = model.rna_start
    x = coordinates(model)
    x[n:] += x[:n].mean(0) - x[n:].mean(0)
    x += np.random.default_rng(3).normal(0, 0.02, x.shape)
    names = [a.residue.name for a in alone.atoms]
    lam = (np.array([RESIDUE[a] for a in names])[:, None]
           + np.array([VALUE[b] for b in SEQ])[None]) / 2
    r = np.linalg.norm(x[:n, None] - x[None, n:], axis=-1)
    contact = np.array(alone.particle_rmin_2)[:, None] + 0.45
    cross = ashbaugh_hatch(np.minimum(r, 2.0), contact, lam)
    mixed = energies(model.system, x, model.forceGroups)
    protein = energies(alone.system, x[:n], alone.forceGroups)
    rna_only = energies(chain.system, x[n:], chain.forceGroups)
    assert mixed["Ashbaugh-Hatch Energy"] == pytest.approx(
        protein.get("Ashbaugh-Hatch Energy", 0) + rna_only["Ashbaugh-Hatch Energy"] + cross.sum(),
        rel=1e-8)
    for name in ("Native Contact Energy", "Gaussian Angle Energy", "Periodic Torsion Energy"):
        assert mixed[name] == pytest.approx(protein[name], rel=1e-9, abs=1e-9)
    assert (np.abs(cross) > 1e-3).sum() > 50                 # contacts are really sampled


def test_pairing_with_a_second_model(toy):
    with pytest.raises(ValueError, match=r"disordered: model: hps_urry needs rna_model = toy "
                                         r"\(found tis\)\."):
        rna.check_idr_model("tis", domain("hps_urry"))
    with pytest.raises(ValueError, match=r"disordered: model: bt needs rna_model = tis \(found toy\)"):
        rna.check_idr_model("toy", domain("bt"))
    rna.check_idr_model("toy", domain("hps_urry"))
    rna.check_idr_model("toy", domain())


def test_options_of_tis_are_refused_with_a_second_model(toy):
    message = "rna_phosphate_charge applies to rna_model = tis only"
    with pytest.raises(ValueError, match=message):
        topo.models.buildRNAModel(SEQ, rna_model="toy", phosphate_charge=-1)
    cfg = config(f"rna_sequence = {SEQ}\nrna_model = toy\nrna_phosphate_charge = -1\n")
    cfg.prepare_output_dir()
    with pytest.raises(ValueError, match=message):
        topo.engine.build_system(cfg)


def test_temperature_rules_belong_to_tis(toy):
    text = f"rna_sequence = {SEQ}\nrna_model = %s\nanneal = yes\nt_high = 600\nanneal_steps = 100\n"
    config(text % "toy")
    with pytest.raises(ValueError, match="rna_model = tis"):
        config(text % "tis")


# --------------------------------------------------------------------------- record
@needs_pdb
def test_run_records_the_model_and_the_source_of_lambda(capsys):
    cfg = config(f"pdb_file = {PDB}\ndomain_def = {domain('bt')}\nrna_sequence = {SEQ}\n"
                 f"rna_model = tis\nrna_seed = 5\n")
    cfg.prepare_output_dir()
    topo.engine.setup_simulation(cfg, topo.engine.build_system(cfg))
    record = json.loads(Path("traj/traj_rna.json").read_text())
    assert record["rna_model"] == "tis" and "by design" in record["lambda_source"]
    assert record["phosphate_charge"] == -1.0 and record["terminal_charge"] == 0.0
    out = capsys.readouterr().out
    assert "Adding RNA: tis, 8 nucleotides, 25 beads, T = 300 K" in out
    assert "protein-RNA lambda: lambda = 0 by design" in out


def test_record_of_a_second_model(toy):
    cfg = config(f"rna_sequence = {SEQ}\nrna_model = toy\n")
    cfg.prepare_output_dir()
    topo.engine.setup_simulation(cfg, topo.engine.build_system(cfg))
    record = json.loads(Path("traj/traj_rna.json").read_text())
    assert record["rna_model"] == "toy" and record["temperature_K"] == 300
    assert "phosphate_charge" not in record
