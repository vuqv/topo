"""Runner behaviour found in the reviews of 2026-12-27: the native CA file, placement in a
periodic box, restart at another temperature, ``tcoupl = no``, restart without a checkpoint,
and the record of a start from ``init_position``."""
import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("openmm")
from openmm import unit
from openmm.app import PDBFile

import topo
from topo.core.rna import closest_distance, place_next_to

ROOT = Path(__file__).resolve().parents[1]
PDB = ROOT / "tutorials/A1_single_domain_quickstart/P0CX28_clean.pdb"
COMPLEX = ROOT / "tests/data/5EN1_complex.pdb"
MODELS = ["tis", "calvados2", "hps_urry"]


@pytest.fixture(autouse=True)
def run_in_tmp(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)


def config(**settings):
    options = dict(ref_t=300, device="CPU", ppn=1, output_dir="traj", md_steps=20, nstxout=10,
                   nstlog=10, nstchk=10, minimize="no")
    options.update(settings)
    Path("md.ini").write_text("".join(f"{k} = {v}\n" for k, v in options.items() if v is not None))
    cfg = topo.read_simulation_config("md.ini", verbose=False)
    cfg.prepare_output_dir()
    return cfg


def setup(**settings):
    cfg = config(**settings)
    return cfg, topo.engine.setup_simulation(cfg, topo.engine.build_system(cfg))


def checkpoint(**settings):
    """A run of a few steps that left a checkpoint, a trajectory and a log."""
    cfg, run = setup(**settings)
    topo.engine.attach_reporters(cfg, run.simulation, total_steps=cfg.md_steps)
    run.simulation.step(cfg.md_steps)
    run.simulation.saveCheckpoint(cfg.checkpoint_path())
    run.simulation.reporters.clear()


# ---------------------------------------------------------------- native CA structure
def ca_atoms(path):
    return np.array([[float(l[k:k + 8]) for k in (30, 38, 46)] for l in Path(path).read_text().splitlines()
                     if l.startswith("ATOM") and l[12:16].strip() == "CA" and l[16] in " A"])


@pytest.mark.parametrize("model", [None] + MODELS)
def test_native_file_is_the_input_structure(model):
    """Also after minimization, and also after a restart."""
    extra = {} if model is None else dict(rna_sequence="GACUUGCA", rna_seed=1, rna_model=model)
    cfg = config(pdb_file=PDB, minimize="yes", **extra)
    built = topo.engine.build_system(cfg)
    n = 106
    native = Path("traj/P0CX28_clean_CA.pdb")
    assert np.allclose(ca_atoms(native), ca_atoms(PDB), atol=1.1e-3)
    moved = 10 * np.array([list(p) for p in built.cgModel.positions._value])[:n] - ca_atoms(PDB)
    assert np.abs(moved).max() > 0.1                    # minimization did change the model
    Path(cfg.checkpoint_path()).touch()
    native.unlink()
    topo.engine.build_system(config(pdb_file=PDB, minimize="yes", restart="yes", **extra))
    assert np.allclose(ca_atoms(native), ca_atoms(PDB), atol=1.1e-3)


# ------------------------------------------------------------------- periodic images
def line(n, step):
    return np.column_stack([np.arange(n) * step, np.zeros(n), np.zeros(n)])


def test_closest_distance_uses_the_images():
    a, b = np.array([[0.5, 5, 5]]), np.array([[9.0, 5, 5], [25.0, 5, 5]])
    assert closest_distance(a, b) == pytest.approx(8.5)
    assert closest_distance(a, b, [10, 10, 10]) == pytest.approx(1.5)
    assert closest_distance(a - 10, b, [10, 10, 10]) == pytest.approx(1.5)


def test_long_rna_keeps_its_distance_to_every_image():
    protein, chain, box = line(20, 0.3), line(80, 0.45), [40.0, 40.0, 40.0]
    retried = 0
    for seed in range(30):
        x = place_next_to(protein, chain, 12.0, seed, box)
        assert 12.0 - 1e-6 <= closest_distance(protein, x, box) <= 12.1 + 1e-6
        assert np.allclose(np.linalg.norm(x[1:] - x[:-1], axis=1), 0.45)
        retried += not np.allclose(x, place_next_to(protein, chain, 12.0, seed))
    assert 0 < retried < 30


def test_short_rna_is_placed_as_without_a_box():
    protein, chain = line(20, 0.3), line(10, 0.45)
    for seed in range(5):
        assert np.array_equal(place_next_to(protein, chain, 1.0, seed, [40, 40, 40]),
                              place_next_to(protein, chain, 1.0, seed))


def test_impossible_distance_stops():
    with pytest.raises(ValueError, match=r"Could not place the RNA 12 nm .* box of 20 x 20 x 20 nm"):
        place_next_to(line(20, 0.3), line(80, 0.45), 12.0, 1, [20.0] * 3, max_tries=20)


@pytest.mark.parametrize("box", [None, [40.0] * 3])
def test_both_limits_of_the_distance_hold(box):
    """An RNA can slide past a sparse protein. The direct approach along the first direction
    then ends too far away, and another direction is needed."""
    protein = np.array([[0, 0, 0], [0, 6.0, 0], [6.0, 0, 0], [0, 0, 6.0]])
    for seed in range(40):
        x = place_next_to(protein, line(6, 0.4), 0.4, seed, box)
        assert 0.4 - 1e-6 <= closest_distance(protein, x, box) <= 0.5 + 1e-6
    with pytest.raises(ValueError, match="Could not place the RNA 0.4 nm"):
        for seed in range(40):
            place_next_to(protein, line(6, 0.4), 0.4, seed, box, max_tries=1)


def test_record_holds_the_three_distances():
    cfg = config(pdb_file=PDB, rna_sequence="GACUUGCA", rna_seed=1, rna_distance=1.0, minimize="yes",
                 pbc="yes", box_dimension=20)
    built = topo.engine.build_system(cfg)
    topo.engine.setup_simulation(cfg, built)
    model = built.cgModel
    record = json.loads(Path("traj/traj_rna.json").read_text())
    x = np.array([list(p) for p in model.positions._value])
    assert record["distance_nm"] == 1.0 and 1.0 <= record["distance_generated_nm"] <= 1.1
    assert record["distance_start_nm"] == pytest.approx(
        closest_distance(x[:106], x[106:], [20] * 3), abs=1e-3)
    assert record["distance_start_nm"] < record["distance_generated_nm"]


# ---------------------------------------------------------------- start from init_position
def start_state(run, copies=1):
    x = run.simulation.context.getState(getPositions=True).getPositions()._value
    x = np.array([list(p) for p in x])
    saved = np.array([list(p) for p in PDBFile("traj/traj_start.pdb").getPositions()._value])
    return x.reshape(copies, -1, 3), saved, json.loads(Path("traj/traj_rna.json").read_text())


SYSTEM = dict(pdb_file=PDB, rna_sequence="ACGU", rna_seed=2, pbc="yes", box_dimension=20)


def test_supplied_start_is_the_one_recorded():
    setup(rna_distance=5, **SYSTEM)
    Path("traj/traj_start.pdb").rename("given.pdb")
    _, run = setup(rna_distance=1, init_position="given.pdb", **SYSTEM)
    x, saved, record = start_state(run)
    assert np.allclose(saved, x[0], atol=1e-4)
    distance = closest_distance(x[0, :106], x[0, 106:], [20] * 3)
    assert 5.0 <= distance <= 5.1 and record["distance_start_nm"] == pytest.approx(distance, abs=1e-3)
    assert record["start"] == "init_position" and record["init_position"] == "given.pdb"
    assert record["distance_nm"] is None and record["distance_generated_nm"] is None


def test_every_supplied_copy_is_recorded():
    """Three copies with their own start. The saved file can be used as init_position again."""
    cfg, run = setup(rna_distance=2, n_copies=3, **SYSTEM)
    one, saved, record = start_state(run, 3)
    assert len(saved) == one.shape[1] and isinstance(record["distance_start_nm"], float)
    moved = one.copy()
    for i in range(3):
        moved[i, 106:, 0] += 0.5 * i
    topology = topo.engine.build_system(cfg).topology
    with open("given.pdb", "w") as file:
        PDBFile.writeFile(topology, moved.reshape(-1, 3) * unit.nanometer, file)
    for given in ("given.pdb", "again.pdb"):
        _, run = setup(n_copies=3, init_position=given, **SYSTEM)
        x, saved, record = start_state(run, 3)
        assert np.allclose(x, moved, atol=2e-4) and np.allclose(saved, x.reshape(-1, 3), atol=1e-4)
        expected = [closest_distance(c[:106], c[106:], [20] * 3) for c in x]
        assert record["distance_start_nm"] == pytest.approx(expected, abs=1e-3)
        assert len(set(record["distance_start_nm"])) == 3
        Path("traj/traj_start.pdb").rename("again.pdb")


def test_no_record_for_an_unusable_start():
    setup(**SYSTEM)
    Path("traj/traj_start.pdb").rename("given.pdb")
    Path("traj/traj_rna.json").unlink()
    with pytest.raises(SystemExit, match="must match"):
        setup(init_position="given.pdb", **dict(SYSTEM, rna_sequence="ACGUA"))
    assert not Path("traj/traj_rna.json").exists() and not Path("traj/traj_start.pdb").exists()


# --------------------------------------------------------- restart at a new temperature
def test_tis_restart_needs_the_same_temperature():
    checkpoint(rna_sequence="ACGU", rna_seed=2, ref_t=293.15)
    files = {p: p.read_bytes() for p in Path("traj").iterdir()}
    with pytest.raises(ValueError, match=r"written at 293\.15 K, but ref_t = 310 K"):
        setup(rna_sequence="ACGU", rna_seed=2, ref_t=310, restart="yes")
    changed = {p.name for p in Path("traj").iterdir() if files.get(p) != p.read_bytes()}
    assert changed <= {"traj.psf"}                      # no frame, log line or record was written
    _, run = setup(rna_sequence="ACGU", rna_seed=2, ref_t=293.15, restart="yes")
    assert run.restart_active and run.done_steps == 20
    assert run.simulation.context.getParameter("stacking_T") == 293.15


@pytest.mark.parametrize("model", ["calvados2", "hps_urry"])
def test_other_models_can_change_the_temperature(model):
    checkpoint(rna_sequence="ACGU", rna_seed=2, rna_model=model, ref_t=293.15)
    assert setup(rna_sequence="ACGU", rna_seed=2, rna_model=model, ref_t=310, restart="yes")[1].restart_active


# -------------------------------------------------------------------- tcoupl = no
@pytest.mark.parametrize("system", [dict(pdb_file=PDB)] + [dict(rna_sequence="ACGU", rna_model=m) for m in MODELS],
                         ids=["protein"] + MODELS)
def test_thermostat_is_required(system):
    with pytest.raises(ValueError, match="tcoupl = no is not supported.*Set tcoupl = yes"):
        config(tcoupl="no", **system)


@pytest.mark.parametrize("model", MODELS)
def test_every_model_reaches_the_dynamics(model):
    _, run = setup(rna_sequence="ACGU", rna_seed=1, rna_model=model)
    run.simulation.step(5)
    energy = run.simulation.context.getState(getEnergy=True).getPotentialEnergy()._value
    assert np.isfinite(energy) and run.simulation.integrator.getTemperature()._value == 300


# ------------------------------------------------------- restart without a checkpoint
@pytest.mark.parametrize("seed", [2, None])
def test_restart_without_a_checkpoint_is_a_complete_fresh_run(seed):
    _, run = setup(rna_sequence="ACGU", rna_seed=seed, restart="yes")
    assert not run.restart_active
    record = json.loads(Path("traj/traj_rna.json").read_text())
    start = 0.1 * np.array([[float(l[k:k + 8]) for k in (30, 38, 46)]
                            for l in Path("traj/traj_start.pdb").read_text().splitlines()
                            if l.startswith(("ATOM", "HETATM"))])
    again = topo.models.buildRNAModel("ACGU", 300, seed=record["seed"], check_forces=False)
    assert np.allclose(start, np.array([list(p) for p in again.positions._value]), atol=1e-3)


def test_restart_without_a_checkpoint_minimizes():
    cfg = config(pdb_file=COMPLEX, minimize="yes", restart="yes")
    assert cfg.build_kwargs()["minimize"] and cfg.build_kwargs()["check_forces"]
    Path(cfg.checkpoint_path()).touch()
    assert not cfg.build_kwargs()["minimize"] and not cfg.build_kwargs()["check_forces"]


def test_restart_keeps_the_original_record():
    checkpoint(rna_sequence="ACGU", rna_seed=2)
    files = [Path("traj/traj_rna.json"), Path("traj/traj_start.pdb")]
    before = [p.read_bytes() for p in files]
    setup(rna_sequence="ACGU", rna_seed=5, restart="yes")
    assert [p.read_bytes() for p in files] == before
