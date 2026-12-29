"""Tests for a protein-RNA complex read from one structure file.

Fixture: PDB 5EN1, hnRNP A2/B1 with 7 RNA nucleotides resolved. STRIDE must be on PATH.
"""
import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("openmm")
import openmm as mm
from openmm import unit

import topo
from topo.core import rna
from topo.parameters.rna import tis

PDB = Path(__file__).resolve().parent / "data/5EN1_complex.pdb"
T = 300.0
MASS = {"P": 30.974, "O": 15.999, "C": 12.011, "N": 14.007}


@pytest.fixture(autouse=True)
def run_in_tmp(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)                  # STRIDE writes its cache here


def atoms():
    """[(atom name, residue name, chain, residue number, xyz in A)] of the fixture."""
    return [(l[12:16].strip(), l[17:20].strip(), l[21], int(l[22:26]),
             np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])]))
            for l in PDB.read_text().splitlines() if l.startswith("ATOM")]


def is_rna(line):
    return line.startswith("ATOM") and line[17:20].strip() in tis.BASES


def write(name, lines):
    path = Path(name)
    path.write_text("\n".join(lines) + "\nEND\n")
    return str(path)


def lines():
    return [l for l in PDB.read_text().splitlines() if l.startswith(("ATOM", "TER"))]


def positions(model):
    return np.array([list(p) for p in model.positions.value_in_unit(unit.nanometer)])


def energies(model, x):
    context = mm.Context(model.system, mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName("Reference"))
    context.setPositions(x)
    return {name: context.getState(getEnergy=True, groups={i}).getPotentialEnergy()
            .value_in_unit(unit.kilojoule_per_mole) for i, name in enumerate(model.forceGroups)}


def test_beads_are_centers_of_mass():
    sequence, x, chain, numbers = rna.read_rna(str(PDB))
    residues = {}
    for name, resname, _, number, xyz in atoms():
        if resname in tis.BASES:
            residues.setdefault(number, (resname, {}))[1][name] = xyz
    assert sequence == "".join(r[0] for r in residues.values())
    assert numbers == [str(n) for n in residues] and len(x) == 3 * len(sequence) + 1
    phosphate = {"P", "OP1", "OP2", "O5'"}
    for i, (_, a) in enumerate(residues.values()):
        base = {n for n in a if "'" not in n and n not in phosphate | {"OP3"}}
        sugar = {n for n in a if "'" in n} - {"O5'"}
        for bead, names in enumerate((phosphate, sugar, base)):
            if bead == 0 and "P" not in a:
                continue
            m = np.array([MASS[n[0]] for n in names])
            assert np.allclose(10 * x[3 * i + bead],
                               m @ np.array([a[n] for n in names]) / m.sum(), atol=2e-3)


def test_missing_phosphates_are_placed_as_in_an_ideal_chain():
    """Remove the first and terminal phosphates of a chain at equilibrium; both come back."""
    sequence = "GACU"
    x = rna.starting_coordinates(sequence, seed=2)
    first = rna._third_bead(x[1], x[3], x[2], tis.BOND_P_S[0], np.cos(tis.ANGLE_P_S_P[0]),
                            np.cos(tis.ANGLE_P_S_B["G"][0]), next_phosphate=False)
    last = rna._third_bead(x[10], x[9], x[11], tis.BOND_S_P[0], np.cos(tis.ANGLE_P_S_P[0]),
                           np.cos(tis.ANGLE_B_S_P["U"][0]), next_phosphate=True)
    assert np.allclose(first, x[0], atol=1e-6) and np.allclose(last, x[-1], atol=1e-6)


def test_complex_keeps_its_coordinates_and_uses_the_same_force_field():
    model = topo.models.buildProteinRNAModel(str(PDB), temperature=T, check_forces=False)
    protein_file = write("protein.pdb", [l for l in lines() if not is_rna(l)])
    protein = topo.models.buildCoarseGrainModel(protein_file, check_forces=False)
    sequence, x_rna, chain, _ = rna.read_rna(str(PDB))
    n = model.rna_start
    x = positions(model)
    assert n == protein.n_atoms and np.allclose(x[:n], positions(protein))
    assert np.allclose(x[n:], x_rna)
    assert [c.id for c in model.topology.chains()][-1] == chain and model.rna.seed is None
    # Only the starting coordinates come from the complex: the energies are those of the
    # model built from the protein alone and the sequence.
    separate = topo.models.buildProteinRNAModel(protein_file, sequence, T, seed=1,
                                                check_forces=False)
    a, b = energies(model, x), energies(separate, x)
    assert set(a) == set(b)
    for name in a:
        assert a[name] == pytest.approx(b[name], rel=1e-9, abs=1e-9), name


def rna_lines():
    return [l for l in lines() if is_rna(l)]


def numbers():
    return list(dict.fromkeys(int(l[22:26]) for l in rna_lines()))


def test_first_phosphate_may_be_absent():
    first = numbers()[0]
    kept = [l for l in rna_lines() if int(l[22:26]) != first
            or l[12:16].strip() not in ("P", "OP1", "OP2", "OP3")]
    x = 10 * rna.read_rna(write("a.pdb", kept))[1]
    assert np.isfinite(x).all() and np.linalg.norm(x[0] - x[1]) == pytest.approx(4.601)
    assert np.linalg.norm(x[-1] - x[-3]) == pytest.approx(3.8157)


@pytest.mark.parametrize("case, message", [
    ("none", "no RNA"), ("two chains", "2 RNA chains"), ("break", "broken between"),
    ("atom", "lacks N1"), ("modified", "PSU")])
def test_unusable_files_are_refused(case, message):
    nt, inner = rna_lines(), numbers()[3]
    if case == "none":
        nt = [l for l in lines() if not is_rna(l)]
    elif case == "two chains":
        nt = nt + ["TER"] + [l[:21] + "Z" + l[22:] for l in nt]
    elif case == "break":
        nt = [l for l in nt if int(l[22:26]) != inner]
    elif case == "atom":
        nt = [l for l in nt if int(l[22:26]) != inner or l[12:16].strip() != "N1"]
    else:
        nt = [l[:17] + "PSU" + l[20:] if int(l[22:26]) == inner else l for l in nt]
    with pytest.raises(ValueError, match=message):
        rna.read_rna(write("a.pdb", nt))


def config(text):
    Path("md.ini").write_text(f"pdb_file = {PDB}\nref_t = 300\nminimize = no\n"
                              f"output_dir = traj\n{text}")
    return topo.read_simulation_config("md.ini", verbose=False)


def test_runner_needs_only_the_structure_file():
    cfg = config("pbc = yes\nbox_dimension = 20\nn_copies = 2\nrna_phosphate_charge = -0.5\n")
    cfg.prepare_output_dir()
    built = topo.engine.build_system(cfg)
    topo.engine.setup_simulation(cfg, built)
    n = built.cgModel.n_atoms
    assert built.system.getNumParticles() == 2 * n
    record = json.loads(Path("traj/traj_rna.json").read_text())
    assert record["start"] == "pdb_file" and record["seed"] is None
    assert record["distance_nm"] is None and record["first_bead"] == built.cgModel.rna_start
    charge = built.cgModel.particles_charge[built.cgModel.rna_start:]
    assert min(charge) == -0.5


@pytest.mark.parametrize("text, message", [
    ("rna_sequence = UUU\n", "already contains RNA"), ("tcoupl = no\n", "tcoupl"),
    ("anneal = yes\nt_high = 600\nanneal_steps = 100\n", "one temperature")])
def test_settings_that_do_not_fit_are_refused(text, message):
    with pytest.raises(ValueError, match=message):
        config(text)
