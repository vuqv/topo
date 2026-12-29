"""Tests for one protein together with one RNA chain (OpenSpec change ``add-tis-mrna-model``).

The mixed system is compared with the protein alone and the RNA alone, which have their own
tests. What is left, the protein-RNA terms, is compared with a pair-by-pair numpy sum. Each
check runs for a folded, a mixed and a fully disordered protein.

Fixture: P0CX28 (106 residues), as in ``test_idr_force.py``. STRIDE must be on PATH.
"""
import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("openmm")
import openmm as mm
from openmm import unit

import topo
from topo.core import rna as rna_module

PDB = Path(__file__).resolve().parents[1] / "tutorials/A1_single_domain_quickstart/P0CX28_clean.pdb"
pytestmark = pytest.mark.skipif(not PDB.exists(), reason=f"fixture PDB missing: {PDB}")

N_RES = 106
SEQ = "GACUUGCAAG"
RMIN_2 = {"P": 1.89, "S": 2.61, "PT": 1.89, "A": 2.52, "C": 2.43, "G": 2.70, "U": 2.43}  # A
KINDS = {"folded": 0, "mixed": 20, "disordered": N_RES}      # last disordered residue
AH = "IDR and RNA Non-Bonded Energy"
T = 310.0


def domain(tmp_path, kind):
    if KINDS[kind] == 0:
        return None
    path = tmp_path / f"{kind}.yaml"
    path.write_text(f"n_residues: {N_RES}\ndisordered:\n  residues: [1-{KINDS[kind]}]\n")
    return str(path)


def build(tmp_path, kind, **kwargs):
    return topo.models.buildProteinRNAModel(str(PDB), SEQ, T, seed=1, check_forces=False,
                                            domain_def=domain(tmp_path, kind), **kwargs)


def coordinates(model):
    return np.array([list(p) for p in model.positions.value_in_unit(unit.nanometer)])


def energies(system, x, names):
    context = mm.Context(system, mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName("Reference"))
    context.setPositions(np.asarray(x))
    return {name: context.getState(getEnergy=True, groups={i}).getPotentialEnergy()
            .value_in_unit(unit.kilojoule_per_mole) for i, name in enumerate(names)}


def groups(force):
    return [tuple(set(g) for g in force.getInteractionGroupParameters(i))
            for i in range(force.getNumInteractionGroups())]


def excluded(force):
    return {tuple(sorted(force.getExclusionParticles(i))) for i in range(force.getNumExclusions())}


@pytest.mark.parametrize("kind", KINDS)
def test_energies_match_the_parts_and_a_pair_sum(tmp_path, kind):
    model = build(tmp_path, kind)
    n = model.rna_start
    assert n == N_RES and model.n_atoms == N_RES + 3 * len(SEQ) + 1
    protein = topo.models.buildCoarseGrainModel(str(PDB), domain_def=domain(tmp_path, kind),
                                                check_forces=False)
    rna = topo.models.buildRNAModel(SEQ, T, seed=1, check_forces=False)

    # Push the RNA into the protein, and shake everything, so that all terms are sampled.
    x = coordinates(model)
    rng = np.random.default_rng(3)
    x[n:] += x[:n].mean(0) - x[n:].mean(0)
    x += rng.normal(0, 0.02, x.shape)

    names = list(model.forceGroups)
    assert len(names) == len(model.system.getForces()) == 8
    mixed = energies(model.system, x, names)
    p = energies(protein.system, x[:n], protein.forceGroups)
    r = energies(rna.system, x[n:], rna.forceGroups)

    radius = np.array([RMIN_2[t] for t in model.rna.types]) / 10
    d = np.linalg.norm(x[:n, None] - x[None, n:], axis=-1)
    contact = np.array(protein.particle_rmin_2)[:, None] + radius[None]
    wca = np.where(d < contact, 0.8368 * ((contact / d) ** 12 - 2 * (contact / d) ** 6 + 1), 0)
    assert (wca > 0).sum() > 20                              # contacts are really sampled
    q = np.outer(protein.particles_charge, rna.particles_charge)
    t = np.clip((d - 1.8) / 0.2, 0, 1)
    switch = 1 - 10 * t ** 3 + 15 * t ** 4 - 6 * t ** 5
    yukawa = 138.935458 / 78.5 * q / d * np.exp(-d) * switch
    assert (q > 0).any() and (q < 0).any()

    expected = {
        "Harmonic Bond Energy": p["Harmonic Bond Energy"] + r["Harmonic Bond Energy"],
        "Harmonic Angle Energy": r["Harmonic Angle Energy"],
        "Stacking Energy": r["Stacking Energy"],
        "Gaussian Angle Energy": p["Gaussian Angle Energy"],
        "Periodic Torsion Energy": p["Periodic Torsion Energy"],
        "Custom Non-Bonded Energy": p["Custom Non-Bonded Energy"],
        "Yukawa Energy": p["Yukawa Energy"] + r["Yukawa Energy"] + yukawa.sum(),
        AH: p.get("IDR Non-Bonded Energy", 0) + r["RNA Excluded Volume Energy"] + wca.sum()}
    assert set(mixed) == set(expected)
    for name, value in expected.items():
        assert mixed[name] == pytest.approx(value, rel=1e-6, abs=1e-6), name


@pytest.mark.parametrize("kind", KINDS)
def test_each_pair_has_one_short_range_force(tmp_path, kind):
    model = build(tmp_path, kind)
    n_total, n = model.n_atoms, model.rna_start
    count = np.zeros((2, n_total, n_total), int)
    for k, force in enumerate((model.custom_non_bonded_force, model.idr_non_bonded_force)):
        for a, b in groups(force):
            m = np.zeros((n_total, n_total), bool)
            m[np.ix_(sorted(a), sorted(b))] = True
            count[k] |= m | m.T
    off = ~np.eye(n_total, dtype=bool)
    assert np.all(count.sum(0)[off] == 1)
    folded = np.zeros(n_total, bool)
    folded[KINDS[kind]:n] = True
    assert np.array_equal(count[0][off].astype(bool), np.outer(folded, folded)[off])


@pytest.mark.parametrize("kind", KINDS)
def test_exclusions_are_those_of_the_parts(tmp_path, kind):
    model = build(tmp_path, kind)
    n = model.rna_start
    protein = topo.models.buildCoarseGrainModel(str(PDB), domain_def=domain(tmp_path, kind),
                                                check_forces=False)
    rna = topo.models.buildRNAModel(SEQ, T, seed=1, check_forces=False)
    expected = excluded(protein.yukawaForce) | {(i + n, j + n) for i, j in excluded(rna.yukawaForce)}
    for force in (model.yukawaForce, model.custom_non_bonded_force, model.idr_non_bonded_force):
        assert excluded(force) == expected


def test_contact_distance_of_a_disordered_lysine(tmp_path):
    model = build(tmp_path, "disordered")
    lys = next(i for i, a in enumerate(model.atoms) if a.residue.name == "LYS")
    assert model.rmin_matrix[lys, model.rna_start] == pytest.approx(0.5462, abs=1e-4)


def test_rigid_protein_bonds_leave_rna_bonds_flexible(tmp_path):
    model = build(tmp_path, "mixed", constraints="AllBonds")
    constrained = {i for c in range(model.system.getNumConstraints())
                   for i in model.system.getConstraintParameters(c)[:2]}
    assert model.system.getNumConstraints() == N_RES - 1 and max(constrained) < model.rna_start
    assert model.harmonicBondForce.getNumBonds() == 3 * len(SEQ)
    flexible = build(tmp_path, "mixed")          # the default
    assert flexible.system.getNumConstraints() == 0
    assert flexible.harmonicBondForce.getNumBonds() == N_RES - 1 + 3 * len(SEQ)


def test_starting_position(tmp_path):
    model = build(tmp_path, "mixed")
    x, n = coordinates(model), model.rna_start
    original = topo.models.buildCoarseGrainModel(str(PDB), check_forces=False)
    assert np.allclose(x[:n], coordinates(original))
    gap = np.linalg.norm(x[:n, None] - x[None, n:], axis=-1).min()
    assert 1.0 - 1e-9 <= gap <= 1.1
    # A rigid move: the RNA keeps its shape and handedness.
    a, b = x[n:] - x[n:].mean(0), coordinates(model.rna)
    b = b - b.mean(0)
    u, s, vt = np.linalg.svd(b.T @ a)
    assert np.linalg.det(u @ vt) == pytest.approx(1) and np.allclose(b @ u @ vt, a)
    protein, chain = x[:n], coordinates(model.rna)
    moved = [rna_module.place_next_to(protein, chain, 1.0, s) for s in (1, 1, 2)]
    assert np.array_equal(moved[0], moved[1]) and not np.allclose(moved[0], moved[2])


def test_two_copies_double_every_term(tmp_path):
    model = build(tmp_path, "mixed")
    full, _, positions = topo.make_noninteracting_copies(
        model.system, model.topology, model.positions, n_copies=2, shift=0.0 * unit.nanometer)
    one = energies(model.system, coordinates(model), model.forceGroups)
    two = energies(full, positions.value_in_unit(unit.nanometer), model.forceGroups)
    for name in one:
        assert two[name] == pytest.approx(2 * one[name], rel=1e-9, abs=1e-9), name


def test_runner_with_both_inputs(tmp_path):
    from openmm.app import CharmmPsfFile, PDBFile
    ini = tmp_path / "md.ini"
    ini.write_text(f"pdb_file = {PDB}\ndomain_def = {domain(tmp_path, 'mixed')}\n"
                   f"rna_sequence = {SEQ}\nrna_seed = 5\nref_t = 310\nminimize = no\n"
                   f"pbc = yes\nbox_dimension = 30\noutput_dir = {tmp_path / 'traj'}\n")
    cfg = topo.read_simulation_config(str(ini), verbose=False)
    cfg.prepare_output_dir()
    built = topo.engine.build_system(cfg)
    topo.engine.setup_simulation(cfg, built)
    n = N_RES + 3 * len(SEQ) + 1
    assert built.system.getNumParticles() == n and built.system.usesPeriodicBoundaryConditions()
    record = json.loads((tmp_path / "traj/traj_rna.json").read_text())
    assert record["first_bead"] == N_RES and record["seed"] == 5 and record["distance_nm"] == 1.0
    assert CharmmPsfFile(cfg.output_path(".psf")).topology.getNumAtoms() == n
    assert len(PDBFile(cfg.output_path("_start.pdb")).getPositions()) == n
    assert len(PDBFile(str(tmp_path / "traj/P0CX28_clean_CA.pdb")).getPositions()) == N_RES


def test_copies_keep_the_periodic_box(tmp_path):
    protein = topo.models.buildCoarseGrainModel(str(PDB), box_dimension=[12, 13, 14],
                                                check_forces=False)
    full, _, positions = topo.make_noninteracting_copies(
        protein.system, protein.topology, protein.positions, n_copies=2)
    box = [v[i].value_in_unit(unit.nanometer)
           for i, v in enumerate(full.getDefaultPeriodicBoxVectors())]
    assert box == [12, 13, 14]
    mm.Context(full, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
