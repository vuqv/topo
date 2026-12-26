"""The CALVADOS RNA chain, ``rna_model = calvados2`` (OpenSpec change ``add-rna-model-choice``).

Each term is checked against a separate numpy calculation with the numbers typed in here, and
all energies and forces against the CALVADOS package. The reference file holds six chain
shapes of 30 nucleotides, evaluated with CALVADOS commit b17e255 (293 K, 100 mM salt, its own
electrostatics) by force; the shapes were generated for this test.
"""
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("openmm")
import openmm as mm
from openmm import unit

import topo
from topo.core import rna

DATA = Path(__file__).resolve().parent / "data"
SIGMA, LAMBDA = {"P": 0.6954, "B": 0.6238}, {"P": 0.0, "B": 1.18}
EPS = 0.8368


def build(sequence="GACUUGCAAG", **kwargs):
    kwargs.setdefault("seed", 1)
    return topo.models.buildRNAModel(sequence, rna_model="calvados2", check_forces=False, **kwargs)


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


def reference_energies(x):
    """The five terms with TOPO's electrostatics, from the published equations."""
    n = len(x) // 2
    d = lambda i, j: np.linalg.norm(x[i] - x[j])
    bond = sum(0.5 * 1400 * (d(2 * i, 2 * i + 2) - 0.59) ** 2 for i in range(n - 1))
    bond += sum(0.5 * 2200 * (d(2 * i, 2 * i + 1) - 0.54) ** 2 for i in range(n))
    angle = 0.0
    for i in range(n - 2):
        a, b = x[2 * i] - x[2 * i + 2], x[2 * i + 4] - x[2 * i + 2]
        theta = np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b))
        angle += 0.5 * 4.2 * (theta - np.pi) ** 2
    stack = sum(15 * lj(d(2 * i + 1, 2 * i + 3), 0.4, 1.18) for i in range(n - 1))
    short = yukawa = 0.0
    for i in range(2 * n):
        for j in range(i + 1, 2 * n):
            a, b = "PB"[i % 2], "PB"[j % 2]
            step = j // 2 - i // 2
            if step == 0 or (a == b == "P" and step <= 2) or (a == b == "B" and step == 1):
                continue
            r = d(i, j)
            if r < 2:
                short += lj(r, (SIGMA[a] + SIGMA[b]) / 2, (LAMBDA[a] + LAMBDA[b]) / 2) * switch(r)
                if a == b == "P":
                    yukawa += 138.935458 / 78.5 / r * np.exp(-r) * switch(r)
    return {"Harmonic Bond Energy": bond, "Harmonic Angle Energy": angle,
            "Stacking Energy": stack, "RNA Non-Bonded Energy": short, "Yukawa Energy": yukawa}


# ------------------------------------------------------------------------- the chain
def test_beads():
    model = build()
    n = 10
    assert model.n_atoms == 2 * n == model.system.getNumParticles()
    assert model.particles_charge == [-1.0, 0.0] * n
    assert model.particles_mass == [194.1, 126.3] * n
    assert model.particle_rmin_2[:2] == pytest.approx([0.3903, 0.3501], abs=1e-4)
    assert model.harmonicBondForce.getNumBonds() == 2 * n - 1
    assert model.harmonicAngleForce.getNumAngles() == n - 2
    assert model.stackingForce.getNumBonds() == n - 1
    assert len(model.forceGroups) == len(model.system.getForces()) == 5


def test_lambda_file():
    table = build().lambda_table
    assert table.pairs_with == "calvados2" and table.epsilon_kj == EPS
    assert table.rna.to_dict() == {"P": {"P": 0, "B": 0.59}, "B": {"P": 0.59, "B": 1.18}}
    assert table.protein.loc["TRP"].tolist() == [0.4947, 1.0847]
    assert table.protein.loc["GLU"].tolist() == [0.0003, 0.5903]


def test_exclusions():
    model = build()
    P, B = (lambda i: 2 * i), (lambda i: 2 * i + 1)
    expected = ({(P(i), B(i)) for i in range(10)} | {(P(i), P(i + 1)) for i in range(9)}
                | {(P(i), P(i + 2)) for i in range(8)} | {(B(i), B(i + 1)) for i in range(9)})
    assert (P(0), B(1)) not in expected and (B(0), P(1)) not in expected
    for force in (model.yukawaForce, model.idr_non_bonded_force):
        assert excluded(force) == expected


def test_stacking_minimum():
    model = build("GA")
    for r, value in ((2 ** (1 / 6) * 0.4, -14.811), (0.4, 15 * lj(0.4, 0.4, 1.18))):
        x = np.array([[0, 0, 0], [0, 0.54, 0], [5, 0, 0], [0, 0.54, r]])
        assert evaluate(model.system, x, model.forceGroups)[0]["Stacking Energy"] \
            == pytest.approx(value, abs=1e-3)


@pytest.mark.parametrize("n, seed", [(30, 1), (30, 2), (200, 1), (1274, 1)])
def test_start_has_ideal_bonds_and_no_overlap(n, seed):
    x = rna.calvados2_rna.starting_coordinates("U" * n, seed)
    assert np.allclose(np.linalg.norm(x[2::2] - x[:-2:2], axis=1), 0.59)
    assert np.allclose(np.linalg.norm(x[1::2] - x[::2], axis=1), 0.54)
    gap = np.linalg.norm(x[:, None] - x[None], axis=-1) - rna._calvados2_contacts(n)
    gap[tuple(np.array(rna._calvados2_exclusions(n)).T)] = np.inf
    assert gap[np.triu_indices(2 * n, 1)].min() >= 0
    assert np.array_equal(x, rna.calvados2_rna.starting_coordinates("U" * n, seed))
    assert not np.allclose(x, rna.calvados2_rna.starting_coordinates("U" * n, seed + 5))


# -------------------------------------------------------------------------- energies
@pytest.mark.parametrize("shape", range(6))
def test_every_term_matches_the_equations(shape):
    model = build("GACUU" * 6)
    with np.load(DATA / "calvados_rna_reference.npz") as ref:
        x = ref["x"][shape]
    got = evaluate(model.system, x, model.forceGroups)[0]
    expected = reference_energies(x)
    assert set(got) == set(expected)
    for name, value in expected.items():
        assert got[name] == pytest.approx(value, rel=1e-9), name


def use_published_nonbonded(model, factor, kappa, cutoff):
    """CALVADOS electrostatics, and its plain 2 nm cutoff of the short-range force."""
    force = model.yukawaForce
    names = [force.getGlobalParameterName(i) for i in range(force.getNumGlobalParameters())]
    for name, value in (("factor", factor), ("epsilon_r", 1.0), ("lD", 1 / kappa)):
        force.setGlobalParameterDefaultValue(names.index(name), value)
    force.setCutoffDistance(cutoff)
    for f in (force, model.idr_non_bonded_force):
        f.setUseSwitchingFunction(False)
    return mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(model.system))


def test_energies_and_forces_match_the_calvados_package():
    """CALVADOS shifts its nonbonded energies to zero at the cutoff. The shift is a constant
    for each pair, so the forces must be equal and the energies equal after adding it."""
    model = build("U" * 30)
    with np.load(DATA / "calvados_rna_reference.npz") as ref:
        ref = {key: ref[key] for key in ref.files}
    factor, kappa, cutoff = ref["yukawa"]
    # The forces belong to the system: change the system's own copies.
    model.yukawaForce, model.idr_non_bonded_force = (
        next(f for f in model.system.getForces() if f.getForceGroup() == i)
        for i, name in enumerate(model.forceGroups)
        if name in ("Yukawa Energy", "RNA Non-Bonded Energy"))
    system = use_published_nonbonded(model, factor, kappa, cutoff)
    skip = excluded(model.yukawaForce)
    shift = lambda sigma: (sigma / 2) ** 12 - (sigma / 2) ** 6
    for k, x in enumerate(ref["x"]):
        energy, forces = evaluate(system, x, model.forceGroups)
        energy["Stacking Energy"] -= 29 * 15 * 4 * EPS * 1.18 * shift(0.4)
        for i in range(60):
            for j in range(i + 1, 60):
                r = np.linalg.norm(x[i] - x[j])
                if (i, j) in skip:
                    continue
                if r < 2:
                    a, b = "PB"[i % 2], "PB"[j % 2]
                    energy["RNA Non-Bonded Energy"] -= (
                        4 * EPS * (LAMBDA[a] + LAMBDA[b]) / 2 * shift((SIGMA[a] + SIGMA[b]) / 2))
                if r < cutoff and i % 2 == j % 2 == 0:
                    energy["Yukawa Energy"] -= factor * np.exp(-kappa * cutoff) / cutoff
        for g, name in enumerate(ref["names"]):
            assert energy[name] == pytest.approx(ref["energy"][k, g], rel=1e-6, abs=1e-6), name
            size = max(1.0, np.abs(ref["forces"][k, g]).max())
            assert np.allclose(forces[name], ref["forces"][k, g], rtol=0, atol=1e-6 * size), name


def test_sequence_has_no_effect():
    a, b = build("U" * 12), build("GACUGACUGACU")
    x = coordinates(a) * 0.9
    assert evaluate(a.system, x, a.forceGroups)[0] == evaluate(b.system, x, b.forceGroups)[0]


def test_two_copies_double_every_term():
    model = build()
    full, _, positions = topo.make_noninteracting_copies(
        model.system, model.topology, model.positions, n_copies=2, shift=0.0 * unit.nanometer)
    one = evaluate(model.system, coordinates(model), model.forceGroups)[0]
    two = evaluate(full, positions.value_in_unit(unit.nanometer), model.forceGroups)[0]
    assert two == pytest.approx({k: 2 * v for k, v in one.items()}, rel=1e-9, abs=1e-9)


def test_run_without_a_fixed_temperature(tmp_path):
    """Annealing is allowed, because no parameter depends on the temperature."""
    path = tmp_path / "md.ini"
    path.write_text("rna_sequence = GACU\nrna_model = calvados2\nref_t = 300\nanneal = yes\n"
                    f"t_high = 400\nanneal_steps = 10\noutput_dir = {tmp_path / 'traj'}\n")
    cfg = topo.read_simulation_config(str(path), verbose=False)
    cfg.prepare_output_dir()
    built = topo.engine.build_system(cfg)
    assert built.system.getNumParticles() == 8
