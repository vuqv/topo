"""The CALVADOS RNA chain, ``rna_model = calvados2`` (OpenSpec change ``add-rna-model-choice``).

Each term is checked against a separate numpy calculation with the numbers typed in here, and
all energies and forces against the CALVADOS package. The reference file holds six chain
shapes of 30 nucleotides, evaluated with CALVADOS commit b17e255 (293 K, 100 mM salt, its own
electrostatics) by force; the shapes were generated for this test.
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


# --------------------------------------------------------------------- with a protein
@pytest.fixture
def in_tmp(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)                  # STRIDE writes its cache here


def residue_lambda():
    """CALVADOS 2 values, from the like-residue pairs of the protein's own table."""
    text = (DATA.parents[1] / "topo/parameters/data/idr/calvados2.yaml").read_text()
    table = yaml.safe_load(text)["lambda"]
    return {name: row[name] for name, row in table.items()}


@pytest.mark.parametrize("last", [0, 20, 106])
def test_protein_rna_pairs(last, in_tmp):
    """Folded, partly disordered and disordered protein: the protein-RNA energy equals a pair
    sum with (lambda_residue + lambda_bead) / 2, and the other terms are those of each molecule
    alone."""
    folded = f"intra_domains:\n  A: {{residues: [{last + 1}-106], nscale: 2.5}}\n" if last < 106 else ""
    idr = f"disordered:\n  residues: [1-{last}]\n  model: calvados2\n" if last else ""
    Path("domain.yaml").write_text(f"n_residues: 106\n{folded}{idr}")
    options = dict(domain_def="domain.yaml", check_forces=False)
    sequence = "GACUUGCA"
    model = topo.models.buildProteinRNAModel(str(PDB), sequence, seed=1, rna_model="calvados2",
                                             **options)
    alone = topo.models.buildCoarseGrainModel(str(PDB), **options)
    chain = build(sequence)
    n = model.rna_start
    x = coordinates(model)
    x[n:] += x[:n].mean(0) - x[n:].mean(0)
    x += np.random.default_rng(3).normal(0, 0.02, x.shape)
    value = residue_lambda()
    short = yukawa = 0.0
    contacts = 0
    for i, atom in enumerate(alone.atoms):
        for j in range(len(x) - n):
            bead, r = "PB"[j % 2], np.linalg.norm(x[i] - x[n + j])
            if r >= 2:
                continue
            contact = alone.particle_rmin_2[i] + 2 ** (1 / 6) * SIGMA[bead] / 2
            lam = (value[atom.residue.name] + LAMBDA[bead]) / 2
            short += lj(r, contact / 2 ** (1 / 6), lam) * switch(r)
            contacts += r < 1.2 * contact
            if bead == "P":
                yukawa -= (138.935458 / 78.5 * alone.particles_charge[i] / r * np.exp(-r)
                           * switch(r))
    assert contacts > 50
    mixed = evaluate(model.system, x, model.forceGroups)[0]
    protein = evaluate(alone.system, x[:n], alone.forceGroups)[0]
    rna_only = evaluate(chain.system, x[n:], chain.forceGroups)[0]
    # The table holds lambda with 4 decimals; that rounding is the only difference.
    assert mixed.pop("IDR and RNA Non-Bonded Energy") == pytest.approx(
        protein.pop("IDR Non-Bonded Energy", 0) + rna_only.pop("RNA Non-Bonded Energy") + short,
        rel=1e-4)
    assert mixed.pop("Yukawa Energy") == pytest.approx(
        protein.pop("Yukawa Energy") + rna_only.pop("Yukawa Energy") + yukawa, rel=1e-6)
    for name, energy in mixed.items():
        assert energy == pytest.approx(protein.get(name, 0) + rna_only.get(name, 0), rel=1e-8,
                                       abs=1e-8), name
    expected = excluded(alone.yukawaForce) | {(a + n, b + n) for a, b in chain.rna_exclusions}
    for force in (model.yukawaForce, model.idr_non_bonded_force, model.custom_non_bonded_force):
        assert excluded(force) == expected


# ------------------------------------------------------------------ from a structure file
def rna_atoms():
    """{residue number: (base, {atom: xyz in A})} of the complex."""
    out = {}
    for l in COMPLEX.read_text().splitlines():
        if l.startswith("ATOM") and l[17:20].strip() in "ACGU":
            atoms = out.setdefault(int(l[22:26]), (l[17:20].strip(), {}))[1]
            atoms[l[12:16].strip()] = [float(l[k:k + 8]) for k in (30, 38, 46)]
    return out


def write_without(drop):
    """The complex without the RNA atoms for which ``drop(number, atom)`` is true."""
    lines = [l for l in COMPLEX.read_text().splitlines()
             if not (l.startswith("ATOM") and l[17:20].strip() in "ACGU"
                     and drop(int(l[22:26]), l[12:16].strip()))]
    Path("a.pdb").write_text("\n".join(lines) + "\n")
    return "a.pdb"


def test_beads_of_a_structure_file(in_tmp):
    model = topo.models.buildProteinRNAModel(str(COMPLEX), rna_model="calvados2",
                                             check_forces=False)
    residues = rna_atoms()
    assert model.rna.sequence == "".join(base for base, _ in residues.values())
    expected = []
    for base, atoms in residues.values():
        expected += [atoms.get("P", atoms["O5'"]), atoms["N9" if base in "AG" else "N1"]]
    x = coordinates(model)
    assert np.allclose(10 * x[model.rna_start:], expected, atol=1e-4)
    # The file sets the coordinates only: same energies as protein and sequence given apart.
    protein = write_without(lambda number, atom: True)
    apart = topo.models.buildProteinRNAModel(protein, model.rna.sequence, seed=1,
                                             rna_model="calvados2", check_forces=False)
    a, b = (evaluate(m.system, x, m.forceGroups)[0] for m in (model, apart))
    assert a == pytest.approx(b, rel=1e-9, abs=1e-9)


def test_missing_atoms_of_a_structure_file(in_tmp):
    residues = rna_atoms()
    first, inner = list(residues)[0], list(residues)[3]
    x = rna.calvados2_rna.read_structure(
        write_without(lambda number, atom: number == first and atom in ("P", "OP1", "OP2")))[1]
    assert np.allclose(10 * x[0], residues[first][1]["O5'"], atol=1e-4)
    name = "N9" if residues[inner][0] in "AG" else "N1"
    for gone in (name, "P"):
        with pytest.raises(ValueError, match=f"lacks {gone}|broken between"):
            rna.calvados2_rna.read_structure(
                write_without(lambda number, atom: number == inner and atom == gone))


@pytest.mark.parametrize("idr", ["bt", "hps_urry"])
def test_other_idr_models_are_refused(idr, in_tmp):
    Path("domain.yaml").write_text("n_residues: 106\nintra_domains:\n  A: {residues: [21-106], "
                                   f"nscale: 2.5}}\ndisordered:\n  residues: [1-20]\n  model: {idr}\n")
    with pytest.raises(ValueError, match=f"model: {idr} (needs|has no)"):
        topo.models.buildProteinRNAModel(str(PDB), "GACU", rna_model="calvados2",
                                         domain_def="domain.yaml", check_forces=False)
