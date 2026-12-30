"""One Ashbaugh-Hatch force for every pair that is not a native contact, and the bead registry.

``data/unified_reference.npz`` holds energies and forces from commit 6173292, the last version
with a 12-10-6 nonbonded force for folded pairs and for the ribosome. ``make_reference.py`` wrote
it. Everything except the soft excluded volume must be the same.
"""
import csv
import itertools
from pathlib import Path

import numpy as np
import openmm as mm
import pytest
import yaml
from openmm import unit

import make_reference as systems
import topo
from topo.parameters.beads import (EPSILON_KJ, EPSILON_SOFT_KJ, KIND_TABLE, BeadRegistry, PairTable,
                                   make_registry)
from topo.utils.nonbonded import build_nonbonded_interaction

REFERENCE = Path(__file__).resolve().parent / "data" / "unified_reference.npz"
AH, NATIVE = "Ashbaugh-Hatch Energy", "Native Contact Energy"
OLD_GO = "Custom Non-Bonded Energy"
OLD_AH = ("IDR Non-Bonded Energy", "IDR and RNA Non-Bonded Energy", "RNA Non-Bonded Energy",
          "RNA Excluded Volume Energy")
CASES = dict(systems.cases())
KT = 8.314462618e-3 * 298.15


@pytest.fixture(scope="module")
def reference():
    with np.load(REFERENCE) as data:
        return {k: data[k] for k in data.files}


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """Each system is built once."""
    made = {}

    def get(name):
        if name not in made:
            with pytest.MonkeyPatch.context() as patch:
                patch.chdir(tmp_path_factory.mktemp(name))
                result = CASES[name]()
            made[name] = result[0] if isinstance(result, tuple) else result
        return made[name]
    return get


def switch(r):
    t = np.clip((r - 1.8) / 0.2, 0, 1)
    return 1 - 10 * t**3 + 15 * t**4 - 6 * t**5


def go(x, eps):
    return eps * (13 * x**12 - 18 * x**10 + 4 * x**6)


def ah(x, eps, lam):
    lj = x**12 - 2 * x**6
    return eps * np.where(x > 1, lj + 1 - lam, lam * lj)


def soft_forces(x, i, j, slope):
    """Forces (n x 3) of the pairs i, j with dU/dr = ``slope(r)``."""
    d = x[i] - x[j]
    r = np.linalg.norm(d, axis=1)
    f = -(slope(r) / r)[:, None] * d
    out = np.zeros_like(x)
    np.add.at(out, i, f)
    np.add.at(out, j, -f)
    return out


def slope(u, r, h=1e-6):
    """dU/dr by a fourth-order difference."""
    return (8 * (u(r + h) - u(r - h)) - (u(r + 2 * h) - u(r - 2 * h))) / (12 * h)


def pairs_of(model):
    """(i, j, count): how often the Ashbaugh-Hatch force evaluates each pair i < j."""
    force = model.ah_force
    n = force.getNumParticles()
    count = np.zeros((n, n), dtype=int)
    groups = [force.getInteractionGroupParameters(k) for k in range(force.getNumInteractionGroups())]
    for a, b in groups or [(range(n), range(n))]:
        m = np.zeros((n, n), dtype=bool)
        m[np.ix_(sorted(a), sorted(b))] = True
        count += m | m.T
    for k in range(force.getNumExclusions()):
        i, j = force.getExclusionParticles(k)
        count[i, j] = count[j, i] = 0
    i, j = np.triu_indices(n, 1)
    return i, j, count[i, j]


def kinds_of(model):
    values = [model.ah_force.getParticleParameters(i) for i in range(model.ah_force.getNumParticles())]
    return (np.array([model.pair_table.types[int(c)][1] for c, _ in values]),
            np.array([r for _, r in values]))


# ------------------------------------------------------------ against the previous version
@pytest.mark.parametrize("k", range(3))
@pytest.mark.parametrize("case", CASES)
def test_only_the_soft_core_changed(built, reference, case, k):
    model = built(case)
    get = lambda what: {key.split("|")[3]: v for key, v in reference.items()
                        if key.startswith(f"{case}|{k}|{what}|")}
    old_e, old_f = get("E"), get("F")
    x, keep = reference[f"{case}|{k}|x"], reference[f"{case}|{k}|keep"]
    new = systems.evaluate(model, x)

    # Terms that did not change.
    same = [t for t in old_e if t in new and not t.startswith("other")]
    assert {"Harmonic Bond Energy", "Yukawa Energy"} <= set(same)
    for t in same:
        assert new[t][0] == pytest.approx(float(old_e[t]), rel=1e-9, abs=1e-8), t
        assert np.allclose(new[t][1][keep], old_f[t], rtol=0,
                           atol=1e-8 * max(1, np.abs(old_f[t]).max())), t

    # Short range: the old forces, with the soft 12-10-6 replaced by the soft Ashbaugh-Hatch.
    i, j, count = pairs_of(model)
    kinds, rmin_2 = kinds_of(model)
    i, j = i[count > 0], j[count > 0]
    soft = np.array([KIND_TABLE.get((a, b), (0,))[0] == EPSILON_SOFT_KJ
                     for a, b in zip(kinds[i], kinds[j])], dtype=bool)
    i, j = i[soft], j[soft]
    r = np.linalg.norm(x[i] - x[j], axis=1)
    near = r < 2
    i, j, r = i[near], j[near], r[near]
    R = rmin_2[i] + rmin_2[j]
    old_u = lambda r: go(R / r, 0.000132 * 4.184) * switch(r)
    new_u = lambda r: ah(R / r, EPSILON_SOFT_KJ, 0) * switch(r)
    u_old, u_new = old_u(r), new_u(r)
    ribosome = (kinds[i] == "ribosome") | (kinds[j] == "ribosome")

    old_ah = sum(float(old_e[t]) for t in OLD_AH if t in old_e)
    got_ah, native = new[AH][0], new.get(NATIVE, (0.0,))[0]
    assert got_ah == pytest.approx(old_ah + u_new.sum(), rel=1e-7, abs=1e-6)
    assert native == pytest.approx(float(old_e.get(OLD_GO, 0)) - u_old[~ribosome].sum(),
                                   rel=1e-7, abs=1e-6)
    if case.startswith("ribosome"):
        first = min((t for t in old_e if t.startswith("other")), key=lambda t: int(t.split()[1]))
        assert float(old_e[first]) == pytest.approx(u_old[ribosome].sum(), rel=1e-7)

    # The same for the forces of all short-range terms together.
    terms = [t for t in (OLD_GO,) + OLD_AH if t in old_f]
    if case.startswith("ribosome"):
        terms.append(first)
    before = sum(old_f[t] for t in terms)
    change = soft_forces(x, i, j, lambda r: slope(new_u, r) - slope(old_u, r))[keep]
    after = new[AH][1][keep] + (new[NATIVE][1][keep] if NATIVE in new else 0)
    assert np.allclose(after, before + change, rtol=0, atol=1e-6 * max(1, np.abs(after).max()))


@pytest.mark.parametrize("case", CASES)
def test_every_pair_is_evaluated_once(built, case):
    model = built(case)
    i, j, count = pairs_of(model)
    system = model.system
    mobile = np.array([system.getParticleMass(p)._value > 0 for p in range(system.getNumParticles())])
    excluded = {tuple(sorted(model.ah_force.getExclusionParticles(k)))
                for k in range(model.ah_force.getNumExclusions())}
    skipped = np.array([p in excluded for p in zip(i.tolist(), j.tolist())])
    assert np.all(count[~skipped & (mobile[i] | mobile[j])] == 1)
    assert np.all(count[~mobile[i] & ~mobile[j]] == 0)
    # Every excluded pair is bonded, or has its native term.
    natives = [tuple(p) for p in model.native_contacts]
    assert len(set(natives)) == len(natives)
    if not case.startswith("ribosome_loop"):
        assert excluded == set(natives) | set(model._bonded_exclusions())
    assert not set(natives) & set(model._bonded_exclusions())


def test_soft_core_has_the_size_of_the_old_one():
    x = np.linspace(1.2, 3, 400001)
    for u in (0.1, 1, 10):
        old = 1 / x[np.argmin(abs(go(x, 0.000132 * 4.184) - u * KT))]
        new = 1 / x[np.argmin(abs(ah(x, EPSILON_SOFT_KJ, 0) - u * KT))]
        assert new == pytest.approx(old, rel=0.03)


def test_native_structure_has_no_strain(built):
    model = built("1ake")
    x = np.array([list(p) for p in model.positions.value_in_unit(unit.nanometer)])
    assert 0 <= systems.evaluate(model, x)[AH][0] < 1               # kJ/mol, all pairs together


def test_native_salt_bridge_keeps_its_charge(built):
    model = built("1ake")
    q = model.particles_charge
    charged = [p for p in model.native_contacts if q[p[0]] * q[p[1]]]
    force = model.native_yukawa_force
    assert charged and force.getNumBonds() == len(charged)
    assert force.getForceGroup() == model.yukawaForce.getForceGroup()


def test_contact_scaled_to_zero_keeps_its_excluded_volume(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    text = (systems.AKE / "domain.yaml").read_text().replace("A-B: 1.8611", "A-B: 0.0")
    Path("domain.yaml").write_text(text)
    model = topo.models.buildCoarseGrainModel(str(systems.AKE / "1AKE_A.pdb"),
                                              domain_def="domain.yaml", check_forces=False)
    _, eps = build_nonbonded_interaction(str(systems.AKE / "1AKE_A.pdb"), "domain.yaml")
    zero = [p for p in zip(*np.nonzero(np.triu(eps == 0, 3)))]
    assert zero
    i, j, count = pairs_of(model)
    evaluated = {p for p, c in zip(zip(i.tolist(), j.tolist()), count) if c == 1}
    assert {(int(a), int(b)) for a, b in zero} <= evaluated


def test_periodic_images_and_copies(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    model = topo.models.buildCoarseGrainModel(str(systems.P0), box_dimension=20.0, check_forces=False)
    x = np.array([list(p) for p in model.positions.value_in_unit(unit.nanometer)])
    y = x.copy()
    y[::2] += 20.0                                                   # half the beads one box away
    a, b = systems.evaluate(model, x), systems.evaluate(model, y)
    for t in (NATIVE, AH, "Yukawa Energy"):
        assert b[t][0] == pytest.approx(a[t][0], rel=1e-9, abs=1e-9)
    full, _, positions = topo.make_noninteracting_copies(
        model.system, model.topology, model.positions, n_copies=3, shift=0.0 * unit.nanometer)
    context = mm.Context(full, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    context.setPositions(positions)
    for name, force in model.forceGroups.items():
        e = context.getState(getEnergy=True, groups={force.getForceGroup()}).getPotentialEnergy()._value
        if name in a and name != "Harmonic Bond Energy":
            assert e == pytest.approx(3 * a[name][0], rel=1e-9, abs=1e-9), name


def test_two_chains_with_contacts(built):
    """Contacts between chains are found and use the nearest image. OpenMM counts the two chains
    as one molecule, because native contacts are bonds; the docs say what that does to the .dcd."""
    model = built("two_chains")
    chain = np.array([a.residue.chain.index for a in model.atoms])
    assert set(chain) == {0, 1}
    between = [(i, j) for i, j in model.native_contacts if chain[i] != chain[j]]
    assert len(between) > 50
    bonds = {tuple(sorted((a.index, b.index))) for a, b in model.topology.bonds()}
    assert not any(chain[i] != chain[j] for i, j in bonds)
    x = np.array([list(p) for p in model.positions.value_in_unit(unit.nanometer)])
    y = x + 12.0 * chain[:, None]
    a, b = systems.evaluate(model, x), systems.evaluate(model, y)
    for t in a:
        assert b[t][0] == pytest.approx(a[t][0], rel=1e-9, abs=1e-8), t
    context = mm.Context(model.system, mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName("Reference"))
    assert len(context.getMolecules()) == 1


# --------------------------------------------------------------------------- the pair table
def test_kinds_decide():
    lambdas = {("ALA", "LEU"): 0.7, ("LEU", "ALA"): 0.7}
    table = PairTable(BeadRegistry(), lambdas)
    code = {k: (table.code("ALA", k), table.code("LEU", k)) for k in ("folded", "idr", "ribosome")}

    def pair(a, b):
        return table.pair(code[a][0], code[b][1])[:3]
    assert pair("idr", "idr") == pair("idr", "folded") == (EPSILON_KJ, 0.7, None)
    assert pair("folded", "folded") == (EPSILON_SOFT_KJ, 0.0, None)
    assert pair("ribosome", "idr") == pair("folded", "ribosome") == (EPSILON_SOFT_KJ, 0.0, None)


def test_rna_and_ribosome_phosphates_are_different_beads(built):
    from topo.core.rna import make_rna
    registry = make_registry(make_rna("tis", "GACU", 300.0, seed=1))
    assert registry.beads["P"].rmin_2 == 0.189 and registry.beads["RIBO_P"].rmin_2 == 0.644766
    table = PairTable(registry, {})
    epsilon, lam, rmin, _ = table.pair(table.code("P", "rna"), table.code("RIBO_P", "ribosome"))
    assert (epsilon, lam, rmin) == (EPSILON_SOFT_KJ, 0.0, None)
    a, b = table.code("A", "rna"), table.code("U", "rna")
    assert table.pair(a, b)[2] == 0.32 and table.pair(a, table.code("P", "rna"))[2] is None
    assert "tis" not in {b.source for b in BeadRegistry().beads.values()}
    ribosome = built("ribosome_folded")
    assert {n for n, k in ribosome.pair_table.types if k == "ribosome"} >= {"RIBO_P", "RIBO_R", "RIBO_BR"}


# ------------------------------------------------------------------------------ bead files
def write(path, **data):
    Path(path).write_text(yaml.safe_dump(data))
    return str(path)


X = {"mass": 95.0, "charge": -1.0, "Rmin_2": 0.35}


@pytest.mark.parametrize("data, message", [
    (dict(beads={"ALA": X}), "ALA is already defined in TOPO"),
    (dict(beads={"RIBO_P": X}), "RIBO_P is already defined"),
    (dict(beads={"X": {"mass": 95.0, "charge": 0.0}}), "bead X lacks Rmin_2"),
    (dict(beads={"X": dict(X, sigma=1)}), "unknown value.*sigma"),
    (dict(beads={"X": dict(X, kind="ion")}), "kind 'ion'"),
    (dict(beads={"X": dict(X, mass=0)}), "above zero"),
    (dict(beads={True: X}), "cannot be a bead name"),
    (dict(beads={"X": X}, pairs={"X-LYZ": {"lambda": 0.3}}), "unknown bead, LYZ"),
    (dict(beads={"X": X}, pairs={"X": {"lambda": 0.3}}), "two bead names"),
    (dict(beads={"X": X}, pairs={"X-LYS": {"R": 0.3}}), "unknown value.*R"),
    (dict(beads={"X": X}, pairs={"X-LYS": {"lambda": 0.3}, "LYS-X": {"lambda": 0.2}}), "given twice"),
    (dict(bead={"X": X}), "unknown section"),
    (dict(beads={"X": dict(X, Rmin_2=float("nan"))}), "Rmin_2 = nan, which is not a number"),
    (dict(beads={"X": dict(X, charge="minus")}), "charge = 'minus', which is not a number"),
    (dict(beads={"X": X}, pairs={"X-LYS": {"lambda": float("inf")}}), "lambda = inf, which is not"),
    (dict(beads={"X": X}, pairs={"X-LYS": {}}), "gives none of Rmin"),
])
def test_bad_bead_files(tmp_path, data, message):
    with pytest.raises(ValueError, match=message):
        make_registry(bead_files=write(tmp_path / "x.yaml", **data))


@pytest.mark.parametrize("text, key", [
    ("beads:\n  X: {mass: 95, charge: 0, Rmin_2: 0.3}\n  X: {mass: 95, charge: 0, Rmin_2: 0.4}\n", "X"),
    ("pairs:\n  ALA-LYS: {lambda: 0.1}\n  ALA-LYS: {lambda: 0.2}\n", "ALA-LYS"),
    ("pairs:\n  ALA-LYS: {lambda: 0.1, lambda: 0.2}\n", "lambda"),
    ("pairs:\n  ALA-LYS: {lambda: 0.1}\npairs:\n  ALA-ALA: {lambda: 0.1}\n", "pairs"),
])
def test_key_given_twice(tmp_path, text, key):
    (tmp_path / "x.yaml").write_text(text)
    with pytest.raises(ValueError, match=rf"x\.yaml: {key} is given twice"):
        make_registry(bead_files=tmp_path / "x.yaml")


def test_unusual_lambda_gives_a_warning(tmp_path):
    with pytest.warns(UserWarning, match="ALA-LYS has lambda = 30"):
        make_registry(bead_files=write(tmp_path / "x.yaml", pairs={"ALA-LYS": {"lambda": 30}}))


def test_mobile_ribosome_beads_are_reported(built):
    """The flexible L24 loop evaluates pairs of ribosome beads; a rigid ribosome does not."""
    both = lambda name: [r for r in built(name).pairTableRows()
                         if r["kind_1"] == r["kind_2"] == "ribosome"]
    assert both("ribosome_loop") and not both("ribosome_mixed")


def test_oversized_ribosome_kind_beads(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    files = write("big.yaml", beads={"BIG": dict(X, Rmin_2=1.2, kind="ribosome")})
    with pytest.raises(ValueError, match="BIG and BIG.*more than the cutoff"):
        topo.models.buildCoarseGrainModel(str(systems.P0), check_forces=False, bead_files=files,
                                          extra_beads=(["BIG", "BIG"], [[9, 9, 9], [20, 9, 9]]))


def test_two_files_cannot_define_the_same_bead(tmp_path):
    files = [write(tmp_path / f"{k}.yaml", beads={"X": X}) for k in "ab"]
    with pytest.raises(ValueError, match=r"b\.yaml: bead X is already defined in .*a\.yaml"):
        make_registry(bead_files=files)


def test_new_bead_meets_every_other_bead(tmp_path, monkeypatch):
    """A bead defined by a file only: excluded volume and charge with every bead, lambda and R
    where the file gives them."""
    monkeypatch.chdir(tmp_path)
    files = write("x.yaml", beads={"X": X}, pairs={"X-LYS": {"lambda": 0.5}, "X-X": {"Rmin": 0.6}})
    options = dict(domain_def=systems.domain_file("1-20", "bt"), check_forces=False)
    plain = topo.models.buildCoarseGrainModel(str(systems.P0), **options)
    x0 = np.array([list(p) for p in plain.positions.value_in_unit(unit.nanometer)])

    # The file alone changes nothing.
    loaded = topo.models.buildCoarseGrainModel(str(systems.P0), bead_files=files, **options)
    a, b = systems.evaluate(plain, x0), systems.evaluate(loaded, x0)
    assert {t: v[0] for t, v in a.items()} == {t: v[0] for t, v in b.items()}

    lys = next(i for i, atom in enumerate(plain.atoms) if atom.residue.name == "LYS")
    beads = np.array([x0[lys] + [0.3, 0.3, 0.3], x0[lys] + [0.3, 0.3, 0.9]])
    model = topo.models.buildCoarseGrainModel(str(systems.P0), bead_files=files,
                                              extra_beads=(["X", "X"], beads), **options)
    n = len(x0)
    assert model.n_atoms == n + 2 and model.system.getNumParticles() == n + 2
    x = np.vstack([x0, beads])
    new = systems.evaluate(model, x)
    e_ah = e_yukawa = 0.0
    for i, j in itertools.chain(((i, n + k) for i in range(n) for k in (0, 1)), [(n, n + 1)]):
        r = np.linalg.norm(x[i] - x[j])
        if r >= 2:
            continue
        both = i == n
        R = 0.6 if both else model.particle_rmin_2[i] + 0.35
        lam = 0.5 if not both and model.atoms[i].residue.name == "LYS" else 0.0
        e_ah += ah(R / r, EPSILON_KJ, lam) * switch(r)
        qq = model.particles_charge[i] * model.particles_charge[j]
        e_yukawa += 138.935458 / 78.5 * qq / r * np.exp(-r) * switch(r)
    assert abs(e_ah) > 1 and abs(e_yukawa) > 0.1
    assert new[AH][0] == pytest.approx(a[AH][0] + e_ah, rel=1e-9)
    assert new["Yukawa Energy"][0] == pytest.approx(a["Yukawa Energy"][0] + e_yukawa, rel=1e-9)

    model.dumpStructure("native.pdb", native=True)
    assert len(mm.app.PDBFile("native.pdb").getPositions()) == n
    model.dumpTopology("x.psf")
    model.dumpPairTable("pairs.csv")
    with open("pairs.csv") as handle:
        rows = {(r["bead_1"], r["kind_1"], r["bead_2"], r["kind_2"]): r for r in csv.DictReader(handle)}
    row = next(r for k, r in rows.items() if {k[0], k[2]} == {"X", "LYS"} and "folded" in k)
    assert float(row["lambda"]) == 0.5 and row["lambda_source"] == "x.yaml"
    assert row["epsilon_source"] == "default"
    row = next(r for k, r in rows.items() if {k[0], k[2]} == {"X", "ALA"} and "folded" in k)
    assert float(row["lambda"]) == 0 and row["lambda_source"] == "default"


def test_undefined_and_oversized_beads(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    build = lambda **kw: topo.models.buildCoarseGrainModel(str(systems.P0), check_forces=False, **kw)
    with pytest.raises(ValueError, match="X are not defined"):
        build(extra_beads=(["X"], [[9, 9, 9]]))
    files = write("big.yaml", beads={"BIG": dict(X, Rmin_2=1.5)})
    build(bead_files=files)                                          # defined, but not present
    with pytest.raises(ValueError, match="BIG.*more than the cutoff"):
        build(bead_files=files, extra_beads=(["BIG", "BIG"], [[9, 9, 9], [20, 9, 9]]))


def test_pair_entry_in_a_run(tmp_path, monkeypatch):
    """``bead_files`` in md.ini reaches the force, for the RNA beads of the chosen model."""
    monkeypatch.chdir(tmp_path)
    write("pairs.yaml", pairs={"P-LYS": {"lambda": 0.4}})
    Path("md.ini").write_text(f"pdb_file = {systems.P0}\nrna_sequence = GACU\nrna_seed = 1\n"
                              f"minimize = no\nbead_files = pairs.yaml\n")
    cfg = topo.read_simulation_config("md.ini", verbose=False)
    assert cfg.bead_files == ["pairs.yaml"]
    cfg.prepare_output_dir()
    topo.engine.build_system(cfg)
    with open("traj/traj_pairs.csv") as handle:
        row = next(r for r in csv.DictReader(handle) if {r["bead_1"], r["bead_2"]} == {"P", "LYS"})
    assert float(row["lambda"]) == 0.4 and float(row["epsilon_kj"]) == EPSILON_KJ


@pytest.mark.parametrize("folder, ini, module, reader", [
    ("B2_ribosome_synthesis/P0CX28", "csp_val.ini", "protocol", "read_csp_config"),
    ("B1_translation_cylinder", "cylinder.ini", "cylinder", "read_cylinder_config"),
])
def test_bead_files_in_a_synthesis(tmp_path, monkeypatch, folder, ini, module, reader):
    """``bead_files`` is read from the control file and reaches the model of each length."""
    import importlib
    import shutil
    from topo.csp.core import build_length_model, write_subset_structure
    shutil.copytree(systems.TUT / folder, tmp_path / "run")
    monkeypatch.chdir(tmp_path / "run")
    write("pairs.yaml", pairs={"LEU-LEU": {"epsilon_kj": 0.5, "lambda": 0.4}})
    text = Path(ini).read_text()
    for line in text.splitlines():                       # assets are named relative to the repo
        if "../../" in line and "=" in line and not line.lstrip().startswith("#"):
            key, value = (t.strip() for t in line.split("=", 1))
            text = text.replace(line, f"{key} = {(systems.TUT / folder / value).resolve()}")
    Path(ini).write_text(text.rstrip() + "\nbead_files = pairs.yaml\n")
    cfg = getattr(importlib.import_module(f"topo.csp.{module}"), reader)(ini, verbose=False)
    params = cfg if hasattr(cfg, "bead_files") else cfg.params
    assert params.bead_files == ["pairs.yaml"]
    R, eps, rmin_2 = build_nonbonded_interaction(str(systems.P0), None, return_rmin_2=True)
    write_subset_structure(str(systems.P0), 60, "sub.pdb")
    model = build_length_model("sub.pdb", np.ascontiguousarray(R[:60, :60]),
                               np.ascontiguousarray(eps[:60, :60]), nascent_rmin_2=rmin_2[:60],
                               bead_files=params.bead_files)
    row = next(r for r in model.pairTableRows() if r["bead_1"] == r["bead_2"] == "LEU")
    assert (row["epsilon_kj"], row["lambda"]) == (0.5, 0.4)


def test_removed_radius_option(tmp_path):
    from topo.csp.protocol import read_csp_config
    folder = systems.TUT / "B2_ribosome_synthesis/P0CX28"
    ini = tmp_path / "csp.ini"
    ini.write_text((folder / "csp_val.ini").read_text() + "nascent_ev_radii = per_aa\n")
    with pytest.raises(ValueError, match="nascent_ev_radii = per_aa is no longer supported"):
        read_csp_config(str(ini))
