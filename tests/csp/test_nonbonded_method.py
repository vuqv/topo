"""Interaction groups and the neighbour list give the same energies and forces with a ribosome."""
import functools
import sys
from pathlib import Path

import numpy as np
import openmm as mm
import pytest
from openmm import unit

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import make_reference as systems
from topo.core import models
from topo.csp import core, ribosome
from topo.csp.protocol import read_csp_config
from topo.csp.ribosome import LIST_MIN_MOBILE, load_ribosome, nonbonded_method


def with_rna():
    """A protein and an RNA in front of the tunnel exit."""
    model = models.buildProteinRNAModel(str(systems.P0), systems.SEQ, 300.0, seed=3, rna_model="tis",
                                        domain_def=systems.domain_file("1-20", "bt"),
                                        rna_distance=0.4, check_forces=False)
    x = np.array([list(p) for p in model.positions.value_in_unit(unit.nanometer)])
    ribo = load_ribosome(str(systems.RIBO))
    ribosome.append_ribosome(model, ribo)
    x += ribo.coords_nm.mean(0) - x.mean(0)
    # Out along the tunnel until the closest beads almost touch.
    while np.linalg.norm(x[:, None] - ribo.coords_nm[None], axis=2).min() < 0.6:
        x[:, 0] += 0.2
    return model, np.vstack([x, ribo.coords_nm])


CASES = {
    "folded": lambda: systems.nascent(systems.P0, None, 60),
    "mixed": lambda: systems.nascent(systems.P0, systems.domain_file("1-20", "bt"), 60),
    "disordered": lambda: systems.nascent(systems.P0, systems.domain_file("1-106", "bt"), 30),
    "rna": with_rna,
}


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    made = {}

    def get(case, method):
        if (case, method) not in made:
            with pytest.MonkeyPatch.context() as patch:
                patch.chdir(tmp_path_factory.mktemp(f"{case}_{method}"))
                patch.setattr(ribosome, "append_ribosome",
                              functools.partial(ribosome.append_ribosome, method=method))
                made[case, method] = CASES[case]()
        return made[case, method]
    return get


def evaluate(system, x, platform="Reference"):
    """Total energy, energy of each force group, and forces."""
    context = mm.Context(system, mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName(platform))
    context.setPositions(x)
    state = context.getState(getEnergy=True, getForces=True)
    groups = sorted({f.getForceGroup() for f in system.getForces()})
    energy = [context.getState(getEnergy=True, groups={g}).getPotentialEnergy()._value
              for g in groups]
    return state.getPotentialEnergy()._value, np.array(energy), state.getForces(asNumpy=True)._value


@pytest.mark.parametrize("spread", (0.0, 0.05))
@pytest.mark.parametrize("case", CASES)
def test_same_energies_and_forces(built, case, spread):
    (a, x), (b, _) = built(case, "groups"), built(case, "list")
    assert (a.nonbonded_method, b.nonbonded_method) == ("groups", "list")
    n = a.n_atoms
    y = x.copy()
    y[:n] += spread * np.random.default_rng(1).normal(size=(n, 3))
    e, by_group, f = evaluate(a.system, y)
    e2, by_group2, f2 = evaluate(b.system, y)
    tolerance = 1e-6 + 1e-11 * abs(e)
    assert e2 == pytest.approx(e, abs=tolerance)
    assert np.allclose(by_group2, by_group, rtol=1e-11, atol=1e-6)
    assert np.allclose(f2[:n], f[:n], rtol=1e-10, atol=1e-6)


def test_ribosome_touches_the_chain(built):
    """The comparison above means something only if ribosome pairs contribute."""
    for case in CASES:
        model, x = built(case, "groups")
        n = model.n_atoms
        d = np.linalg.norm(x[:n, None] - x[None, n:], axis=2)
        assert (d < 2.0).sum() > 100, case


def test_constant_is_openmm_energy(built):
    """E0 is what OpenMM gives for the Yukawa energy of the ribosome alone."""
    model, x = built("folded", "groups")
    ribo, n = load_ribosome(str(systems.RIBO)), model.n_atoms
    force = mm.CustomNonbondedForce(model.yukawaForce.getEnergyFunction())
    for i in range(model.yukawaForce.getNumGlobalParameters()):
        force.addGlobalParameter(model.yukawaForce.getGlobalParameterName(i),
                                 model.yukawaForce.getGlobalParameterDefaultValue(i))
    force.addPerParticleParameter("charge")
    system = mm.System()
    for q in ribo.charges:
        system.addParticle(1.0)
        force.addParticle([q])
    force.setNonbondedMethod(force.CutoffNonPeriodic)
    force.setCutoffDistance(model.yukawaForce.getCutoffDistance())
    force.setUseSwitchingFunction(True)
    force.setSwitchingDistance(model.yukawaForce.getSwitchingDistance())
    system.addForce(force)
    expected = evaluate(system, x[n:])[0]
    assert abs(expected) > 100
    assert ribosome.fixed_charge_energy(model.yukawaForce, ribo) == pytest.approx(expected, abs=1e-6)


def test_ribosome_is_one_molecule(built):
    """With the list, OpenMM must not reorder the ribosome beads; the bonds that prevent it do nothing."""
    model, x = built("folded", "list")
    n, m = model.n_atoms, len(x) - model.n_atoms
    bonds = [f for f in model.system.getForces() if f.getName() == "KeepRibosomeOrder"]
    assert len(bonds) == 1 and bonds[0].getNumBonds() == m - 1
    assert [bonds[0].getBondParameters(k)[:2] for k in (0, m - 2)] == [[n, n + 1], [n + m - 2, n + m - 1]]
    molecules = mm.Context(model.system, mm.VerletIntegrator(0.001),
                           mm.Platform.getPlatformByName("Reference")).getMolecules()
    assert sorted(len(k) for k in molecules)[-1] == m
    names = [f.getName() for f in built("folded", "groups")[0].system.getForces()]
    assert "KeepRibosomeOrder" not in names


def test_cpu_platform(built):
    (a, x), (b, _) = built("mixed", "groups"), built("mixed", "list")
    e, _, f = evaluate(a.system, x)
    e2, _, f2 = evaluate(b.system, x, "CPU")
    assert e2 == pytest.approx(e, abs=0.05)
    assert np.abs(f2[:a.n_atoms] - f[:a.n_atoms]).max() < 0.05 + 1e-4 * np.abs(f).max()


def test_pair_report_is_the_same(built):
    assert (built("mixed", "groups")[0].pairTableRows()
            == built("mixed", "list")[0].pairTableRows())


def test_choice():
    assert nonbonded_method("auto", LIST_MIN_MOBILE - 1) == "groups"
    assert nonbonded_method("auto", LIST_MIN_MOBILE) == "list"
    assert nonbonded_method("groups", 10 ** 5) == "groups"
    assert nonbonded_method("list", 1) == "list"
    assert nonbonded_method("auto", 10 ** 5, flexible_loop=True) == "groups"
    with pytest.raises(ValueError, match="auto, groups, list"):
        nonbonded_method("fast", 10)


def test_loop_needs_groups(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(ribosome, "append_ribosome",
                        functools.partial(ribosome.append_ribosome, method="list"))
    with pytest.raises(RuntimeError, match="method='groups'"):
        systems.nascent(systems.P0, None, 60, loop=True)


INI = ("[OPTIONS]\npdb_file = p.pdb\nribosome = r.pdb\ndomain_def = d.yaml\n"
       "codon_times = 0.005\n")


def write_ini(tmp_path, extra=""):
    path = tmp_path / "csp.ini"
    path.write_text(INI + extra)
    return str(path)


def test_control_file(tmp_path):
    read = lambda extra="": read_csp_config(write_ini(tmp_path, extra), verbose=False).params
    assert read().nonbonded_method == "auto"
    assert read("nonbonded_method = List\n").nonbonded_method == "list"
    with pytest.raises(ValueError, match="auto, groups, list"):
        read("nonbonded_method = fast\n")
    with pytest.raises(ValueError, match="nonbonded_method = list .* ribo_free_mask"):
        read("nonbonded_method = list\nribo_free_mask = L24 : 42 - 59\n")


def test_restart_uses_the_recorded_method(tmp_path):
    log = tmp_path / "traj_runinfo.log"
    assert core.recorded_nonbonded_method(log) == "groups"             # no file
    log.write_text("[run: ejection]\nrestart         : no\n")
    assert core.recorded_nonbonded_method(log) == "groups"             # an earlier version
    log.write_text("[run: ejection]\nnonbonded_method : groups\n\n[run: ejection]\n"
                   "nonbonded_method : list\n")
    assert core.recorded_nonbonded_method(log) == "list"
