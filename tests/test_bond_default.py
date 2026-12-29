"""Bonds are flexible unless a run asks for rigid ones, in every runner."""
import openmm as mm
import pytest

import topo
from topo.csp.core import RunParams
from topo.csp.cylinder import CylinderParams
from topo.utils.config import read_simulation_config

from pathlib import Path

A4 = Path(__file__).resolve().parents[1] / "tutorials/A4_multicopy"


def model(**kwargs):
    return topo.models.buildCoarseGrainModel(
        str(A4 / "P0CX28_clean.pdb"), stride_output_file=str(A4 / "P0CX28_clean_stride.dat"),
        check_forces=False, **kwargs)


def test_builder_default_is_flexible():
    system = model().system
    bonds = [f for f in system.getForces() if isinstance(f, mm.HarmonicBondForce)]
    assert system.getNumConstraints() == 0
    assert len(bonds) == 1 and bonds[0].getNumBonds() == 105
    k = bonds[0].getBondParameters(0)[3]._value
    # 50 kcal/mol/A^2 in CHARMM's K(r-r0)^2 is 2 * 50 * 4.184 * 100 in OpenMM's 1/2 k (r-r0)^2
    assert k == pytest.approx(2 * 50 * 4.184 * 100)


def test_builder_rigid_on_request():
    system = model(constraints="AllBonds").system
    assert system.getNumConstraints() == 105
    assert not any(isinstance(f, mm.HarmonicBondForce) for f in system.getForces())


def test_runner_defaults():
    assert RunParams().constraints is None
    assert CylinderParams().constraints is None
    assert topo.SimulationConfig().constraints is None


@pytest.mark.parametrize("line, expected", [("", None), ("constraints = None", None),
                                            ("constraints = AllBonds", "AllBonds")])
def test_control_file(tmp_path, monkeypatch, line, expected):
    text = (A4 / "md.ini").read_text()
    assert "constraints" not in text
    (tmp_path / "md.ini").write_text(text.replace("dt = 0.015", "dt = 0.015\n" + line))
    monkeypatch.chdir(A4)
    assert read_simulation_config(str(tmp_path / "md.ini"), verbose=False).constraints == expected


def energy(system, x):
    context = mm.Context(system, mm.VerletIntegrator(0.001), mm.Platform.getPlatformByName("Reference"))
    context.setPositions(x)
    return context.getState(getEnergy=True).getPotentialEnergy()._value


def test_every_harmonic_term_is_half_k_x2():
    """The table "Harmonic terms: always 1/2 k x^2" in docs/usage/model_theory.rst."""
    import numpy as np
    from topo.csp import ribosome
    from topo.csp.core import RESTRAINT_K_KJ, add_cterm_restraint
    from topo.csp.cylinder import TUNNEL_CYL_K, add_tunnel_cylinder
    from topo.parameters.rna import tis

    per_nm2, per_rad2 = 418.4, 4.184           # kJ in 1 kcal/mol/A^2 and 1 kcal/mol/rad^2
    for k, published in (
            (tis.BOND_P_S[1], 23 * per_nm2), (tis.BOND_S_P[1], 64 * per_nm2),
            (tis.BOND_S_B["A"][1], 10 * per_nm2), (tis.ANGLE_P_S_P[1], 20 * per_rad2),
            (tis.ANGLE_P_S_B["A"][1], 5 * per_rad2), (RESTRAINT_K_KJ, 200 * per_nm2),
            (ribosome.TRNA_TETHER_BOND_K, 200 * per_nm2), (ribosome.TRNA_TETHER_ANGLE_K, 25 * per_rad2),
            (ribosome.TRNA_TETHER_IMPROPER_K, 25 * per_rad2), (ribosome.TUNNEL_WALL_K, 20 * per_nm2),
            (TUNNEL_CYL_K, 20 * per_nm2)):
        assert k == pytest.approx(2 * published)

    def bead(add):
        system = mm.System()
        system.addParticle(100.0)
        add(system)
        return system

    k = 1000.0                                 # 1/2 k x^2 at x = 0.1 nm is 5 kJ/mol
    restraint = bead(lambda s: add_cterm_restraint(s, 0, np.zeros(3), k))
    assert energy(restraint, [[0.1, 0, 0]]) == pytest.approx(5)
    wall = bead(lambda s: ribosome.add_tunnel_wall(s, [0], x0_nm=0.0, k=k))
    assert energy(wall, [[-0.1, 0, 0]]) == pytest.approx(5)
    assert energy(wall, [[0.1, 0, 0]]) == 0
    tube = bead(lambda s: add_tunnel_cylinder(s, [0], r_nm=0.9, x_lo_nm=0, x_exit_nm=10, k=k))
    assert energy(tube, [[5, 1.0, 0]]) == pytest.approx(5)          # in the wall
    assert energy(tube, [[-0.1, 0, 0]]) == pytest.approx(5)         # behind the closed end


def test_old_force_constant_warns(capsys):
    from topo.csp.core import warn_old_force_constant
    warn_old_force_constant("tunnel_k", 8368.0, 8368.0)
    assert "16736" in capsys.readouterr().out
    warn_old_force_constant("tunnel_k", 16736.0, 8368.0)
    assert not capsys.readouterr().out
