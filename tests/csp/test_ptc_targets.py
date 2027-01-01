"""The PTC targets: the same point whatever the distant beads, rounding or the subunits present."""
from pathlib import Path

import numpy as np
import pytest

from topo.csp import core
from topo.csp.ribosome import load_ribosome

STRUCTURES = Path(core.__file__).parents[2] / "assets/csp/prepare_ribosome/structures"
HUMAN = STRUCTURES / "human/8g61_60S_model_cg_trunc.pdb"
TOLERANCE = 1e-4                # nm


def targets(path, shift=0.0, **options):
    ribo = load_ribosome(str(path))
    ribo.coords_nm = ribo.coords_nm + shift * np.random.default_rng(1).normal(size=ribo.coords_nm.shape)
    return np.concatenate(core.optimal_ptc_targets(ribo, **options))


@pytest.fixture(scope="module")
def human():
    return targets(HUMAN)


def test_peptide_bond_and_exit_side(human):
    ribo = load_ribosome(str(HUMAN))
    a, p = human[:3], human[3:]
    assert np.linalg.norm(a - p) == pytest.approx(core._PTC_PEPTIDE_NM, abs=1e-9)
    for point, segid in ((a, "AtR"), (p, "PtR")):
        assert point[0] >= ribo.coords_nm[core._ptc_bead_index(ribo, segid, 76, "R")][0] - 1e-4


def test_rounding_does_not_matter(human):
    """The result of SLSQP alone moved by up to 1 A when the last digits changed."""
    assert np.abs(targets(HUMAN, shift=1e-9) - human).max() < TOLERANCE


def test_distant_beads_do_not_matter(human):
    assert np.abs(targets(HUMAN, bead_range_nm=5.0) - human).max() < TOLERANCE


def test_truncated_and_whole_subunit_agree(human):
    assert np.abs(targets(HUMAN.with_name("8g61_60S_model_cg.pdb")) - human).max() < TOLERANCE
