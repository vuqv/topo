"""Cold-start templates: placement, provenance and the checks that refuse a bad seed."""
import numpy as np
import pytest

from topo.csp import coldstart as cs
from topo.csp.core import (CG_BOND_LENGTH_NM, COLD_START_ANGLE_DEG,
                           cold_start_positions)

HUMAN = ("assets/csp/prepare_ribosome/structures/human/"
         "8g61_60S_model_cg_trunc.pdb")


def ribosome(repo_root):
    """The shipped human 60S, as bead coordinates in nm."""
    return cs.read_beads(repo_root / HUMAN)


@pytest.fixture
def repo_root():
    from pathlib import Path
    return Path(__file__).resolve().parents[2]


@pytest.fixture
def template():
    """Ten residues on a line, 0.381 nm apart, in the real frame: N-terminus out at +x,
    C-terminus last and at the origin, where the PTC is."""
    return np.array([[CG_BOND_LENGTH_NM * (9 - i), 0.0, 0.0] for i in range(10)])


@pytest.fixture
def fake_ribosome(tmp_path):
    """A one-bead PDB, far from everything, standing in for a structure to checksum."""
    p = tmp_path / "fake_ribo.pdb"
    p.write_text("ATOM      1  P     U 2   1     999.000 999.000 999.000  1.00  0.00      28S  P\nEND\n")
    return p


# --------------------------------------------------------------------- placement
@pytest.mark.parametrize("L0", [1, 4, 10, 25, 60])
def test_seed_keeps_bond_lengths_and_lands_on_the_target(template, L0):
    target = np.array([0.2, 0.1, -0.05])
    x = cs.seed_positions(template, L0, target)
    assert x.shape == (L0, 3)
    np.testing.assert_allclose(x[-1], target, atol=1e-12)
    d = np.linalg.norm(np.diff(x, axis=0), axis=1)
    # Exact, not merely within tolerance: the zig-zag's advance and offset are the legs
    # of one bond, so a run with constrained bonds starts already satisfying them
    # (Quyen, 2026-12-29).
    np.testing.assert_allclose(d, CG_BOND_LENGTH_NM, atol=1e-9)


def test_the_extension_sits_in_the_extended_basin(template):
    """Every angle the extension creates is at theta_beta, not on the shoulder near 180."""
    x = cs.seed_positions(template, 200, np.array([0.2, 0.0, 0.0]))
    head = x[:len(x) - len(template) + 1]          # the extension, plus its junction bead
    a, b = head[:-2] - head[1:-1], head[2:] - head[1:-1]
    cos = np.einsum("ij,ij->i", a, b) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1))
    np.testing.assert_allclose(np.degrees(np.arccos(cos)), COLD_START_ANGLE_DEG, atol=1e-6)


def test_a_short_start_takes_the_c_terminal_end(template):
    """L0 below the template's length keeps the residues nearest the PTC, not the far ones."""
    x = cs.seed_positions(template, 3, template[-1])
    np.testing.assert_allclose(x, template[-3:], atol=1e-12)


def test_a_long_start_extends_away_from_the_tunnel(template):
    """The extra residues continue the template's own direction, outward."""
    x = cs.seed_positions(template, 14, template[-1])
    np.testing.assert_allclose(x[4:], template, atol=1e-12)
    assert x[0, 0] > x[4, 0] > x[-1, 0]      # still heading out along +x


def test_placement_translates_but_never_rotates(template):
    x = cs.seed_positions(template, len(template), np.array([1.0, 2.0, 3.0]))
    shift = x - template
    np.testing.assert_allclose(np.ptp(shift, axis=0), 0.0, atol=1e-12)


# --------------------------------------------------------------------- resolution
def test_template_sits_beside_its_ribosome():
    assert cs.template_path("/x/8g61_60S_model_cg_trunc.pdb").name == \
        "8g61_60S_model_cg_trunc_coldstart.pdb"


def test_an_explicit_path_wins():
    assert cs.template_path("/x/ribo.pdb", "/y/mine.pdb").name == "mine.pdb"


# --------------------------------------------------------------------- provenance
def test_a_template_records_the_structure_it_belongs_to(tmp_path, template, fake_ribosome):
    out = cs.write_template(tmp_path / "t.pdb", template, ["ALA"] * len(template),
                            ribosome_pdb=fake_ribosome, source_run="run", source_length=10,
                            protein="test", clearance_nm=0.5)
    xyz = cs.read_template(out, fake_ribosome, strict=True)
    np.testing.assert_allclose(xyz, template, atol=1e-3)   # PDB holds 3 decimals, in A


def test_a_template_from_another_structure_is_refused(tmp_path, template, fake_ribosome, capsys):
    """Fatal for the automatic pairing; a warning when the ini named the template itself."""
    out = cs.write_template(tmp_path / "t.pdb", template, ["ALA"] * len(template),
                            ribosome_pdb=fake_ribosome, source_run="run", source_length=10,
                            protein="test", clearance_nm=0.5)
    other = tmp_path / "other.pdb"
    other.write_text(fake_ribosome.read_text().replace("999.000 999.000", "998.000 999.000"))
    with pytest.raises(SystemExit, match="organism-specific"):
        cs.read_template(out, other, strict=True)
    capsys.readouterr()
    xyz = cs.read_template(out, other, strict=False)       # cold_start_pdb was given
    np.testing.assert_allclose(xyz, template, atol=1e-3)
    assert "Using it anyway" in capsys.readouterr().out


def test_a_template_without_a_checksum_is_refused(tmp_path, template, fake_ribosome):
    out = tmp_path / "bare.pdb"
    cs.write_template(out, template, ["ALA"] * len(template), ribosome_pdb=fake_ribosome,
                      source_run="run", source_length=10, protein="test", clearance_nm=0.5)
    out.write_text("\n".join(l for l in out.read_text().splitlines()
                             if "RIBOSOME-SHA256" not in l))
    with pytest.raises(SystemExit, match="records no RIBOSOME-SHA256"):
        cs.read_template(out, fake_ribosome, strict=True)
    cs.read_template(out, fake_ribosome, strict=False)     # named explicitly: a warning only


def test_a_missing_template_says_so(tmp_path):
    with pytest.raises(SystemExit, match="template not found"):
        cs.read_template(tmp_path / "nope.pdb")


# --------------------------------------------------------------------- validation
def test_a_stretched_bond_is_caught(repo_root):
    x = np.array([[0.0, 0, 0], [1.0, 0, 0]]) + 50.0
    with pytest.raises(SystemExit, match="CG bond"):
        cs.validate(x, ribosome(repo_root))


def test_the_straight_layout_is_caught(repo_root):
    """The reason this module exists: TOPO's own layout buries beads in the ribosome."""
    straight = cold_start_positions(60, np.array([0.21, 0.0, 0.0]))
    with pytest.raises(SystemExit, match="from the nearest"):
        cs.validate(straight, ribosome(repo_root))


def test_a_collinear_chain_is_caught(repo_root):
    """Exactly straight means a singular angle force, which OpenMM reports as NaN."""
    straight = np.array([[50.0 + CG_BOND_LENGTH_NM * i, 50.0, 50.0] for i in range(20)])
    with pytest.raises(SystemExit, match="collinear"):
        cs.validate(straight, ribosome(repo_root))


def test_an_extended_start_is_not_collinear(template, repo_root):
    """The residues placed past the exit zig-zag at the angle potential's extended basin."""
    x = cs.seed_positions(template, 200, np.array([0.2, 0.0, 0.0]))
    cs.validate(x[:150], ribosome(repo_root), what="extended part")   # no raise


def test_a_chain_outside_the_ribosome_passes(repo_root):
    far = np.array([[50.0 + CG_BOND_LENGTH_NM * i, 50.0 + 0.03 * (-1) ** i, 50.0]
                    for i in range(20)])
    assert cs.validate(far, ribosome(repo_root)) > 1.0
