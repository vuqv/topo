"""Equilibrium cold start: seed a synthesis that begins past the first residue.

A synthesis that starts at ``L0 = 1`` needs no help: the single residue sits at the P-site
and the tunnel fills by itself as the chain grows. A synthesis that *starts* at a longer
length has to be given a conformation for the residues that already exist, and the straight
line :func:`topo.csp.core.cold_start_positions` lays down does not fit inside a real exit
tunnel -- against the truncated human 60S it passes within 0.8 A of a ribosome bead, which
is far inside the excluded-volume wall and makes the first steps diverge.

This module seeds those residues from a **template** instead: coordinates cut from a run that
grew from ``L0 = 1`` with the same ribosome, so every bead in it was equilibrated against the
real wall. A template is therefore tied to one ribosome structure, which it records by
checksum -- tunnel geometry differs between organisms, and coordinates from one do not belong
in another.

Only the coordinates are used. Residue names and numbers in a template are provenance: the
run's own sequence sets every bead radius and contact, so one template per ribosome serves any
protein.
"""
from __future__ import annotations

import argparse
import hashlib
import sys
from datetime import date
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

from topo.csp.core import (CG_BOND_LENGTH_NM, COLD_START_ADVANCE_NM,
                           COLD_START_ANGLE_DEG, COLD_START_OFFSET_NM)

#: A template is looked for under this suffix beside its ribosome structure.
TEMPLATE_SUFFIX = "_coldstart.pdb"

#: Consecutive beads must sit within this fraction of the CG bond length.
BOND_TOLERANCE = 0.10

#: Three consecutive beads this straight make the angle force singular, which is a NaN on
#: the first minimization step. The zig-zag below keeps the extended part well clear of it.
STRAIGHTNESS_LIMIT = -0.999   # cos of the bond angle; -1 is exactly straight

#: No seeded bead may come closer than this to a ribosome bead (nm). The wall is stiff but
#: finite, so an equilibrated chain does touch it; this floor only catches a bead placed
#: *inside* the ribosome, which is what the straight layout did.
CLEARANCE_FLOOR_NM = 0.20

_THREE_TO_ONE = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
                 "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL"}


def sha256_file(path) -> str:
    """Return the SHA-256 of a file, as a hex string."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_ca(path) -> Tuple[np.ndarray, List[str]]:
    """Read the CA beads of a CG PDB: ``(N, 3)`` coordinates in **nm**, and residue names."""
    xyz, names = [], []
    for line in Path(path).read_text().splitlines():
        if line.startswith(("ATOM", "HETATM")) and line[12:16].strip() == "CA":
            xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            names.append(line[17:20].strip())
    if not xyz:
        raise ValueError(f"no CA beads in {path}")
    return np.asarray(xyz) * 0.1, names


def read_beads(path) -> np.ndarray:
    """Read every bead of a CG PDB as ``(N, 3)`` coordinates in **nm** (the ribosome)."""
    xyz = [[float(l[30:38]), float(l[38:46]), float(l[46:54])]
           for l in Path(path).read_text().splitlines() if l.startswith("ATOM")]
    if not xyz:
        raise ValueError(f"no beads in {path}")
    return np.asarray(xyz) * 0.1


def template_path(ribosome_pdb, explicit: Optional[str] = None) -> Path:
    """Where the template for this ribosome is: ``explicit`` if given, else beside it.

    The automatic name is the ribosome's own stem plus :data:`TEMPLATE_SUFFIX`, so the
    human 60S ``8g61_60S_model_cg_trunc.pdb`` pairs with
    ``8g61_60S_model_cg_trunc_coldstart.pdb`` in the same directory.
    """
    if explicit:
        return Path(explicit)
    p = Path(ribosome_pdb)
    return p.with_name(p.stem + TEMPLATE_SUFFIX)


def read_template(path, ribosome_pdb=None, strict: bool = True) -> np.ndarray:
    """Read a template and return its ``(N, 3)`` coordinates in nm, N-terminus first.

    Parameters
    ----------
    path : path-like
        The template PDB.
    ribosome_pdb : path-like, optional
        The structure the run uses. When given, the template's recorded checksum is compared
        against it.
    strict : bool
        What a failed comparison means. ``True`` for a template found automatically beside its
        ribosome, where a mismatch means the pair shipped together disagree: that is fatal.
        ``False`` for one named by ``cold_start_pdb``, where the user has deliberately asked
        for another template: the mismatch is reported and the run goes on. There is no ini
        key for this -- it follows from whether the path was given (Quyen, 2026-12-29).

    Raises
    ------
    SystemExit
        If the file is missing, or -- when ``strict`` -- it carries no checksum or was built
        against another structure.
    """
    path = Path(path)
    if not path.is_file():
        raise SystemExit(f"[cold start] template not found: {path}")
    recorded, name = None, None
    for line in path.read_text().splitlines():
        if line.startswith("REMARK") and "RIBOSOME-SHA256" in line:
            recorded = line.split()[-1]
        elif line.startswith("REMARK") and " RIBOSOME " in line:
            name = line.split()[-1]
    xyz, _ = read_ca(path)
    if ribosome_pdb is not None:
        if recorded is None:
            msg = (f"[cold start] {path} records no RIBOSOME-SHA256, so it cannot be matched "
                   f"to a structure. Rebuild it with topo.csp.coldstart.")
            if strict:
                raise SystemExit(msg)
            print(f"{msg} Using it anyway: you named it with cold_start_pdb.")
        else:
            actual = sha256_file(ribosome_pdb)
            if actual != recorded:
                msg = (f"[cold start] {path} was built against {name or 'another structure'} "
                       f"(sha256 {recorded[:12]}...), but this run uses "
                       f"{Path(ribosome_pdb).name} (sha256 {actual[:12]}...). Tunnel geometry "
                       f"is organism-specific, so the coordinates do not transfer.")
                if strict:
                    raise SystemExit(
                        f"{msg} Build a template for this structure, or point cold_start_pdb "
                        f"at one deliberately.")
                print(f"{msg} Using it anyway: you named it with cold_start_pdb. Check the "
                      f"closest-approach figure below before trusting the run.")
    return xyz


def seed_positions(template: np.ndarray, L0: int, p_target: np.ndarray) -> np.ndarray:
    """Place ``L0`` residues from a template, C-terminal residue on ``p_target``.

    The last row of the template is the residue at the PTC. For ``L0`` at most the template's
    length the last ``L0`` rows are used; for a longer start every row is used and the
    remaining N-terminal residues are extended out from its outermost two beads as a zig-zag
    at ``COLD_START_ANGLE_DEG`` with exact bonds -- past the exit there is nothing to collide
    with, so only the bonded terms need to start at a minimum. The result is translated
    rigidly, never rotated: template and run share the ribosome's frame.
    """
    n = len(template)
    if L0 < 1:
        raise ValueError(f"L0 must be at least 1, got {L0}")
    if L0 <= n:
        out = template[-L0:].copy()
    else:
        step = template[0] - template[1]
        norm = float(np.linalg.norm(step))
        if norm < 1e-9:
            raise SystemExit("[cold start] the template's two outermost beads coincide, so "
                             "there is no direction to extend along.")
        step = step / norm * COLD_START_ADVANCE_NM
        # A perfectly straight chain has every bond angle at 180 degrees, where the angle
        # force is singular. The extension is a planar zig-zag at COLD_START_ANGLE_DEG
        # about the template's own outward direction: advance and offset are the legs of
        # one bond, so each bond is exactly CG_BOND_LENGTH_NM (a bond constraint is already
        # satisfied) and each angle starts in the extended basin. The principal axis is
        # unchanged, so the extension still runs away from the ribosome and cannot clash.
        perp = np.cross(step, [0.0, 0.0, 1.0])
        if np.linalg.norm(perp) < 1e-9:
            perp = np.cross(step, [0.0, 1.0, 0.0])
        perp = perp / np.linalg.norm(perp) * COLD_START_OFFSET_NM
        extra = L0 - n
        k = np.arange(extra, 0, -1)          # outermost residue first: k = extra..1
        head = template[0] + step * k[:, None] + perp * (k % 2)[:, None]
        out = np.vstack([head, template])
    return out + (np.asarray(p_target, float) - out[-1])


def validate(positions: np.ndarray, ribosome: np.ndarray, *,
             floor_nm: float = CLEARANCE_FLOOR_NM, tol: float = BOND_TOLERANCE,
             what: str = "seeded structure") -> float:
    """Check bond lengths and clearance; return the smallest clearance found, in nm.

    Raises
    ------
    SystemExit
        Naming the first residue whose bond or clearance is wrong. Nothing is repaired.
    """
    d = np.linalg.norm(np.diff(positions, axis=0), axis=1)
    bad = np.flatnonzero(np.abs(d - CG_BOND_LENGTH_NM) > tol * CG_BOND_LENGTH_NM)
    if bad.size:
        i = int(bad[0])
        raise SystemExit(
            f"[cold start] {what}: residues {i + 1} and {i + 2} are {d[i]:.3f} nm apart, "
            f"more than {tol:.0%} from the {CG_BOND_LENGTH_NM} nm CG bond.")
    if len(positions) > 2:
        a, b = positions[:-2] - positions[1:-1], positions[2:] - positions[1:-1]
        cos = np.einsum("ij,ij->i", a, b) / (np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1))
        straight = np.flatnonzero(cos < STRAIGHTNESS_LIMIT)
        if straight.size:
            i = int(straight[0])
            raise SystemExit(
                f"[cold start] {what}: residues {i + 1} to {i + 3} are collinear to within "
                f"{np.degrees(np.arccos(max(cos[i], -1.0))):.2f} degrees. The angle force is "
                f"singular there and minimization returns NaN before the first step.")
    from scipy.spatial import cKDTree
    gap = cKDTree(ribosome).query(positions)[0]
    j = int(gap.argmin())
    if gap[j] < floor_nm:
        raise SystemExit(
            f"[cold start] {what}: residue {j + 1} is {gap[j]:.3f} nm from the nearest "
            f"ribosome bead, inside the {floor_nm} nm floor. A template built for another "
            f"structure, or a start longer than the template extended the wrong way.")
    return float(gap.min())


def write_template(out, coords: np.ndarray, names: List[str], *, ribosome_pdb,
                   source_run: str, source_length: int, protein: str,
                   clearance_nm: float) -> Path:
    """Write a template PDB with the provenance a run checks it against."""
    out = Path(out)
    head = [
        "REMARK   1 TOPO CSP COLD-START TEMPLATE",
        f"REMARK   2 RIBOSOME {Path(ribosome_pdb).name}",
        f"REMARK   3 RIBOSOME-SHA256 {sha256_file(ribosome_pdb)}",
        f"REMARK   4 SOURCE-RUN {source_run}",
        f"REMARK   5 SOURCE-LENGTH {source_length}",
        f"REMARK   6 RESIDUES {len(coords)}  ORDER N-TO-C  UNITS ANGSTROM",
        f"REMARK   7 SOURCE-PROTEIN {protein}",
        f"REMARK   8 MIN-CLEARANCE-NM {clearance_nm:.3f}",
        f"REMARK   9 BUILT {date.today().isoformat()} BY topo.csp.coldstart",
    ]
    body = [f"ATOM  {i + 1:>5d}  CA  {names[i]:>3s} A{i + 1:>4d}    "
            f"{x * 10:>8.3f}{y * 10:>8.3f}{z * 10:>8.3f}  1.00  0.00           C"
            for i, (x, y, z) in enumerate(coords)]
    out.write_text("\n".join(head + body + ["END", ""]))
    return out


def build(run_root, length: int, residues: int, ribosome_pdb, out=None,
          protein: str = "unknown") -> Path:
    """Cut a template from a finished synthesis: its last ``residues`` beads at ``length``.

    The source run must have grown from ``L0 = 1`` against this ribosome; the resulting
    conformation is what filled the tunnel by itself.
    """
    run_root = Path(run_root)
    final = run_root / f"L_{length:03d}" / "traj_final.pdb"
    if not final.is_file():
        raise SystemExit(f"[cold start] no final structure at {final}")
    xyz, names = read_ca(final)
    if len(xyz) != length:
        raise SystemExit(f"[cold start] {final} holds {len(xyz)} residues, not {length}")
    if residues > length:
        raise SystemExit(f"[cold start] asked for {residues} residues from a length of {length}")
    xyz, names = xyz[-residues:], names[-residues:]
    gap = validate(xyz, read_beads(ribosome_pdb), what=f"template from {final}")
    out = Path(out) if out else template_path(ribosome_pdb)
    write_template(out, xyz, names, ribosome_pdb=ribosome_pdb, source_run=str(run_root),
                   source_length=length, protein=protein, clearance_nm=gap)
    print(f"{out}: {residues} residues from L_{length:03d}, "
          f"closest approach to the ribosome {gap:.3f} nm")
    return out


def main(argv: Optional[List[str]] = None) -> None:
    """``python -m topo.csp.coldstart`` -- build a template from a finished synthesis."""
    ap = argparse.ArgumentParser(prog="python -m topo.csp.coldstart", description=build.__doc__)
    ap.add_argument("-o", "--out-root", required=True, help="the synthesis output root")
    ap.add_argument("-L", "--length", type=int, required=True, help="nascent length to cut from")
    ap.add_argument("-n", "--residues", type=int, default=60, help="residues to keep")
    ap.add_argument("--ribosome", required=True, help="the ribosome structure it belongs to")
    ap.add_argument("--out", default=None, help="output path (default: beside the ribosome)")
    ap.add_argument("--protein", default="unknown",
                    help="protein the source run synthesised, for the record")
    a = ap.parse_args(argv)
    build(a.out_root, a.length, a.residues, a.ribosome, a.out, a.protein)


if __name__ == "__main__":
    main()
