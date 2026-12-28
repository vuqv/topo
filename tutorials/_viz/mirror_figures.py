#!/usr/bin/env python3
"""Figures of docs/usage/mirror_detection.rst.

    python mirror_figures.py --case CASE --out ../../docs/usage/img

CASE holds the example run: 11_P20081_clean.pdb, its _stride.dat and _ca.psf, the trajectory
copy_115.dcd, and mirror_auto_ss.csv, the output of ``python -m topo.analysis.mirror``.
"""
import argparse
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import MDAnalysis as mda
import numpy as np
import pandas as pd
import parmed

from style import GREY, render, superpose
from topo.analysis.mirror import mirror_rmsd, reflect_coords
from tutorial_figures import BLUE, GREEN, INK, ORANGE, flat, native_pairs, picture, ranges, secondary_structure

NAME = "11_P20081_clean"


def turn(angle):
    c, s = np.cos(angle), np.sin(angle)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]]).T


def two_copies(psf, path):
    """PSF of two chains, with the atom name CA that VMD needs to draw a tube.

    A third chain between them is never drawn. Without it, VMD joins the two by a tube.
    """
    chain = parmed.load_file(str(psf))
    for atom in chain.atoms:
        atom.name = "CA"
    (chain * 3).save(path)
    return path


def pair(a, b):
    """Coordinates for two_copies: the middle chain goes from the end of a to the start of b."""
    half = len(a) // 2
    return np.concatenate([a, np.repeat(a[-1:], half, 0), np.repeat(b[:1], len(a) - half, 0), b])


def main(case, out):
    pdb, psf = case / f"{NAME}.pdb", case / f"{NAME}_ca.psf"
    native, _ = native_pairs(pdb)
    native = (native - native.mean(0)) @ flat(native)
    mirror = reflect_coords(native, "x")
    n, every = len(native), np.arange(len(native))
    u = mda.Universe(str(psf), str(case / "copy_115.dcd"))
    d = pd.read_csv(case / "mirror_auto_ss.csv")
    assert len(d) == len(u.trajectory)
    frame = lambda k: np.array(u.trajectory[int(k)].positions, float)
    ss = secondary_structure(case / f"{NAME}_stride.dat")

    # --- movie: native and mirror fold on the two sides of a mirror
    best = int(d.RMSD_reflected.idxmin())
    fold = superpose(frame(best)[None], every, mirror)[0]
    print("movie frame", best, d.loc[best].to_dict(), "check", mirror_rmsd(frame(best), native))
    gap = np.array([1.12 * max(np.linalg.norm(native[:, [0, 2]], axis=1).max(), np.linalg.norm(fold[:, [0, 2]], axis=1).max()), 0, 0])
    angles = np.linspace(0, 2 * np.pi, 60, endpoint=False)
    x = np.array([pair(native @ turn(a) - gap, fold @ turn(-a) + gap) for a in angles])
    reps = [(f"index {a - 1 + k} to {min(b, n - 1) + k}", "Tube 0.9 20", color)
            for k in (0, 2 * n) for color, residues in ss.items() for a, b in ranges(residues)]
    height = 1.05 * abs(x[..., 1]).max()
    line = f"""mol new
graphics top color gray
graphics top material AOChalky
graphics top cylinder {{0 {-height:.1f} 0}} {{0 {height:.1f} 0}} radius 0.25 resolution 12"""
    with tempfile.TemporaryDirectory() as tmp:
        double = two_copies(psf, f"{tmp}/two.psf")
        low, high = x.min((0, 1)), x.max((0, 1))
        render(double, x, reps, out / "mirror.gif", gif=True, scenery=line, box=(low, high), size=(1200, 700), scale=1.35,
               width=600, delay=10, banner=[("native structure" + " " * 34 + "mirror fold", "#4A5560")] * len(x))

    # --- the worked example: the last frame on the native structure and on its reflection
    last = frame(len(d) - 1)
    print("last frame", mirror_rmsd(last, native), d.iloc[-1].to_dict())
    core = np.concatenate([v for k, v in ss.items() if k != GREY])
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), layout="constrained")
    for ax, target, title in zip(axes, (native, mirror), ("on the native structure", "on its reflection")):
        y = superpose(last[None], every, target)[0]
        rmsd = np.sqrt(((y - target) ** 2).sum(-1).mean())
        both = pair(target, y)
        c = core - 1
        print(title, "RMSD of helices and strands, same fit", np.sqrt(((y - target)[c] ** 2).sum(-1).mean()),
              "own fit", mirror_rmsd(last[c], native[c]))
        with tempfile.TemporaryDirectory() as tmp:
            double = two_copies(psf, f"{tmp}/two.psf")
            reps = []
            for k, color in ((0, BLUE), (2 * n, ORANGE)):
                reps.append((f"index {k} to {k + n - 1}", "Tube 0.3 12", color))
                reps += [(f"index {a - 1 + k} to {b - 1 + k}", "Tube 1.0 20", color) for a, b in ranges(core)]
            picture(ax, render(double, both[None], reps, None, size=(900, 900)), f"{title}: RMSD {rmsd:.1f} Å", 0.95)
    fig.legend(handles=[plt.Line2D([], [], lw=4, color=c, label=l) for c, l in ((BLUE, "native, or its reflection"), (ORANGE, "last frame of the run"))],
               loc="outside lower center", ncols=2)
    fig.savefig(out / "mirror.png"); plt.close(fig)

    # --- the three signals over the run
    mean = d[["Q", "K", "RMSD_ratio"]].rolling(101, center=True, min_periods=1).mean()
    fig, axes = plt.subplots(3, 1, figsize=(7.2, 4.4), sharex=True, layout="constrained")
    for ax, key, color, limit, sign, label in zip(axes, mean, (BLUE, GREEN, ORANGE), (0.5, 0.3, 0.9), (1, -1, -1),
                                                  ("Q", "K", "RMSD ratio")):
        top = 1.25 if key == "RMSD_ratio" else 1.0
        ax.axhspan(limit if sign > 0 else 0, top if sign > 0 else limit, color="#EDEFF1", lw=0)
        ax.axhline(limit, color=GREY, lw=1.1, ls="--")
        ax.plot(d.Frame, mean[key], color=color, lw=0.9)
        ax.set(ylabel=label, ylim=(0, top), xlim=(0, len(d)))
    for ax, text in zip(axes, ("folded: Q > 0.5", "inverted handedness: K < 0.3", "reflection fits better: ratio < 0.9")):
        ax.set_title(text)
    axes[-1].set_xlabel("Frame")
    fig.savefig(out / "mirror_timeseries.png"); plt.close(fig)
    tail = d.tail(133)
    print("mirror frames", d.is_mirror.mean(), "tail", tail[["Q", "K", "RMSD_ratio"]].mean().to_dict())


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--case", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    main(args.case.resolve(), args.out.resolve())
