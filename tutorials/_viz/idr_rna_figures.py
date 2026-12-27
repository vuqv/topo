#!/usr/bin/env python3
"""Figures and movies of Tutorials A.7, A.8 and A.9.

    python idr_rna_figures.py --runs RUNS --out .. [--only a7 a8 a9]

RUNS holds one finished run folder per tutorial, named as in ``tutorials/``:

    A7_idr_mixed_protein/traj
    A8_rna_chain/traj, traj_calvados2, traj_hps_urry, traj_movie/rna
    A9_protein_rna/traj/{sequence,complex}[_calvados2|_hps_urry], traj_movie/{sequence,complex}

``traj_movie`` are the tutorial inputs with ``n_copies = 1`` and frequent output; they are used
for the movies only. Needs ``vmd`` and ``convert`` on PATH (as render_cg.py), MDAnalysis and
matplotlib. The bead diagram of A.8 needs no run.
"""
import argparse
import functools
import json
import os
import subprocess
import tempfile
import warnings
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import MDAnalysis as mda
import numpy as np
from MDAnalysis.analysis.align import rotation_matrix
from PIL import Image

warnings.filterwarnings("ignore")

GREY, TAIL, LOOP = "#8F969E", "#D55E00", "#0072B2"
POS, NEG, RNA = "#2F6DB5", "#C0392B", "#E08A1E"
PHOS, SUGAR, BASE = "#E08A1E", "#B8BDC4", "#1E8C86"
MODELS = {"tis": ("#222222", "o"), "calvados2": ("#009E73", "s"), "hps_urry": ("#AA4499", "^")}
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"], "font.size": 9,
    "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 8,
    "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
    "legend.frameon": False, "axes.titlelocation": "left", "savefig.dpi": 200, "savefig.bbox": "tight"})


# ------------------------------------------------------------------------------- rendering
def rgb(color):
    return " ".join(f"{c:.3f}" for c in matplotlib.colors.to_rgb(color))


def render(psf, frames, reps, out, *, rot=(0, 0, 0), scale=1.0, size=(900, 900), gif=False,
           width=520, delay=8, draw=None):
    """Ray-trace coordinates (frame, atom, xyz) with VMD, to a trimmed PNG or a GIF.

    reps: (VMD selection, VMD style, color) triples. draw: frames shown on top of each other.
    """
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        u = mda.Universe(str(psf))
        with mda.Writer(str(tmp / "x.dcd"), u.atoms.n_atoms) as w:
            u.load_new(np.asarray(frames, dtype=np.float32), order="fac")
            for _ in u.trajectory:
                w.write(u.atoms)
        tcl = [f"mol new {{{Path(psf).resolve()}}} type psf waitfor all",
               f"mol addfile {tmp}/x.dcd type dcd waitfor all", "mol delrep 0 top",
               "display projection Orthographic", "color Display Background white",
               "axes location off", "display depthcue off", "display shadows on",
               "display ambientocclusion on", "display aoambient 0.85", "display aodirect 0.55",
               f"display resize {size[0]} {size[1]}"]
        for k, (selection, style, color) in enumerate(reps):
            tcl += [f"color change rgb {k + 1} {rgb(color)}", f"mol representation {style}",
                    f"mol color ColorID {k + 1}", f"mol selection {{{selection}}}",
                    "mol material AOChalky", "mol addrep top"]
            if draw:
                tcl.append(f"mol drawframes top {k} {{{draw}}}")
        tcl += ["animate goto 0", "display resetview"]
        tcl += [f"rotate {axis} by {angle}" for axis, angle in zip("xyz", rot)]
        tcl.append(f"scale by {scale}")
        for f in range(len(frames) if gif else 1):
            tcl += [f"animate goto {f}", f"render TachyonInternal {tmp}/f{f:04d}.tga"]
        # through stdin: with -e, VMD 2.0 stops early when stdin is closed
        subprocess.run(["vmd", "-dispdev", "text"], input="\n".join(tcl + ["quit\n"]), text=True,
                       check=True, capture_output=True)
        images = [np.asarray(Image.open(p).convert("RGB")) for p in sorted(tmp.glob("f*.tga"))]
        darkest = np.min([im.min(-1) for im in images], axis=0)        # union of all frames
        y, x = np.where(darkest < 250)
        box = slice(max(y.min() - 18, 0), y.max() + 19), slice(max(x.min() - 18, 0), x.max() + 19)
        images = [im[box] for im in images]
        if not gif:
            return images[0] if out is None else Image.fromarray(images[0]).save(out)
        for k, im in enumerate(images):
            Image.fromarray(im).save(tmp / f"g{k:04d}.png")
        subprocess.run(["convert", "-delay", str(delay), "-loop", "0", *sorted(map(str, tmp.glob("g*.png"))),
                        "-resize", f"{width}x", "-colors", "64", "-layers", "Optimize", str(out)], check=True)


def positions(run, multi=False):
    psf = run / ("traj_multi.psf" if multi else "traj.psf")
    u = mda.Universe(str(psf), str(run / "traj.dcd"))
    n = mda.Universe(str(run / "traj.psf")).atoms.n_atoms
    return np.array([f.positions.reshape(-1, n, 3) for f in u.trajectory], dtype=float)


def superpose(x, idx, reference):
    """Rotate and translate each frame of x so that atoms idx fit the reference."""
    center = reference[idx].mean(0)
    out = np.empty_like(x)
    for k, frame in enumerate(x):
        c = frame[idx].mean(0)
        R, _ = rotation_matrix(frame[idx] - c, reference[idx] - center)
        out[k] = (frame - c) @ R.T
    return out


# ------------------------------------------------------------------------------------- A.7
def a7(runs, out):
    run, img = runs / "A7_idr_mixed_protein/traj", out / "A7_idr_mixed_protein/img"
    img.mkdir(exist_ok=True)
    x = positions(run)[:, 0]
    resid = np.arange(1, x.shape[1] + 1)
    tail, loop = resid <= 18, (resid >= 218) & (resid <= 281)
    core = ~(tail | loop)
    x = superpose(x, core, x[0])
    mean = superpose(x, core, x.mean(0))
    rmsf = np.sqrt(((mean - mean.mean(0)) ** 2).sum(-1).mean(0))
    print("A.7 RMSF:", {n: round(rmsf[m].mean(), 2) for n, m in
                        (("core 19-164", (resid > 18) & (resid < 165)), ("tail", tail), ("loop", loop))})
    # neighbouring residues are shared, so that the tubes join
    reps = [("resid 19 to 218", "Tube 1.0 20", GREY), ("resid 281 to 365", "Tube 1.0 20", GREY),
            ("resid 1 to 19", "Tube 1.0 20", TAIL), ("resid 217 to 282", "Tube 1.0 20", LOOP)]
    view = dict(rot=(-90, 0, 0), size=(800, 900))
    render(run / "traj.psf", x[::2], reps, img / "process.gif", gif=True, width=460, scale=0.8, **view)
    pick = x[np.linspace(10, len(x) - 1, 15).astype(int)]
    thin = [(s, "Tube 0.5 12" if c != GREY else "Tube 0.7 12", c) for s, _, c in reps]
    overlay = render(run / "traj.psf", pick, thin, None, draw="0:14", scale=0.8, **view)

    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 3.3), width_ratios=(1, 1.7), layout="constrained")
    left.imshow(overlay); left.axis("off"); left.set_title("15 frames, aligned on the core")
    right.axvspan(1, 18, color=TAIL, alpha=0.13, lw=0); right.axvspan(218, 281, color=LOOP, alpha=0.13, lw=0)
    for m, c in ((core, GREY), (tail, TAIL), (loop, LOOP)):
        right.plot(resid, np.where(m, rmsf, np.nan), color=c, lw=1.8)
    top = rmsf.max() * 1.18
    right.text(22, rmsf[tail].max(), "N-terminal tail", color="#A84A00", va="top")
    right.text(249, top * 0.97, "intracellular loop", color=LOOP, ha="center", va="top")
    right.text(75, 2.0, "folded core", color="#5F666D", ha="center")
    right.set(xlabel="Residue", ylabel="RMSF (Å)", xlim=(-3, 369), ylim=(0, top),
              title="Mobility of each residue")
    fig.savefig(img / "ensemble_rmsf.png"); plt.close(fig)


# ------------------------------------------------------------------------------------- A.8
def bead_diagram(path):
    """Three nucleotides of each RNA model. A drawing, not to scale."""
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.1), layout="constrained")
    titles = ("tis: 3 beads", "calvados2: 2 beads", "hps_urry: 1 bead")
    ink = dict(ha="center", va="center", zorder=4)
    for ax, title in zip(axes, titles):
        ax.set(xlim=(-0.6, 6.9), ylim=(-1.35, 3.3), aspect="equal", title=title); ax.axis("off")
    def bead(ax, x, y, r, color, text):
        ax.add_patch(plt.Circle((x, y), r, fc=color, ec="#333333", lw=0.8, zorder=3))
        ax.text(x, y, text, color="black", **ink)
    def bond(ax, a, b, **kw):
        ax.plot(*zip(a, b), **{"color": "#333333", "lw": 2, "zorder": 1, **kw})
    dots = dict(ls=":", color=BASE, lw=2.2)
    ax = axes[0]
    for i in range(3):
        p, s, b = (2 * i, 0), (2 * i + 1, 0.55), (2 * i + 1, 2.0)
        bond(ax, p, s); bond(ax, s, b); bond(ax, s, (2 * i + 2, 0))
        if i < 2:
            bond(ax, b, (2 * i + 3, 2.0), **dots)
        bead(ax, *p, 0.42, PHOS, "P"); bead(ax, *s, 0.42, SUGAR, "S"); bead(ax, *b, 0.5, "#7CC4BF", "B")
    bead(ax, 6, 0, 0.42, PHOS, "P")
    ax.text(3, 2.85, "stacking", color="#136660", ha="center"); ax.text(3, -1.15, "one extra P at the 3′ end", ha="center")
    ax = axes[1]
    for i in range(3):
        p, b = (2 * i + 1, 0), (2 * i + 1, 1.8)
        bond(ax, p, b)
        if i < 2:
            bond(ax, p, (2 * i + 3, 0)); bond(ax, b, (2 * i + 3, 1.8), **dots)
        bead(ax, *p, 0.46, PHOS, "P"); bead(ax, *b, 0.5, "#7CC4BF", "B")
    ax.text(3, 2.65, "stacking", color="#136660", ha="center"); ax.text(3, -1.15, "all bases alike", ha="center")
    ax = axes[2]
    for i in range(3):
        if i < 2:
            bond(ax, (2 * i + 1, 0.6), (2 * i + 3, 0.6))
        bead(ax, 2 * i + 1, 0.6, 0.6, PHOS, "nt")
    ax.text(3, -1.15, "no stacking", ha="center")
    fig.savefig(path); plt.close(fig)


def rg_all(run):
    x = positions(run, multi=True)                                   # frame, copy, bead, xyz
    mass = mda.Universe(str(run / "traj.psf")).atoms.masses
    x -= np.average(x, axis=2, weights=mass)[:, :, None]
    return np.sqrt(np.average((x ** 2).sum(-1), axis=2, weights=mass))


def a8(runs, out):
    folder, img = runs / "A8_rna_chain", out / "A8_rna_chain/img"
    img.mkdir(exist_ok=True)
    bead_diagram(img / "bead_models.png")
    movie = folder / "traj_movie/rna"
    x = positions(movie)[:, 0]
    start = mda.Universe(str(movie / "traj_start.pdb")).atoms.positions.astype(float)
    x = np.concatenate([start[None], x])
    for k in range(len(x)):                                          # remove tumbling
        x[k] = superpose(x[k:k + 1], np.arange(x.shape[1]), x[k - 1] if k else x[0])[0]
    axes3 = np.linalg.svd(x[0] - x[0].mean(0), full_matrices=False)[2]
    axes3[2] *= np.sign(np.linalg.det(axes3))
    x = x @ axes3.T                                                  # start lies along the x axis
    reps = [("all", "Licorice 0.7 12", "#6B6B6B"), ("name P PT P3", "VDW 1.1 16", PHOS),
            ("name S", "VDW 1.1 16", SUGAR), ("name B", "VDW 1.25 16", BASE)]
    render(movie / "traj.psf", x, reps, img / "process.gif", gif=True, size=(1100, 700), scale=1.25)

    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 3.0), width_ratios=(1.5, 1), layout="constrained")
    rg = rg_all(folder / "traj")
    t = 0.075 * np.arange(1, len(rg) + 1)
    left.axvspan(0, t[int(0.2 * len(rg))], color="#EDEFF1", lw=0)
    left.text(t[int(0.2 * len(rg))] / 2, 44.5, "discarded", ha="center", va="top", color="#555555")
    left.plot(t, rg[:, :3], lw=0.7, alpha=0.65, color="#7CA6A3")
    left.plot(t, rg.mean(1), lw=2, color="#222222")
    left.plot([], [], lw=0.9, color="#7CA6A3", label="3 single copies"); left.plot([], [], lw=2, color="#222222", label="mean of 100 copies")
    left.legend(loc="upper right", ncols=2)
    left.set(xlabel="Time (ns)", ylabel="Rg (Å)", ylim=(14, 45.5), xlim=(0, 15.1), title="rU30 with tis")
    print("A.8 Rg first frame", rg[0].mean().round(2))
    right.axhspan(26.2, 27.4, color="#EDEFF1", lw=0); right.axhline(26.8, color="#8F969E", lw=1)
    right.text(2.45, 27.36, "measured, 26.8 ± 0.6", ha="right", va="top", color="#555555", fontsize=8)
    for k, (m, (color, marker)) in enumerate(MODELS.items()):
        r = rg_all(folder / ("traj" if m == "tis" else f"traj_{m}"))
        per = r[int(0.2 * len(r)):].mean(0)
        se = per.std(ddof=1) / len(per) ** 0.5
        print(f"A.8 {m}: {per.mean():.2f} +/- {se:.2f}")
        right.errorbar(k, per.mean(), se, fmt=marker, color=color, ms=7, capsize=3)
    right.set(xticks=range(3), xticklabels=MODELS, xlim=(-0.5, 2.5), ylim=(25.4, 27.6), yticks=(25.5, 26, 26.5, 27, 27.5), ylabel="Rg (Å)",
              title="The three models")
    fig.savefig(img / "rg.png"); plt.close(fig)


# ------------------------------------------------------------------------------------- A.9
@functools.cache
def contacts(folder, name):
    """hit[frame, copy, residue], with the contact definition of contacts.py; and the charges."""
    import topo
    ini = folder / f"md_{name}.ini"
    here = os.getcwd(); os.chdir(folder)
    cfg = topo.read_simulation_config(ini.name, verbose=False)
    record = json.loads((Path(cfg.output_dir) / "traj_rna.json").read_text())
    kwargs = dict(cfg.rna_kwargs(), seed=record["seed"], minimize=False, check_forces=False)
    m = topo.models.buildProteinRNAModel(cfg.pdb_file, **kwargs)
    os.chdir(here)
    first, box = record["first_bead"], 10 * cfg.box_dimension[0]
    limit = 1.2 * 10 * m.rmin_matrix[:first, first:]
    x = positions(folder / cfg.output_dir, multi=True)
    hit = np.empty(x.shape[:2] + (first,), bool)
    for f in range(len(x)):
        d = x[f][:, :first, None] - x[f][:, None, first:]
        d -= box * np.round(d / box)
        hit[f] = (np.linalg.norm(d, axis=-1) < limit).any(-1)
    charge = np.array(m.particles_charge[:first])
    return hit, charge


def a9(runs, out):
    folder, img = runs / "A9_protein_rna", out / "A9_protein_rna/img"
    img.mkdir(exist_ok=True)
    stills = {}
    for name, scale in (("sequence", 0.75), ("complex", 0.6)):
        run = folder / "traj_movie" / name
        first = json.loads((run / "traj_rna.json").read_text())["first_bead"]
        x = positions(run)[:, 0]
        start = mda.Universe(str(run / "traj_start.pdb")).atoms.positions.astype(float)
        assert len(start) == x.shape[1]
        x = np.concatenate([start[None], x])
        shift = x[:, first:].mean(1) - x[:, :first].mean(1)          # nearest image of the RNA
        x[:, first:] -= (200 * np.round(shift / 200))[:, None]
        x = superpose(x, np.arange(first), start)
        axes3 = np.linalg.svd(x[0] - x[0].mean(0), full_matrices=False)[2]
        axes3[2] *= np.sign(np.linalg.det(axes3)); x = x @ axes3.T
        beads = f"index >= {first}"
        reps = [(f"index < {first}", "Tube 0.9 20", GREY),
                (f"index < {first} and resname ARG LYS", "VDW 1.15 16", POS),
                (f"index < {first} and resname ASP GLU", "VDW 1.15 16", NEG),
                (beads, "Licorice 0.7 12", RNA), (beads, "VDW 0.8 16", RNA)]
        stills[name] = render(run / "traj.psf", x[:1], reps, None)
        render(run / "traj.psf", x, reps, img / f"process_{name}.gif", gif=True, scale=scale,
               size=(1000, 800), delay=10)

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), layout="constrained")
    for ax, name, title in zip(axes, stills, ("From a sequence: P0CX28 + rU30", "From a complex: PDB 5EN1")):
        im = stills[name]                                            # same frame for both
        h, w = im.shape[:2]
        H, W = max(h, int(0.75 * w)), max(w, int(h / 0.75))
        frame = np.full((H, W, 3), 255, np.uint8)
        frame[(H - h) // 2:(H - h) // 2 + h, (W - w) // 2:(W - w) // 2 + w] = im
        ax.imshow(frame); ax.axis("off"); ax.set_title(title)
    keys = [plt.Line2D([], [], marker="o", ls="", ms=7, color=c, label=l) for l, c in
            (("protein, neutral", GREY), ("positive residue", POS), ("negative residue", NEG), ("RNA", RNA))]
    fig.legend(handles=keys, loc="outside lower center", ncols=4)
    fig.savefig(img / "two_starts.png"); plt.close(fig)

    # --- results of the default model
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 3.0), width_ratios=(1, 1.7), layout="constrained")
    for name, label, color, y in (("sequence", "P0CX28 + rU30", "#222222", 92), ("complex", "5EN1 complex", "#7A5C00", 24)):
        hit, _ = contacts(folder, name)
        bound = 100 * hit.any(-1).mean(1)
        left.plot(0.075 * np.arange(1, len(bound) + 1), bound, color=color, lw=1.6, ls="-" if y > 50 else "--")
        left.text(7.4, y, label, color=color, ha="right", va="top")
    left.set(xlabel="Time (ns)", ylabel="Copies with contact (%)", ylim=(-3, 104), xlim=(0, 7.6), title="Contact over time")
    hit, charge = contacts(folder, "sequence")
    p = hit.mean((0, 1)); resid = np.arange(1, len(p) + 1)
    for m, c, l, h in ((charge > 0, POS, "positive", None), (charge == 0, "#C3C8CD", "neutral", None), (charge < 0, NEG, "negative", "////")):
        right.bar(resid[m], p[m], width=0.9, color=c, label=l, hatch=h, edgecolor="white" if h else c, lw=0)
    right.set(xlabel="Residue of P0CX28", ylabel="Contact probability", xlim=(0, len(p) + 1), ylim=(0, p.max() * 1.22),
              title="Where the RNA touches P0CX28")
    right.legend(ncols=3, loc="upper right")
    fig.savefig(img / "contacts.png"); plt.close(fig)

    # --- the three RNA models
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 3.0), layout="constrained")
    for k, (m, (color, marker)) in enumerate(MODELS.items()):
        suffix = "" if m == "tis" else f"_{m}"
        hit, charge = contacts(folder, "sequence" + suffix)
        for g, mask in enumerate((charge > 0, charge == 0, charge < 0)):
            per = hit[:, :, mask].mean((0, 2))
            left.errorbar(g + 0.16 * (k - 1), per.mean(), per.std(ddof=1) / len(per) ** 0.5, fmt=marker,
                          color=color, ms=6, capsize=3, label=m if g == 0 else None)
            print(f"A.9 sequence {m} group {g}: {per.mean():.3f}")
        hit, _ = contacts(folder, "complex" + suffix)
        quarter = np.array([q.mean(0) for q in np.array_split(hit.any(-1), 4)]) * 100     # quarter, copy
        right.errorbar(np.arange(4) + 0.08 * (k - 1), quarter.mean(1), quarter.std(1, ddof=1) / quarter.shape[1] ** 0.5,
                       color=color, marker=marker, ms=6, capsize=3, lw=1.4)
        print(f"A.9 complex {m}: {quarter.mean():.1f}", quarter.mean(1).round(0))
    left.set(xticks=range(3), xticklabels=("positive", "neutral", "negative"), xlim=(-0.5, 2.5), ylim=(0, 0.68),
             xlabel="Residue charge", ylabel="Contact probability", title="P0CX28 + rU30")
    left.legend(ncols=3, loc="upper right", columnspacing=1, handletextpad=0.2)
    right.set(xticks=range(4), xticklabels=("1st", "2nd", "3rd", "4th"), xlabel="Quarter of the run", ylim=(-3, 100),
              ylabel="Frames with contact (%)", title="5EN1 complex")
    fig.savefig(img / "models.png"); plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True, help="the tutorials/ folder")
    ap.add_argument("--only", nargs="+", default=["a7", "a8", "a9"], choices=["a7", "a8", "a9"])
    args = ap.parse_args()
    for name in args.only:
        globals()[name](args.runs.resolve(), args.out.resolve())
