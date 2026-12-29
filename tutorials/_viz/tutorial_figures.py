#!/usr/bin/env python3
"""Figures and movies of Tutorials A.1 to A.6, B.1, B.2 and C.1 (A.7 to A.9: idr_rna_figures.py).

    python tutorial_figures.py --runs RUNS --out .. [--only a1 a2 ...]

RUNS holds copies of the tutorial folders after the runs of each README, with these changes:

    A2_multidomain_domain_scaling   500 000 steps
    A3_restart_and_outputs          nstxout = nstlog = 100
    A4_multicopy                    nstxout = 100
    A6_anneal_quench                also traj_long (hold 40 000, production 400 000 steps, output
                                    every 2000) and traj_native (the same without anneal)
    C1                              the files of C1_temperature_remd/setup, run with topo-mdrun
                                    for 1 000 000 steps at 298 K and 400 K, in T298 and T400
"""
import argparse
import csv
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib.pyplot as plt
import MDAnalysis as mda
import numpy as np
import yaml

from style import GREY, positions, render, superpose

BLUE, ORANGE, GREEN, INK, RED = "#0072B2", "#D55E00", "#009E73", "#222222", "#B5382A"
DOMAIN = {"A": BLUE, "B": ORANGE, "C": GREEN}
DARK = {"A": "#005A8E", "B": "#A84A00", "C": "#00704F"}          # for text
TUBE = "Tube 0.9 20"


# --------------------------------------------------------------------------------- helpers
def ranges(numbers):
    """[1, 2, 3, 7] -> [(1, 3), (7, 7)]"""
    out = []
    for n in sorted(numbers):
        if out and n == out[-1][1] + 1:
            out[-1][1] = n
        else:
            out.append([n, n])
    return out


def colored(groups, n, style=TUBE):
    """Reps for {color: residue numbers}. Each piece borrows the next residue, so tubes join."""
    return [(f"resid {a} to {min(b + 1, n)}", style, color)
            for color, residues in groups.items() for a, b in ranges(residues)]


def secondary_structure(stride):
    code = [line.split()[5] for line in open(stride) if line.startswith("ASG")]
    number = np.arange(1, len(code) + 1)
    helix, strand = np.isin(code, list("HGI")), np.isin(code, list("EB"))
    return {GREY: number[~(helix | strand)], ORANGE: number[helix], BLUE: number[strand]}


def domains(path):
    d = yaml.safe_load(open(path))
    out = {}
    for name, block in d["intra_domains"].items():
        parts = [str(p).split("-") for p in block["residues"]]
        out[name] = [r for p in parts for r in range(int(p[0]), int(p[-1]) + 1)]
    return out, d


def by_domain(path):
    return {DOMAIN[k]: v for k, v in domains(path)[0].items()}


def q_table(folder, domain, pdb, psf, dcd):
    """{column: Q of each frame}, from topo.analysis.native_contacts."""
    with tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable, "-m", "topo.analysis.native_contacts", "-d", domain, "-r", pdb,
                        "-p", str(psf), "-f", str(dcd), "-o", f"{tmp}/q.csv"], cwd=folder, check=True,
                       capture_output=True)
        rows = list(csv.DictReader(open(f"{tmp}/q.csv")))
    return {k: np.array([float(r[k]) for r in rows]) for k in rows[0] if k.startswith("Q")}


def log(path):
    from topo.reporter.topo_reporter import readOpenMMReporterFile
    d = readOpenMMReporterFile(str(path))
    column = lambda word: np.array(next(d[k] for k in d.keys() if word in k), float)
    return {k: column(w) for k, w in (("step", "Step"), ("time", "Time (ps)"),
                                      ("energy", "Potential"), ("T", "Temperature"))}


def native_pairs(pdb):
    """0-based residue pairs in contact, with the definition of topo.analysis.native_contacts."""
    from topo.analysis import native_contacts as nc
    u = nc.load_universe(str(pdb))
    ca, index = nc.reference_residue_geometry(u)
    heavy = u.select_atoms("protein and not name H*")
    res = np.array([index[r] for r in heavy.resindices])
    pairs, _ = nc.build_native_contacts(None, None, heavy.positions, res, ca, 4.5, 3)
    return ca, np.asarray(pairs)


def flat(x):
    """Rotation that puts the widest side of a structure in the picture plane."""
    axes = np.linalg.svd(x - x.mean(0), full_matrices=False)[2]
    axes[2] *= np.sign(np.linalg.det(axes))
    return axes.T


def folder(out, name):
    img = out / name / "img"
    img.mkdir(exist_ok=True)
    return img


def picture(ax, image, title, shape=None):
    """Show an image; ``shape`` (height / width) pads it, so that panels line up."""
    if shape:
        h, w = image.shape[:2]
        H, W = max(h, int(shape * w)), max(w, int(h / shape))
        frame = np.full((H, W, 3), 255, np.uint8)
        frame[(H - h) // 2:(H - h) // 2 + h, (W - w) // 2:(W - w) // 2 + w] = image
        image = frame
    ax.imshow(image); ax.axis("off"); ax.set_title(title)


# ------------------------------------------------------------------------------------- A.1
def a1(runs, out):
    here = runs / "A1_single_domain_quickstart"
    img, run = folder(out, here.name), here / "traj"
    ss = secondary_structure(here / "P0CX28_clean_stride.dat")
    x = positions(run)[:, 0]
    n = x.shape[1]
    x = superpose(x, np.arange(n), x[0]); R = flat(x[0]); x = x @ R
    render(run / "traj.psf", x, colored(ss, n), img / "process.gif", gif=True, size=(900, 700), scale=0.95, width=460)

    pdb = here / "P0CX28_clean.pdb"
    atoms = mda.Universe(str(pdb)).atoms.positions.astype(float)
    ca, pairs = native_pairs(pdb)
    c = ca.mean(0)
    view = dict(size=(800, 700))
    full = render(pdb, ((atoms - c) @ R)[None], [("noh", "Licorice 0.25 12", "#A9AFB6"), ("name CA", "VDW 0.55 16", BLUE)], None, **view)
    y = (ca - c) @ R
    cg = [("all", "VDW 0.75 16", BLUE), ("all", "Licorice 0.35 12", GREY)]
    beads = render(run / "traj.psf", y[None], cg, None, **view)
    lines = "\n".join(["graphics top color 32", "color change rgb 32 0.93 0.62 0.30", "graphics top material AOChalky"] +
                      ["graphics top cylinder {%.2f %.2f %.2f} {%.2f %.2f %.2f} radius 0.18 resolution 8" % (*y[i], *y[j]) for i, j in pairs])
    contacts = render(run / "traj.psf", y[None], cg, None, extra=lines, **view)
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.5), layout="constrained")
    picture(axes[0], full, "1. All atoms in the PDB file")
    picture(axes[1], beads, f"2. One bead per residue ({n})")
    picture(axes[2], contacts, "3. Native contacts attract")
    fig.savefig(img / "coarse_graining.png"); plt.close(fig)

    d = log(run / "traj.log")
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 2.5), layout="constrained")
    left.plot(d["time"], d["energy"], color=BLUE, lw=1.6)
    left.set(xlabel="Time (ps)", ylabel="Energy (kJ/mol)", title="Potential energy")
    right.axhline(300, color=GREY, lw=1.2, ls="--"); right.plot(d["time"], d["T"], color=ORANGE, lw=1.6)
    right.text(d["time"][-1], 397, "dashed: ref_t = 300 K", ha="right", va="top", color="#555555")
    right.set(xlabel="Time (ps)", ylabel="Temperature (K)", title="Temperature", ylim=(200, 400))
    fig.savefig(img / "log.png"); plt.close(fig)
    print("A.1 mean T", d["T"].mean().round(1), "energy", d["energy"][[0, -1]], "contacts", len(pairs))


# ------------------------------------------------------------------------------------- A.2
def a2(runs, out):
    here = runs / "A2_multidomain_domain_scaling"
    img, run = folder(out, here.name), here / "traj"
    dom, d = domains(here / "domain.yaml")
    x = positions(run)[:, 0]
    n = x.shape[1]
    A = np.array(dom["A"]) - 1
    x = superpose(x, A, x[0]); x = (x - x[0].mean(0)) @ flat(x[0])
    reps = colored(by_domain(here / "domain.yaml"), n)
    render(run / "traj.psf", x[::2], reps, img / "process.gif", gif=True, size=(900, 800), scale=0.85, width=460)
    still = render(run / "traj.psf", x[:1], reps, None, size=(800, 800))

    _, pairs = native_pairs(here / "1AKE_A.pdb")
    where = np.array(["A" if r + 1 in set(dom["A"]) else "B" for r in range(n)])
    kind = np.array(["".join(sorted(where[i] + where[j])) for i, j in pairs])
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 3.5), width_ratios=(1, 1.15), layout="constrained")
    picture(left, still, "Two domains of 1AKE")
    scale = {"AA": d["intra_domains"]["A"]["nscale"], "BB": d["intra_domains"]["B"]["nscale"], "AB": d["inter_domains"]["A-B"]}
    for k, color, marker, label in (("AA", BLUE, "o", "within A"), ("BB", ORANGE, "s", "within B"), ("AB", INK, "^", "A–B interface")):
        i, j = pairs[kind == k].T + 1
        right.scatter(np.r_[i, j], np.r_[j, i], s=5, color=color, marker=marker, lw=0, label=f"{label}: nscale {scale[k]}")
    for name, residues in dom.items():
        for a, b in ranges(residues):
            right.plot([a, b], [-6, -6], color=DOMAIN[name], lw=5, solid_capstyle="butt", clip_on=False)
            right.plot([-6, -6], [a, b], color=DOMAIN[name], lw=5, solid_capstyle="butt", clip_on=False)
    right.set(xlim=(-9, n + 2), ylim=(-9, n + 2), aspect="equal", xlabel="Residue", ylabel="Residue", title="Native contacts and their scale")
    right.legend(loc="upper center", bbox_to_anchor=(0.45, -0.17), ncols=1, markerscale=2.2, handletextpad=0.2)
    fig.savefig(img / "contact_map.png"); plt.close(fig)
    q = q_table(here, "domain.yaml", "1AKE_A.pdb", run / "traj.psf", run / "traj.dcd")
    print("A.2 contacts", {k: int((kind == k).sum()) for k in scale}, "mean Q", {k: v.mean().round(2) for k, v in q.items()})


# ------------------------------------------------------------------------------------- A.3
def a3(runs, out):
    here = runs / "A3_restart_and_outputs"
    img, run = folder(out, here.name), here / "traj"
    d = log(run / "traj.log")
    x = positions(run)[:, 0]
    n = x.shape[1]
    x = superpose(x, np.arange(n), x[0]); x = x @ flat(x[0])
    first = d["step"] <= 5000
    assert len(first) == len(x)
    ss = secondary_structure(runs / "A1_single_domain_quickstart/P0CX28_clean_stride.dat")
    banner = [(f"{'stage 1' if s <= 5000 else 'stage 2, after restart'}   step {s:.0f}", "#4A5560" if s <= 5000 else "#00704F") for s in d["step"]]
    render(run / "traj.psf", x[::2], colored(ss, n), img / "process.gif", gif=True, size=(900, 800), scale=0.85, width=440, banner=banner[::2])
    fig, ax = plt.subplots(figsize=(7.2, 2.4), layout="constrained")
    ax.plot(d["step"][first], d["energy"][first], color="#4A5560", lw=1.6)
    k = first.sum() - 1
    ax.plot(d["step"][k:], d["energy"][k:], color=GREEN, lw=1.6, ls=(0, (4, 1)))
    low, high = d["energy"].min(), d["energy"].max(); top = high + 0.35 * (high - low)
    ax.axvline(5000, color=GREY, lw=1.2, ls=":")
    ax.text(2500, top, "stage 1: md.ini", ha="center", va="top", color="#4A5560")
    ax.text(7500, top, "stage 2: md_restart.ini", ha="center", va="top", color="#00704F")
    ax.text(5060, low, "restart from traj.chk", va="bottom", color="#555555")
    ax.set(xlabel="Step", ylabel="Potential energy (kJ/mol)", xlim=(0, 10050), ylim=(low - 15, top + 8), title="One log file after both stages")
    fig.savefig(img / "restart.png"); plt.close(fig)
    print("A.3 frames", len(x))


# ------------------------------------------------------------------------------------- A.4
def a4(runs, out):
    here = runs / "A4_multicopy"
    img, run = folder(out, here.name), here / "traj"
    x = positions(run, multi=True)
    frames, copies, n = x.shape[:3]
    native = mda.Universe(str(next(run.glob("*_CA.pdb")))).atoms.positions.astype(float)
    native -= native.mean(0); native = native @ flat(native)
    x = np.stack([superpose(x[:, k], np.arange(n), native) for k in range(copies)], 1)
    rmsd = np.sqrt(((x - native) ** 2).sum(-1).mean(-1))
    shown = np.concatenate([np.broadcast_to(native, (1, copies, n, 3)), x])
    for k in range(copies):                                          # a 5 x 2 grid, for display only
        shown[:, k] += [78 * (k % 5), -62 * (k // 5), 0]
    wheel = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#6A5ACD", "#8C6D31", "#5F666D", "#B5382A"]
    reps = [(f"index {k * n} to {(k + 1) * n - 1}", "Tube 0.9 14", wheel[k]) for k in range(copies)]
    render(run / "traj_multi.psf", shown.reshape(len(shown), -1, 3), reps, img / "process.gif", gif=True, size=(1300, 620), scale=1.75, width=680, delay=10)
    fig, ax = plt.subplots(figsize=(5.6, 2.6), layout="constrained")
    t = 0.015 * 100 * np.arange(1, frames + 1)
    for k in range(copies):
        ax.plot(np.r_[0, t], np.r_[0, rmsd[:, k]], color=wheel[k], lw=1.3)
    ax.set(xlabel="Time (ps)", ylabel="RMSD from the start (Å)", xlim=(0, t[-1]), ylim=(0, None), title="Ten copies, ten different trajectories")
    fig.savefig(img / "rmsd.png"); plt.close(fig)
    print("A.4 final RMSD", rmsd[-1].round(1))


# ------------------------------------------------------------------------------------- A.5
def a5(runs, out):
    here = runs / "A5_opt_nscal"
    img, opt = folder(out, here.name), here / "opt_out"
    rounds = sorted(opt.glob("round_*"), key=lambda p: int(p.name.split("_")[1]))
    units, scale, stable = ["A", "B", "A-B"], {}, {}
    for r, path in enumerate(rounds, 1):
        d = yaml.safe_load(open(path / "domain.yaml"))
        for u in units:
            scale[u, r] = d["inter_domains"][u] if "-" in u else d["intra_domains"][u]["nscale"]
        for k in range(10):
            rows = list(csv.DictReader(open(path / "traj" / f"Q_{k}.csv")))
            for u in units:
                q = np.array([float(row[f"Q_{u}"]) for row in rows])
                stable.setdefault((u, r), []).append(100 * (q > 0.6688).mean())
    print("A.5", {k: (v, min(stable[k])) for k, v in scale.items()})
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.8), sharey=True, layout="constrained")
    for ax, u, color, name in zip(axes, units, (BLUE, ORANGE, "#5F666D"), ("Domain A (β)", "Domain B (α)", "Interface A–B")):
        ax.axhspan(98, 103, color="#DDEFE6", lw=0)
        for r in range(1, len(rounds) + 1):
            v = np.array(stable[u, r])
            ax.scatter(r + np.linspace(-0.28, 0.28, 10), np.sort(v), s=13, color=color, lw=0, zorder=3)
            ax.text(r, 34, f"{scale[u, r]:.2f}", ha="center", va="center", fontsize=8, color="#444444")
        ax.set(xticks=range(1, len(rounds) + 1), xlim=(0.4, len(rounds) + 0.6), ylim=(30, 103), yticks=range(40, 101, 20), xlabel="Round", title=name)
    axes[0].set_ylabel("Folded frames per trajectory (%)")
    axes[0].text(0.55, 40, "nscale:", fontsize=8, color="#444444", va="center")
    fig.savefig(img / "rounds.png"); plt.close(fig)

    run = rounds[-1] / "traj"
    psf = run / "traj.psf"
    x = np.array([f.positions for f in mda.Universe(str(psf), str(run / "traj_0.dcd")).trajectory], float)
    n = x.shape[1]
    x = superpose(x, np.arange(n), x[0]); x = (x - x[0].mean(0)) @ flat(x[0])
    render(psf, x, colored(by_domain(here / "domain.yaml"), n), img / "process.gif", gif=True, size=(900, 700), scale=0.9, width=460, delay=10)


# ------------------------------------------------------------------------------------- A.6
def a6(runs, out):
    here = runs / "A6_anneal_quench"
    img, run = folder(out, here.name), here / "traj_long"
    q = lambda f: q_table(here, "domain.yaml", "P0CX28_clean.pdb", run / "traj.psf", f)["Q_protein"]
    hot, cold, native = q(run / "traj_quench.dcd"), q(run / "traj.dcd"), q(here / "traj_native/traj.dcd")
    print("A.6 long: end of hold", hot[-5:].mean().round(2), "end", cold[-50:].mean().round(2), "native", native[-100:].mean().round(2), native[-100:].std().round(2))
    u = lambda f: np.array([s.positions for s in mda.Universe(str(run / "traj.psf"), str(run / f)).trajectory], float)
    x = np.concatenate([u("traj_quench.dcd"), u("traj.dcd")[::4]])
    start = mda.Universe(str(next(run.glob("*_CA.pdb")))).atoms.positions.astype(float)
    R = flat(start); start = (start - start.mean(0)) @ R
    x = np.concatenate([np.repeat(start[None], 4, 0), superpose(x, np.arange(len(start)), start)])
    every = np.r_[hot, cold[::4]]
    banner = [("native structure", "#4A5560")] * 4 + [(f"{'600 K' if k < len(hot) else '300 K'}   Q = {v:.2f}", RED if k < len(hot) else BLUE) for k, v in enumerate(every)]
    ss = secondary_structure(here / "P0CX28_clean_stride.dat")
    render(run / "traj.psf", x, colored(ss, len(start)), img / "process.gif", gif=True, size=(900, 850), scale=0.75, width=440, banner=banner, delay=12)

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 4.4), sharex="col", height_ratios=(1, 1.15), layout="constrained")
    for name, title, ax in (("traj_jump", "md.ini and md_linear.ini", axes[:, 0]), ("traj_linear", None, axes[:, 0]), ("traj_long", "The same T-jump, longer phases", axes[:, 1])):
        color, ls = (GREEN, "--") if name == "traj_linear" else (INK, "-")
        a, b = log(here / name / "traj_quench.log"), log(here / name / "traj.log")
        ta, tb = a["step"] * 0.015, b["step"] * 0.015
        unit = 1000 if name == "traj_long" else 1
        kw = dict(color=color, ls=ls, lw=1.4)
        ax[0].plot(np.r_[ta - ta[-1], tb] / unit, np.r_[a["T"], b["T"]], label=name.split("_")[1], **kw)
        qa, qb = (q_table(here, "domain.yaml", "P0CX28_clean.pdb", here / name / "traj.psf", here / name / f)["Q_protein"] for f in ("traj_quench.dcd", "traj.dcd"))
        ax[1].plot(np.r_[-ta[-1], np.linspace(ta[0], ta[-1], len(qa)) - ta[-1], np.linspace(tb[0], tb[-1], len(qb))] / unit, np.r_[1, qa, qb], **kw)
        if title:
            ax[0].set_title(title)
        ax[0].set_ylim(200, 760); ax[1].set_ylim(0, 1.05)
        ax[1].set_xlabel(f"Time from the start of production ({'ns' if unit > 1 else 'ps'})")
    for ax in axes.flat:
        ax.axvspan(-100, 0, color="#F7E3DD", lw=0, zorder=0)
    axes[0, 0].set_xlim(-70, 45); axes[0, 1].set_xlim(-0.7, 6)
    axes[0, 0].legend(loc="upper right")
    axes[1, 1].axhline(native[-100:].mean(), color=GREY, lw=1.2, ls=":")
    axes[1, 1].text(6, native[-100:].mean() + 0.03, "300 K without the hold", ha="right", va="bottom", color="#555555")
    axes[0, 0].set_ylabel("Temperature (K)"); axes[1, 0].set_ylabel("Native contacts, Q")
    fig.savefig(img / "quench.png"); plt.close(fig)


# ------------------------------------------------------------------------------- B.1 and B.2
def synthesis(out_dir, last):
    """Last frame of every chain length, then the frames of the ejection."""
    grown = []
    for path in sorted(out_dir.glob("L_*")):
        if (path / last).stat().st_size:
            u = mda.Universe(str(path / "traj.psf"), str(path / last))
            u.trajectory[-1]
        else:                                                        # too few steps for a saved frame
            u = mda.Universe(str(path / "traj_final.pdb"))
        grown.append(u.atoms.positions.astype(float))
    u = mda.Universe(str(out_dir / "ejection/traj.psf"), str(out_dir / "ejection/traj.dcd"))
    return grown, np.array([f.positions for f in u.trajectory], float), u.trajectory.dt


def padded(frames, n):
    out = np.full((len(frames), n, 3), 9999.0)                       # hidden by "x < 9000"
    for k, x in enumerate(frames):
        out[k, :len(x)] = x
    return out


def formed(x, ca, pairs):
    """Which native pairs are formed (within 1.2 times the native distance)."""
    i, j = pairs[(pairs < len(x)).all(1)].T
    return np.linalg.norm(x[i] - x[j], axis=1) < 1.2 * np.linalg.norm(ca[i] - ca[j], axis=1)


def b1(runs, out):
    from topo.csp.cylinder import tunnel_tcl
    here = runs / "B1_translation_cylinder"
    img, exit_x = folder(out, here.name), 100.0
    grown, eject, dt = synthesis(here / "synth_out", "traj.dcd")
    n = len(grown[-1])
    ca, pairs = native_pairs(here / "P0CX28_clean.pdb")
    free = eject[np.r_[0:180:6, 200:len(eject):400]]
    x = padded(grown[::2] + list(free), n)
    banner = [(f"synthesis: {len(g)} of {n} residues", "#4A5560") for g in grown[::2]] + [("released", BLUE)] * len(free)
    reps = [("x < 9000", "Licorice 0.6 12", GREY), (f"x < {exit_x}", "VDW 1.3 16", ORANGE), (f"x >= {exit_x} and x < 9000", "VDW 1.3 16", BLUE)]
    cwd = os.getcwd(); os.chdir(here); scenery = tunnel_tcl("cylinder.ini"); os.chdir(cwd)
    render(here / "synth_out/ejection/traj.psf", x, reps, img / "process.gif", gif=True, update=True, scenery=scenery,
           box=((-5, -40, -40), (max(200, x[x < 9000].max()), 40, 40)), rot=(0, 20, 0), size=(1100, 700), scale=1.0, width=600, banner=banner, delay=10)

    L = np.arange(1, n + 1)
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.6), layout="constrained")
    axes[0].plot(L, [(g[:, 0] > exit_x).sum() for g in grown], color=BLUE, lw=1.6)
    axes[0].set(xlabel="Chain length", ylabel="Residues past the exit", title="Leaving the tunnel")
    axes[1].plot(L, [(pairs < k).all(1).sum() for k in L], color=GREY, lw=1.6, ls="--")
    axes[1].plot(L, [formed(g, ca, pairs).sum() for g in grown], color=BLUE, lw=1.6)
    axes[1].text(68, 95, "both residues\nmade", ha="right", color="#555555", va="center"); axes[1].text(104, 12, "formed", ha="right", color=DARK["A"])
    axes[1].set(xlabel="Chain length", ylabel="Native contacts", ylim=(0, len(pairs) * 1.05), title="During synthesis")
    t = 0.0015 * np.arange(1, len(eject) + 1)
    after = np.array([formed(e, ca, pairs).sum() for e in eject])
    axes[2].plot(t, np.convolve(np.pad(after, 12, "edge"), np.ones(25) / 25, "valid"), color=BLUE, lw=1.4)
    axes[2].axhline(len(pairs), color=GREY, lw=1.4, ls="--")
    axes[2].set(xlabel="Time after release (ns)", ylabel="Native contacts", ylim=(0, len(pairs) * 1.05), title="After release")
    fig.savefig(img / "folding.png"); plt.close(fig)
    print("B.1 contacts", len(pairs), "end of synthesis", formed(grown[-1], ca, pairs).sum(), "end", after[-300:].mean().round(1), "dcd dt", dt)


def b2(runs, out):
    here = runs / "B2_ribosome_synthesis/4c5c"
    img, exit_x = out / "B2_ribosome_synthesis/4c5c/img", 100.0
    grown, eject, _ = synthesis(here / "synth_out", "traj_s3.dcd")
    n = len(grown[-1])
    dom, _ = domains(here / "domain.yaml")
    ca, pairs = native_pairs(here / "4c5c_model_clean.pdb")
    x = padded(grown[4::5] + list(eject[::10]), n)
    banner = [(f"synthesis: {len(g)} of {n} residues", "#4A5560") for g in grown[4::5]] + [("released", BLUE)] * len(eject[::10])
    reps = [("x < 9000", "Licorice 0.7 12", GREY)] + [
        ("x < 9000 and (" + " or ".join(f"resid {a} to {b}" for a, b in ranges(v)) + ")", "VDW 1.5 16", DOMAIN[k]) for k, v in dom.items()]
    # the half of the ribosome in front of the chain is left out
    scenery = f"""mol new {{{here / "ribosome_trunc.pdb"}}} type pdb waitfor all
mol delrep 0 top
color change rgb 30 0.84 0.87 0.90
mol representation VDW 2.4 14
mol color ColorID 30
mol selection {{z < -4}}
mol material AOChalky
mol addrep top"""
    beads = mda.Universe(str(here / "ribosome_trunc.pdb")).atoms.positions
    seen = np.concatenate([beads, x[x[..., 0] < 9000]])
    view = dict(update=True, scenery=scenery, box=(seen.min(0), seen.max(0)), size=(1000, 1000), scale=0.85)
    psf = here / "synth_out/ejection/traj.psf"
    render(psf, x, reps, img / "process.gif", gif=True, width=420, banner=banner, delay=12, **view)
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.9), layout="constrained")
    for ax, k in zip(axes, (100, 200, n)):
        picture(ax, render(psf, padded([grown[k - 1]], n), reps, None, **view), f"{k} residues", 0.95)
    fig.legend(handles=[plt.Line2D([], [], marker="o", ls="", ms=7, color=DOMAIN[k], label=f"domain {k}") for k in dom],
               loc="outside lower center", ncols=3)
    fig.savefig(img / "stages.png"); plt.close(fig)

    print("B.2 residues not past the exit: at release", (grown[-1][:, 0] <= exit_x).sum(), "end", (eject[-1][:, 0] <= exit_x).sum(), "lowest x", eject[-1][:, 0].min())
    L = np.arange(1, n + 1)
    home = np.full(n, "-")
    for k, v in dom.items():
        home[np.array(v) - 1] = k
    fig, (left, right) = plt.subplots(1, 2, figsize=(7.2, 2.8), width_ratios=(1, 1.5), layout="constrained")
    left.plot(L, [(g[:, 0] > exit_x).sum() for g in grown], color=INK, lw=1.6)
    left.set(xlabel="Chain length", ylabel="Residues past x = 100 Å", title="Leaving the ribosome")
    for k, ls in zip(dom, ("-", "--", (0, (5, 1, 1, 1)))):
        inside = pairs[(home[pairs] == k).all(1)]
        share = 100 * np.array([formed(g, ca, inside).sum() for g in grown]) / len(inside)
        right.plot(L, np.convolve(np.pad(share, 2, "edge"), np.ones(5) / 5, "valid"), color=DOMAIN[k], lw=1.6, ls=ls, label=f"domain {k}")
        print("B.2", k, len(inside), "end of synthesis", share[-1].round(0), "after ejection", round(100 * np.mean([formed(e, ca, inside).mean() for e in eject[-50:]])))
    right.legend(loc="upper left"); right.set(xlabel="Chain length", ylabel="Native contacts formed (%)", ylim=(0, 50), title="Folding of each domain during synthesis")
    fig.savefig(img / "folding.png"); plt.close(fig)


# ------------------------------------------------------------------------------------- C.1
def c1(runs, out):
    here, img = runs / "C1", folder(out, "C1_temperature_remd")
    code = secondary_structure(here / "1JO8_stride.dat")
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), layout="constrained")
    for ax, T, state in zip(axes, (298, 400), ("folded", "unfolded")):
        run = here / f"T{T}"
        psf = next(run.glob("*.psf"))
        u = mda.Universe(str(psf), str(run / "remd.dcd"))
        x = np.array([f.positions for f in u.trajectory], float)
        q = q_table(here, "1JO8_domain_topo.yaml", "1JO8.pdb", psf, run / "remd.dcd")["Q_protein"]
        keep = np.linspace(len(x) // 4, len(x) - 1, 12).astype(int)
        print("C.1", T, "mean Q", q[len(q) // 4:].mean().round(2))
        n = x.shape[1]
        ref = x[keep[0]]
        y = superpose(x[keep], np.arange(n), ref); y = superpose(y, np.arange(n), y.mean(0) if T == 298 else ref)
        reps = colored(code, n, "Tube 0.5 12")
        picture(ax, render(psf, (y - y.mean((0, 1))) @ flat(y[0]), reps, None, draw="0:11", size=(900, 900), scale=0.9 if T == 298 else 0.6),
                f"{T} K: {state}, mean Q = {q[len(q) // 4:].mean():.2f}", 0.85)
    fig.savefig(img / "00_two_states.png"); plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--runs", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True, help="the tutorials/ folder")
    every = [k for k in ("a1", "a2", "a3", "a4", "a5", "a6", "b1", "b2", "c1") if k in globals()]
    ap.add_argument("--only", nargs="+", default=every, choices=every)
    args = ap.parse_args()
    for name in args.only:
        globals()[name](args.runs.resolve(), args.out.resolve())
