"""Colors, VMD rendering and trajectory helpers shared by the tutorial figure scripts.

Needs ``vmd`` and ``convert`` on PATH, MDAnalysis and matplotlib.
"""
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
from matplotlib import font_manager
from PIL import Image, ImageDraw, ImageFont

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
           width=520, delay=8, draw=None, banner=None, extra="", update=False,
           scenery="", box=None):
    """Ray-trace coordinates (frame, atom, xyz) with VMD, to a trimmed PNG or a GIF.

    psf: a PSF or PDB file. reps: (VMD selection, VMD style, color[, material]). draw: frames
    shown on top of each other. banner: (text, color) of each GIF frame. extra: Tcl run after
    the view is set. update: re-evaluate the selections in every frame. scenery: Tcl that draws
    other molecules; the view is then set by ``box``, the lowest and highest x, y, z to show.
    """
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        u = mda.Universe(str(psf))
        with mda.Writer(str(tmp / "x.dcd"), u.atoms.n_atoms) as w:
            u.load_new(np.asarray(frames, dtype=np.float32), order="fac")
            for _ in u.trajectory:
                w.write(u.atoms)
        tcl = [f"mol new {{{Path(psf).resolve()}}} type {Path(psf).suffix[1:]} waitfor all",
               "animate delete all",
               f"mol addfile {tmp}/x.dcd type dcd waitfor all", "mol delrep 0 top",
               "display projection Orthographic", "color Display Background white",
               "axes location off", "display depthcue off", "display shadows on",
               "display ambientocclusion on", "display aoambient 0.85", "display aodirect 0.55",
               f"display resize {size[0]} {size[1]}"]
        number = {}                                                  # VMD colors 17 up: 8 is the background
        for k, (selection, style, color, *material) in enumerate(reps):
            c = number.setdefault(color, 17 + len(number))
            tcl += [f"color change rgb {c} {rgb(color)}", f"mol representation {style}",
                    f"mol color ColorID {c}", f"mol selection {{{selection}}}",
                    f"mol material {material[0] if material else 'AOChalky'}", "mol addrep top"]
            if update:
                tcl.append(f"mol selupdate {k} top on")
            if draw:
                tcl.append(f"mol drawframes top {k} {{{draw}}}")
        tcl += [scenery, "mol top 0", "animate goto 0", "display resetview"]
        if box is not None:
            low, high = np.asarray(box, float)
            c = (low + high) / 2
            tcl += ["foreach m [molinfo list] {molinfo $m set center [list {%.1f %.1f %.1f}]; molinfo $m set "
                    "global_matrix [list {{1 0 0 0} {0 1 0 0} {0 0 1 0} {0 0 0 1}}]}" % tuple(c),
                    f"scale to {1.5 / (high - low).max() * 2}"]
        tcl += [f"rotate {axis} by {angle}" for axis, angle in zip("xyz", rot)]
        tcl += [f"scale by {scale}", extra]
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
        if banner:
            font = ImageFont.truetype(font_manager.findfont("Arial"), 26 * images[0].shape[1] // width * 2 // 3)
            for k, (text, color) in enumerate(banner):
                bar = Image.new("RGB", (images[k].shape[1], 2 * font.size), color)
                ImageDraw.Draw(bar).text((bar.width // 2, bar.height // 2), text, "white", font, "mm")
                images[k] = np.vstack([bar, images[k]])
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
