"""Energies and forces, term by term, of a set of systems, for comparing two versions of TOPO.

    python make_reference.py out.npz        # run with the version to record on PYTHONPATH

Double precision (Reference platform). The coordinates are the build's own with random
displacements, the same for every version. Used by tests/test_unified_nonbonded.py, which holds
the file made with commit 6173292, the last version with separate short-range forces.
"""
import contextlib, io, os, sys, tempfile, warnings
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import unit

REPO = Path(__file__).resolve().parents[1]
TUT = REPO / "tutorials"
P0 = TUT / "A1_single_domain_quickstart" / "P0CX28_clean.pdb"
AKE = TUT / "A2_multidomain_domain_scaling"
MIX = TUT / "A7_idr_mixed_protein"
ECOLI = REPO / "assets/csp/prepare_ribosome/structures/ecoli"
RIBO = ECOLI / "4v9d_50S_PtR_5jte_AtR_model_cg_trunc.pdb"
SEQ = "AUGGCUAACGUUCAGGAUCC"
L24 = ("L24", 42, 59)
PARTNER = {"bt": "tis", "calvados2": "calvados2", "hps_urry": "hps_urry"}


def domain_file(residues, model):
    path = Path(f"idr_{residues}_{model}.yaml")
    path.write_text(f"n_residues: 106\nintra_domains:\n  A: {{residues: [21-106], nscale: 1.5}}\n"
                    f"disordered:\n  residues: [{residues}]\n  model: {model}\n"
                    if residues != "1-106" else
                    f"n_residues: 106\ndisordered:\n  residues: [1-106]\n  model: {model}\n")
    return str(path)


def nascent(pdb, domain, length, loop=False):
    """A nascent chain of ``length`` residues in the E. coli ribosome."""
    from topo.csp.core import build_length_model, write_subset_structure
    from topo.csp.ribosome import append_flexible_l24_loop, append_ribosome, load_ribosome
    from topo.utils.nonbonded import build_nonbonded_interaction
    R, eps, rmin_2, idr = build_nonbonded_interaction(str(pdb), domain, return_rmin_2=True,
                                                      return_idr=True)
    write_subset_structure(str(pdb), length, "sub.pdb")
    if idr is not None:
        idr = {"idx": idr["idx"][idr["idx"] < length], "epsilon_kj": idr["epsilon_kj"],
               "model": idr["model"]}
    model = build_length_model("sub.pdb", np.ascontiguousarray(R[:length, :length]),
                               np.ascontiguousarray(eps[:length, :length]),
                               nascent_rmin_2=rmin_2[:length], idr=idr)
    ribo = load_ribosome(str(RIBO))
    try:
        _, idx = append_ribosome(model, ribo)
        if not hasattr(model, "ah_force"):
            raise TypeError
    except TypeError:                                  # versions before the unified force
        model = build_length_model("sub.pdb", np.ascontiguousarray(R[:length, :length]),
                                   np.ascontiguousarray(eps[:length, :length]),
                                   nascent_rmin_2=rmin_2[:length], idr=idr)
        _, idx = append_ribosome(model, ribo, nascent_rmin_2=rmin_2[:length])
    if loop:
        append_flexible_l24_loop(model, ribo, idx, *L24, str(ECOLI / "L24_atomistic.pdb"))
    # The last residues of the equilibrated chain in this tunnel.
    chain = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])]
                      for l in open(str(RIBO).replace(".pdb", "_coldstart.pdb"))
                      if l.startswith("ATOM")])[-length:] / 10
    assert len(chain) == length
    x = np.vstack([chain, ribo.coords_nm])
    return model, x


def two_chains():
    """1AKE cut into two chains that keep their native contacts, in a periodic box."""
    from topo.core import models
    lines = []
    for line in open(AKE / "1AKE_A.pdb"):
        if line.startswith("ATOM"):
            chain = "A" if int(line[22:26]) <= 117 else "B"
            if lines and lines[-1][21] != chain:
                lines.append("TER\n")
            lines.append(line[:21] + chain + line[22:])
    Path("two.pdb").write_text("".join(lines) + "TER\nEND\n")
    return models.buildCoarseGrainModel("two.pdb", box_dimension=12.0, check_forces=False)


def cases():
    from topo.core import models
    build = models.buildCoarseGrainModel
    off = dict(check_forces=False)
    yield "folded", lambda: build(str(P0), **off)
    yield "1ake", lambda: build(str(AKE / "1AKE_A.pdb"), domain_def=str(AKE / "domain.yaml"), **off)
    yield "mixed", lambda: build(str(MIX / "P28566.pdb"), domain_def=str(MIX / "domain.yaml"), **off)
    for idr, rna in PARTNER.items():
        yield f"idr_{idr}", lambda idr=idr: build(str(P0), domain_def=domain_file("1-106", idr), **off)
        yield f"rna_{rna}", lambda rna=rna: models.buildRNAModel(SEQ, 300.0, seed=3, rna_model=rna,
                                                                 **off)
        yield f"mixed_rna_{rna}", lambda idr=idr, rna=rna: models.buildProteinRNAModel(
            str(P0), SEQ, 300.0, seed=3, rna_model=rna, domain_def=domain_file("1-20", idr),
            rna_distance=0.4, **off)
    yield "ribosome_folded", lambda: nascent(P0, None, 60)
    yield "ribosome_mixed", lambda: nascent(P0, domain_file("1-20", "bt"), 60)
    for model in PARTNER:                              # no folded residue has emerged yet
        yield f"ribosome_idr_{model}", lambda model=model: nascent(
            P0, domain_file("1-106", model), 30)
    yield "two_chains", two_chains
    yield "ribosome_loop", lambda: nascent(P0, domain_file("1-20", "bt"), 60, loop=True)


def evaluate(model, x):
    """``{label: (energy, forces)}``. A force without a label of its own is ``other N``."""
    system = model.system
    label = {f.getForceGroup(): name for name, f in model.forceGroups.items()}
    system = mm.XmlSerializer.deserialize(mm.XmlSerializer.serialize(system))
    # The Yukawa energy of native contacts is a force of its own in the group of the others.
    n_built = len(label) + (getattr(model, "native_yukawa_force", None) is not None)
    names, extra = dict(label), len(label)
    for i in range(system.getNumForces()):
        f = system.getForce(i)
        # Forces added after the build (ribosome) are in group 0 beside the first named one.
        if i >= n_built:
            f.setForceGroup(extra); names[extra] = f"other {extra}"; extra += 1
    context = mm.Context(system, mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName("Reference"))
    context.setPositions(x)
    out = {}
    for g, name in names.items():
        s = context.getState(getEnergy=True, getForces=True, groups={g})
        out[name] = (s.getPotentialEnergy()._value, s.getForces(asNumpy=True)._value.copy())
    return out


def main(path):
    warnings.filterwarnings("ignore")
    path, data = os.path.abspath(path), {}
    os.chdir(tempfile.mkdtemp())
    for name, make in cases():
        with contextlib.redirect_stdout(io.StringIO()):
            made = make()
        model, x = made if isinstance(made, tuple) else (
            made, np.array([list(p) for p in made.positions.value_in_unit(unit.nanometer)]))
        for k, spread in enumerate((0.0, 0.03, 0.1)):
            y = x + spread * np.random.default_rng(k).normal(size=x.shape)
            if name.startswith("ribosome"):
                mobile = np.array([model.system.getParticleMass(i)._value > 0
                                   for i in range(len(x))])
                y[~mobile] = x[~mobile]
            result = evaluate(model, y)
            keep = (np.arange(len(y)) if not name.startswith("ribosome") else np.flatnonzero(mobile))
            data[f"{name}|{k}|x"], data[f"{name}|{k}|keep"] = y.astype(np.float64), keep
            for term, (e, f) in result.items():
                data[f"{name}|{k}|E|{term}"], data[f"{name}|{k}|F|{term}"] = e, f[keep]
        print(name, len(x), {t: round(e, 4) for t, (e, _) in result.items()}, flush=True)
    np.savez_compressed(path, **data)


if __name__ == "__main__":
    main(sys.argv[1])
