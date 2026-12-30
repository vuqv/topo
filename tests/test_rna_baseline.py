"""Energies and forces of the TIS RNA chain, pinned to the values of commit 376e9e3.

The numbers were written before the RNA code was split into one class for each RNA model
(OpenSpec change ``add-rna-model-choice``). They cover the RNA alone and the RNA with a
folded, a mixed and a fully disordered protein, built from inputs without ``rna_model``.

Rewrite the file only for an intended change of the energies::

    python tests/test_rna_baseline.py
"""
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("openmm")
import openmm as mm
from openmm import unit

import topo

ROOT = Path(__file__).resolve().parents[1]
PDB = ROOT / "tutorials/A1_single_domain_quickstart/P0CX28_clean.pdb"
REFERENCE = Path(__file__).resolve().parent / "data/rna_reference.npz"
N_RES, T = 106, 300.0
MIXED = "GACUUGCAAGCCAUGGUUAACGUCAGAUCC"
CASES = {"rU30": None, "mixed30": None, "folded": 0, "partly": 20, "disordered": N_RES}


def build(case, folder):
    if CASES[case] is None:
        return topo.models.buildRNAModel("U" * 30 if case == "rU30" else MIXED, T, seed=1,
                                         check_forces=False)
    domain = None
    if CASES[case]:
        domain = Path(folder) / f"{case}.yaml"
        domain.write_text(f"n_residues: {N_RES}\ndisordered:\n  residues: [1-{CASES[case]}]\n")
    # The reference was written when protein bonds were rigid by default.
    return topo.models.buildProteinRNAModel(str(PDB), MIXED, T, seed=1, check_forces=False,
                                            constraints="AllBonds",
                                            domain_def=domain and str(domain))


def start(model):
    return np.array([list(p) for p in model.positions.value_in_unit(unit.nanometer)])


def crowded(model):
    """A dense arrangement: the RNA is compressed and pushed into the protein, all beads are
    moved at random, and a short minimization removes the extreme overlaps."""
    x, rng = start(model), np.random.default_rng(11)
    n = model.rna_start or 0
    center = x[n:].mean(0)
    x[n:] = 0.7 * (x[n:] - center) + (x[:n].mean(0) if n else center)
    context = mm.Context(model.system, mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName("Reference"))
    context.setPositions(x + rng.normal(0, 0.02, x.shape))
    mm.LocalEnergyMinimizer.minimize(context, maxIterations=100)
    x = context.getState(getPositions=True).getPositions(asNumpy=True)
    return np.array(x.value_in_unit(unit.nanometer))


def evaluate(model, x):
    """{force name: energy} and {force name: forces}, in kJ/mol and nm, double precision."""
    context = mm.Context(model.system, mm.VerletIntegrator(0.001),
                         mm.Platform.getPlatformByName("Reference"))
    context.setPositions(x)
    energy, forces = {}, {}
    for i, name in enumerate(model.forceGroups):
        state = context.getState(getEnergy=True, getForces=True, groups={i})
        energy[name] = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
        forces[name] = state.getForces(asNumpy=True).value_in_unit(
            unit.kilojoule_per_mole / unit.nanometer)
    return energy, forces


@pytest.mark.skipif(not PDB.exists(), reason=f"fixture PDB missing: {PDB}")
@pytest.mark.parametrize("case", CASES)
def test_energies_and_forces_are_unchanged(case, tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)                              # STRIDE writes its cache here
    model = build(case, tmp_path)
    with np.load(REFERENCE) as ref:
        assert np.allclose(start(model), ref[f"{case}/start"], rtol=0, atol=1e-12)
        energy, forces = evaluate(model, ref[f"{case}/x"])
        names = list(ref[f"{case}/names"])
        for i, name in enumerate(names):
            if "Non-Bonded" in name or "Excluded Volume" in name:
                if CASES[case] is not None:
                    continue            # soft core of folded pairs: test_unified_nonbonded.py
                name = "Ashbaugh-Hatch Energy"
            assert energy[name] == pytest.approx(ref[f"{case}/energy"][i], rel=1e-9, abs=1e-9), name
            expected = ref[f"{case}/forces"][i]
            assert np.allclose(forces[name], expected, rtol=0,
                               atol=1e-9 * max(1.0, np.abs(expected).max())), name


def write():
    import os
    import tempfile
    data = {}
    with tempfile.TemporaryDirectory() as folder:
        os.chdir(folder)
        for case in CASES:
            model = build(case, folder)
            x = crowded(model)
            energy, forces = evaluate(model, x)
            data.update({f"{case}/start": start(model), f"{case}/x": x,
                         f"{case}/names": np.array(list(energy)),
                         f"{case}/energy": np.array(list(energy.values())),
                         f"{case}/forces": np.array(list(forces.values()))})
            print(case, {k: round(v, 4) for k, v in energy.items()})
        os.chdir(ROOT)
    np.savez_compressed(REFERENCE, **data)
    print(f"wrote {REFERENCE}")


if __name__ == "__main__":
    write()
