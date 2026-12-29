# TOPO Tutorials

Hands-on, ready-to-run tutorials for the TOPO package, a unified
(structure-based / Gō-like) coarse-grained model for globular and disordered
proteins, built on [OpenMM](https://openmm.org/).

Each subfolder is one self-contained example: it ships the input files you
need, and its `README.md` walks you through the run step by step and explains
the concepts involved. The tutorials fall into three parts: (A) simulating a
folded protein with the coarse-grained model, (B) co-translational
synthesis (growing the chain on the ribosome), and (C) advanced tutorials.
Start with Part A; Parts B and C both build on it and are independent of each other.

## New to TOPO? Start here

[Start here: a refolding simulation from a structure to Q curves](A0_start_here.md)
takes one protein through the whole workflow: structure and domains, `nscale`
optimization, a temperature quench, and Q analysis, with the checks to make
between stages. Read it first if you want to simulate your own protein. The
tutorials below explain each step in detail.

## What is TOPO? (the 1-minute version)

TOPO turns a folded-protein structure into a one-bead-per-residue (alpha-carbon,
"CA") coarse-grained model and simulates it in OpenMM. It is a structure-based
model: the native crystal structure you give it defines the energy minimum.
The force field has these terms:

- Bonds, angles, torsions: geometry of the CA chain (bonds are rigid
  constraints by default).
- Yukawa electrostatics: Debye–Hückel screened Coulomb between charged
  residues.
- Structure-based non-bonded (contacts): native
  contacts (pairs of residues close together in the folded structure) get an
  attractive well; everything else is repulsive. Contact nscales come from
  hydrogen bonds (via STRIDE), backbone–sidechain and sidechain–sidechain
  geometry, and optional per-domain scaling (Tutorial A.2).

Because the native state is the energy minimum, TOPO is used to study
folding/unfolding, domain motions, and mechanical/thermal stability.

For the full functional forms, constants, and where each parameter comes from,
see [The TOPO model: theory & force field](../usage/model_theory.rst).

## Prerequisites

1. A Python environment with TOPO and OpenMM installed. From the repo root the
   `topo` package must be importable:
   ```bash
   python -c "import topo, openmm; print('OpenMM', openmm.__version__)"
   ```
2. STRIDE on your `PATH`. TOPO calls `stride` to detect backbone hydrogen
   bonds for the contact potential. Check:
   ```bash
   which stride        # should print a path
   ```
   If `stride_output_file` is not set in `md.ini`, TOPO runs STRIDE for you and
   caches the result to `<pdb_prefix>_stride.dat`. If STRIDE is not installed,
   either install it or pre-compute the file (`stride -h yourprotein.pdb > stride.dat`)
   and point `stride_output_file` at it.
3. Optionally, a GPU. Most tutorial control files set `device = GPU`, which
   needs a CUDA device. Set `device = CPU` in the control file to run anywhere.

## How you run it

Every simulation is driven by a plain-text config file (conventionally
`md.ini`) and launched with either of:

```bash
topo-mdrun -f md.ini                  # the installed console command
python -m topo.mdrun -f md.ini        # same thing, as a module
python run_simulation.py -f md.ini    # same thing, the in-folder shim
```

The runner reads `md.ini`, builds the CA model from your PDB
(`topo.models.buildCoarseGrainModel`), and runs Langevin dynamics. It lives in
the package as `topo.mdrun`; each tutorial folder keeps a tiny `run_simulation.py`
that calls it (`from topo.mdrun import mdrun`), so every example stays
self-contained while the runner has a single canonical implementation.

A full reference for `md.ini` options lives in
[Simulation control options](../usage/simulation_control.rst);
the `domain.yaml` format is documented in
[Domain definition file](../usage/domain_definition.rst).

---

## Part A: Coarse-grained protein simulation

Model a folded protein as a one-bead-per-residue structure-based (Gō-like) model
and run / analyze its dynamics: the basic workflow, multidomain scaling, restarts
and outputs, many copies at once, contact-nscale optimization, temperature
protocols, disordered (IDR) regions, and RNA.

| # | Tutorial | What you learn |
|---|----------|----------------|
| A.1 | [Single-domain quickstart](A1_single_domain.md) | The minimal workflow: a config file, one PDB, run an MD simulation, read the outputs. |
| A.2 | [Multidomain & domain scaling](A2_multidomain.md) | Multidomain proteins: per-domain contact scaling via `domain.yaml`, including a discontiguous domain. |
| A.3 | [Restart & outputs](A3_restart.md) | Continuing a run from a checkpoint, and a tour of every output file. |
| A.4 | [Many copies in one run](A4_multicopy.md) | Run N non-interacting chains at once to fill the GPU, then split into per-chain trajectories. |
| A.5 | [Optimizing the contact nscale](A5_opt_nscal.md) | Automatically search the per-domain/interface `nscale` (*n*<sub>scale</sub>) that keeps each domain folded, instead of hard-coding it. |
| A.6 | [Temperature annealing & quenching](A6_anneal.md) | Run a temperature protocol: hold the protein hot to unfold it, then T-jump (or slow-cool) back to `ref_t` to study refolding. |
| A.7 | [Disordered / IDR regions](A7_idr_mixed.md) | Mark part of a chain intrinsically disordered via a `disordered:` section. The folded core keeps its shape while the tails and loops stay flexible. |
| A.8 | [An RNA chain](A8_rna_chain.md) | Simulate an unstructured RNA from its sequence with one of three RNA models, and measure its radius of gyration. |
| A.9 | [Protein with RNA](A9_protein_rna.md) | Simulate one protein with one RNA, starting from a sequence or from the PDB file of a complex. |

## Part B: Translation (protein synthesis)

Grow the nascent chain residue by residue, so it can fold as it is
synthesized. Both tutorials build on the Part A model and use codon-resolved
kinetics; they differ only in how the ribosome exit tunnel is represented: an
analytic bore (B.1) or an explicit truncated ribosome (B.2). See the
[protein synthesis overview](../usage/synthesis_overview.md) for the
biology and which model to use, and
[the ribosome structure](../usage/ribosome_preparation.md) for where tutorial B.2's
`ribosome_trunc.pdb` comes from (four organisms ship ready-made).

| # | Tutorial | What it is |
|---|----------|------------|
| B.1 | [Synthesis through an analytic tunnel](B1_translation_cylinder.md) | The exit tunnel is modelled analytically as a cylindrical bore through an infinite wall (a "hole in a wall"), with no explicit ribosome beads. The nascent chain is the only system, so it is fast and never jams, and the protein folds co-translationally as it extrudes and clears the bore. |
| B.2 | [Synthesis on a coarse-grained ribosome](B2_ribosome_synthesis.md) | The ribosome-based counterpart: grow the chain through TOPO's own truncated coarse-grained ribosome (`ribosome_trunc.pdb`, standalone, no CHARMM inputs), with codon-resolved kinetics and equilibrium-PTC seeding, then eject the completed protein. Worked on 4c5c (306 aa) and P0CX28 (106 aa). |

## Part C: Advanced tutorials

Enhanced sampling and free-energy analysis on top of the Part A model.

| # | Tutorial | What you learn |
|---|----------|----------------|
| C.1 | [Temperature replica-exchange MD (T-REMD)](C1_temperature_remd.md) | Run T-REMD (parallel tempering) with a hand-written driver or openmmtools, then use MBAR to get the heat capacity, melting temperature and folding stability. |

The ready-to-run files for each tutorial (PDB, `md.ini`, `run_simulation.py`,
…) live in the matching folder under
[`tutorials/`](https://github.com/vuqv/topo/tree/main/tutorials) in the repository.

Reference docs that complement the tutorials:

- [The TOPO model: theory & force field](../usage/model_theory.rst): every energy term, its formula, constants, and parameter sources.
- [Simulation control options](../usage/simulation_control.rst): every `md.ini` option.
- [Domain definition file](../usage/domain_definition.rst): the `domain.yaml` format.
- [Native-contact (Q) analysis](../usage/native_contacts.rst): measuring how folded the protein is.
- [Output files & log format](../usage/outputs.rst): every file a run writes, and how to parse the log.
- [Using TOPO from Python](../usage/python_api.rst): the scripting API.
- [Continuous synthesis protocol (CSP)](../usage/continuous_synthesis.md): the `topo-csp` codon-resolved synthesis runner: `csp.ini` options, the rigid-ribosome force field, the tRNA tether, and the movie tool.

---

## Conventions used in the tutorials

- Settings are small and fast (for example `md_steps = 5000`)
  so each example finishes in seconds. They are demos. A production run
  needs `md_steps` in the millions and usually a GPU.
- `minimize = no`: the input PDBs are native structures (already the model's
  energy minimum), so no pre-minimization is needed.
- Output files are written to the run folder `output_dir` (default `traj/`),
  named `<outname>.*` (default `traj.*`), and are not committed. You
  generate them by running the tutorial.
