# Changelog

All notable changes to TOPO are documented here. The format is loosely based on
[Keep a Changelog](https://keepachangelog.com/); releases correspond to git tags.

## [Unreleased]

### Changed
- **One short-range force.** The Ashbaugh-Hatch form now evaluates every pair except native
  contacts, which are 12-10-6 bonds. It replaces the 12-10-6 for folded pairs without a contact
  and for the ribosome. These pairs have `lambda = 0` and `epsilon = 0.00387` kJ/mol, which gives
  the same excluded volume at the same radii; their energies are therefore close to the previous
  ones but not equal. All other energies are unchanged. Log columns: `Native Contact Energy` and
  `Ashbaugh-Hatch Energy` replace `Custom Non-Bonded Energy`, `IDR Non-Bonded Energy` and the RNA
  columns. **Do not continue a checkpoint of an
  earlier version**: the energy function is another one.
- A native contact scaled to zero (`nscale: 0`) keeps its excluded volume. Before, the pair had
  no interaction at all.
- **Several chains in a periodic box:** chains with native contacts between them are one molecule
  for OpenMM and are wrapped into the box together. Coordinates in the `.dcd` can lie outside the
  box after the chains dissociate; energies are not affected.
- `nascent_ev_radii = per_aa` is removed; a nascent bead has one radius.
- **Faster synthesis on a ribosome** (`topo-csp`): from 600 mobile beads the nonbonded forces use
  OpenMM's neighbour list instead of interaction groups. JMJD3 at 1,682 residues on the truncated
  human 60S runs 2.5 times faster on a T4. The ribosome beads keep the order of their file
  (`keep_bead_order`), without which the list is 1.3 to 2.5 times slower. Energies and forces are the same; rounding differs, so a
  trajectory is not repeated step by step. `nonbonded_method = groups` gives the previous method.
- **PTC targets** (`optimal_ptc_targets`), the two points where the C-terminus is held: only ribosome
  beads within 3 nm are used, which takes about a minute with a whole 80S instead of many, and the best
  results of the search are refined until they converge. Before, the search stopped early on the human and
  *N. crassa* ribosomes, and its result changed with the last digits of the energy: for human by up to 1 A
  between ribosome files and TOPO versions. The human targets move by about 1 A, those of *N. crassa* by
  1.5 A, and those of yeast and *E. coli* by less than 0.1 A. A resumed run keeps the targets in its `dwell_times.dat`.
- The ribosome beads `P`, `R` and `BR` are called `RIBO_P`, `RIBO_R` and `RIBO_BR` in
  `model_parameters`. Ribosome PDB files do not change.

### Added
- **Bead files** (`bead_files`): new bead types and parameters for pairs of beads, without code.
  `extra_beads` of `buildCoarseGrainModel` places free single beads. `<outname>_pairs.csv` lists
  the parameters of every pair of bead types in a run. See "Adding a bead" in
  `docs/usage/model_theory.rst`.
- `nonbonded_method = auto | groups | list` in `csp.ini`. `traj_runinfo.log` records the method and
  the number of mobile beads of every stage.

### Removed
- `P0CX28_clean_stride.dat` in the top folder, left by a test and committed by mistake.

## [2026.4] — 2026-12-31

Headline: **RNA chains, alone or with a protein** (`tis`, `calvados2`, `hps_urry`), **late starts
of a synthesis from equilibrated templates**, and **flexible bonds by default**.

This is the last release in which folded, disordered, RNA and ribosome pairs have separate
short-range forces. The next one evaluates all pairs that are not native contacts with one
Ashbaugh-Hatch force. Checkpoints cannot be moved between the two.

### Added
- **Cold-start templates for a synthesis that begins above `L0 = 1`.** The first
  `L0` residues are read from an equilibrated template -- the last residues of a
  run that grew from `L0 = 1` with the same ribosome -- instead of being generated.
  Looked for as `<ribosome stem>_coldstart.pdb` beside the ribosome structure, and
  each of the four shipped ribosomes now carries one, so late starts need no new
  key; `cold_start_pdb` points elsewhere. A template records the ribosome's name
  and SHA-256, and a mismatch is fatal for the automatic pairing and advisory for
  one named by `cold_start_pdb`. Build them with `python -m topo.csp.coldstart`.
  Cold starting is a feature of `topo-csp`, reached by setting `L0` above 1; the
  builder is a one-off preparation step with no console command of its own.
- **Unstructured RNA chain, alone or with a protein** (`rna_sequence` in `md.ini`, or
  `topo.models.buildRNAModel` / `buildProteinRNAModel`), `rna_model = tis`, the default:
  three beads per nucleotide with
  harmonic bonds and angles, stacking between consecutive bases, excluded volume and
  electrostatics. Parameters from Zhang, Maity & Nguyen, Biophys. J. 125, 3456 (2026),
  with `eps = 0.2` kcal/mol for the excluded volume. RNA and protein interact through
  excluded volume and electrostatics only. Protein-only simulations are unchanged.
- **`rna_model` selects the RNA model**: `tis`, `calvados2` or `hps_urry`. It must match the
  IDR model (`bt`, `calvados2`, `hps_urry`); a protein without disordered residues takes any.
- **CALVADOS RNA chain** (`rna_model = calvados2`): two beads per nucleotide, parameters from
  the authors' code (Yasuda et al., J. Chem. Theory Comput. 2025). Used with the `calvados2`
  IDR model.
- **HPS RNA chain** (`rna_model = hps_urry`): one bead per nucleotide, HPS-KR values (Regy et
  al., Nucleic Acids Res. 2020). Used with the `hps_urry` IDR model; this pair has no
  published validation.
- **Protein–RNA complex from one structure file.** When `pdb_file` contains an RNA chain,
  its sequence and starting coordinates are read from the file and `rna_sequence` must not
  be set. RNA in `pdb_file` was ignored before; remove it from the file to simulate the
  protein alone.
- **Tutorials A.8 (an RNA chain) and A.9 (protein with RNA).**
- **Tutorial C.1: temperature replica-exchange MD (T-REMD)**, the first of a new
  Part C, "Advanced tutorials". Runs T-REMD on 1JO8 with a hand-written driver or
  openmmtools, then uses MBAR for the heat capacity, melting temperature and
  folding stability. Example data are included.
- **IDR parameter set `calvados2`** (`disordered: { model: calvados2 }`):
  `lambda_ij = (lambda_i + lambda_j) / 2` from the CALVADOS 2 per-residue
  stickiness of Tesei & Lindorff-Larsen, Open Res. Europe 2, 94 (2022), with
  `eps = 0.8368` kJ/mol. Only lambda is taken from CALVADOS 2: bead sizes,
  charges, bond length, bonded terms, exclusions, electrostatics and the cutoff
  remain TOPO's, so this is not the published CALVADOS 2 force field.

### Changed
- **BREAKING: bonds are flexible (harmonic) by default** (`constraints = None`; was
  `AllBonds`), in `topo-mdrun`, `topo-csp`, `topo-cylinder` and the Python builders. The
  parameters were designed for flexible bonds, and rigid bonds are slow on a GPU because
  OpenMM solves up to 1,024 constraints on one workgroup. A control file that sets
  `constraints` is unaffected. To continue or reproduce a run that relied on the old
  default, set `constraints = AllBonds`.
- **BREAKING: every harmonic term is now 1/2 k x^2**, in the code, the control files and the
  docs. `restraint_k` and `tunnel_k` were the k of k x^2: their defaults are doubled
  (83680 -> 167360 and 8368 -> 16736 kJ/mol/nm^2), as are the constants of the tunnel wall and
  the tRNA tether. The energies are the same. **Double the value in a control file that sets
  either key**; one that still has the old default prints a warning.
- **Docs: the protein bond constant is 41840 kJ/mol/nm^2**, the value of the code since
  2026-06-30. The docs still had 20920, which is 50 kcal/mol/A^2 for K x^2, without the 1/2.
- **BREAKING: a CSP run with `L0` > 1 now requires a cold-start template and aborts
  without one.** It previously laid the first `L0` residues along the tunnel axis.
  That layout put beads about 0.12 nm from the ribosome wall and the run died with
  an infinite or NaN energy before the first minimization step, so it was not
  usable above a short length; the abort names the path it looked for and the
  command that builds one. A run with `L0 = 1` is unchanged.
- **The cold-start layout is built at the angle potential's extended basin.**
  `cold_start_positions`, and the residues placed past a template's N-terminal end,
  advance `0.381 * sin(65 deg)` along the tunnel axis and alternate
  `0.381 * cos(65 deg)` across it. These are the two legs of one bond, so every
  bond is exactly the 0.381 nm `AllBonds` constraint length and every bond angle is
  130 degrees. The previous layout offset beads by a fixed 0.03 nm on top of a
  full-bond advance, which left bonds 1.2% long -- so a run with constrained bonds
  began by having the constraint solver displace them -- and angles at 162 degrees.
- **BREAKING: `calvados2` or `hps_urry` in `domain.yaml` together with an RNA needs the matching
  `rna_model`.** Without the key such a run used the `tis` RNA; it now stops with an error that
  names the key to add. `bt` and fully folded proteins keep the `tis` RNA and the same energies.
- The Ashbaugh–Hatch force is evaluated directly from `R_ij`, without converting it to
  `sigma_ij`. The function is the same; its OpenMM global parameter `rmin_scale` is gone.
- **BREAKING: the per-amino-acid `Rmin_2` table is now `rvdw * 2^(1/6)` from the
  full-precision transferable residue vdW radii.** The previous values were
  O'Brien's rounded radii; the new ones differ by at most 1.4%. This shifts the
  excluded-volume radii of disordered (IDR) residues and of ribosomal-protein
  beads. RNA bead radii are unchanged.
- **BREAKING: the IDR parameter set is selected with `model:`; `idr_scale` and
  `eps_ev_kj` are removed.** The `disordered:` section now takes `residues` and an
  optional `model: bt | hps_urry | calvados2` (default `bt`). A YAML that contains
  `idr_scale`
  or `eps_ev_kj` fails with a `ValueError` that names the key and points to
  `model:`. A legacy `eps_gen_kj: 0.0` is still accepted; any non-zero
  `eps_gen_kj` is an error, as is an unknown `model:`. To migrate, delete the two
  keys: `model: bt` reproduces the previous defaults (`idr_scale: 0.10`,
  `eps_ev_kj: 0.8368`). Other values of the removed keys, including the
  `idr_scale: 0` self-avoiding reference, can no longer be requested.
- **The IDR force is written in the Ashbaugh–Hatch lambda form.** With
  `sigma_ij = R_ij / 2^(1/6)`, an IDR-involving pair has
  `U = 4 eps [(sigma/r)^12 - (sigma/r)^6] + (1 - lambda_ij) eps` for `r <= R_ij`
  and `U = lambda_ij * 4 eps [(sigma/r)^12 - (sigma/r)^6]` beyond it, so its well
  depth is `lambda_ij * eps`. A model is a shipped 20×20 residue-pair table
  `lambda_ij` plus its energy scale `eps` (0.8368 kJ/mol for every model), stored
  in `topo/parameters/data/idr/<model>.yaml` and generated by
  `scripts/make_idr_lambda_tables.py`.
  - `bt` (default): `lambda_ij = 0.10 * eps_BT(i,j) / 0.8368`, numerically the
    previous default model.
  - `hps_urry`: `lambda_ij = (lambda_i + lambda_j) / 2` from the Urry hydropathy
    scale of Regy, Thompson, Kim & Mittal, Protein Sci. 30, 1371 (2021). GLU–GLU
    has `lambda_ij = -0.08` and is purely repulsive. Only lambda is taken from
    HPS-Urry: bead sizes, bonded terms, exclusions, electrostatics and the cutoff
    remain TOPO's, so this is not the published HPS-Urry force field.
- **The non-native energy floor is no longer applied to IDR pairs.** The well depth
  of an IDR–IDR or IDR–folded pair is exactly `lambda_ij * eps`.
- **The IDR force's OpenMM global parameter is renamed `epsEV` → `epsilon`.**
  Finish in-flight continuous-synthesis runs on the previous version; do not
  resume them across this change.

### Fixed
- `<pdb_prefix>_CA.pdb` holds the coordinates of the input structure, as documented. With
  `minimize = yes` it held the minimized ones, and a restart replaced it. Fractions of native
  contacts or RMSD values computed against the old file change slightly; for proteins with
  disordered residues they can change a lot. `topo.analysis` reads the all-atom structure and is
  not affected.
- `rna_distance` is measured to the closest periodic image. A long RNA in a small box could start
  much closer than requested. A placement that ends more than 0.1 nm too far away is also
  repeated. `<outname>_rna.json` now records the requested distance, the generated one and the
  one at the start of the dynamics.
- With `init_position`, `<outname>_start.pdb` and `<outname>_rna.json` describe the supplied
  coordinates. They described the generated placement, which the run did not use.
- A restart of a `tis` RNA at another `ref_t` stops with an error. The stacking energy kept the
  temperature of the checkpoint before.
- `restart = yes` without a checkpoint is a complete fresh run: it writes the RNA record and
  minimizes when asked to.
- `tcoupl = no` stops with a clear error when the control file is read. It was accepted before, and
  every such run failed later with a `TypeError`.
- Multi-copy runs (`n_copies` > 1) with `pbc = yes` failed at start-up, because the
  copied system lost its periodic box.

### Docs
- `usage/model_theory` describes the three RNA models, their pairing with the IDR models, their
  limits and the size of the isolated chain. Tutorials A.8 and A.9 show how to switch models.
- `usage/disordered_regions`, `usage/model_theory`, `usage/optimization_control`
  and Tutorial A.7 describe the `model:` key and the lambda form, and no longer
  describe `idr_scale` or `eps_ev_kj` as settings.
- `usage/disordered_regions` has a section on the `calvados2` model, with the same
  "not the published force field" warning as `hps_urry`, and cites Tesei &
  Lindorff-Larsen (2022).
- The IDR validation in `usage/disordered_regions` is replaced by a benchmark of
  the three models against SAXS radii of gyration for 22 disordered proteins
  (Tesei et al. 2021, Table S1; 5 copies × 500 ns at the experimental
  temperature). RMS relative error: `bt` 9.9%, `calvados2` 10.2%, `hps_urry`
  17.5%. `bt` and `calvados2` are not distinguishable on this set; `hps_urry` is
  too compact. The page gains two figures (`img/idr_benchmark_comparison.png`,
  `img/idr_benchmark_correlation.png`) and a per-protein table; the previous
  18-protein table and figure are removed from the page.
- New "Start here" tutorial (`tutorials/A0_start_here`): one page that takes a
  globular protein from an all-atom structure to Q curves after a temperature
  quench. It covers structure and domain assignment, `nscale` optimization with
  `topo-optimize`, the quench with `topo-mdrun`, and Q analysis, with the checks
  to make between stages and a workflow schematic. The figure is drawn by
  `tutorials/_viz/workflow_schematic.py`.
- The tutorials index now leads with a pointer to the "Start here" page, followed
  by what TOPO is, the prerequisites and how to run a simulation. The tutorial
  tables come after these sections.
- The tutorials index no longer says the tutorials default to `device = CPU`.
  Most tutorial control files set `device = GPU`.
- Plain-prose pass over the README, the tutorials and the usage and module pages:
  em dashes and bold inside sentences were removed, and tutorial titles now use a
  colon ("Tutorial A.1: ..."). No commands, keys, numbers or technical statements
  were changed.

## [2026.3] — 2026-07-21

Headline: **SAXS-calibrated IDR defaults** — a generic cohesion term and transferable
van der Waals radii bring disordered-chain dimensions in line with experiment, and TOPO
is now described as a unified model for globular *and* disordered proteins.

### Added
- **Generic cohesion for disordered regions.** The IDR–IDR well depth is now
  `max(eps_NN, eps_gen + idr_scale * eps_BT)`: a sequence-independent generic term
  `eps_gen_kj` (new optional `disordered:` key) added to the sequence-dependent BT
  sidechain–sidechain energy. `eps_gen` sets the overall level of collapse and is the
  knob to turn first when tuning how compact a disordered chain is; `eps_BT`
  modulates it by residue-pair type.

### Changed
- **IDR defaults are now SAXS-calibrated (behavior change).** `eps_gen_kj` defaults
  to **2.25 kJ/mol** and `idr_scale` to **1.0** (was `0.03`, i.e. the
  sequence-dependent BT term now enters at full strength). The pair was calibrated
  against SAXS radii of gyration for 24 fully-disordered proteins (90 ns each): RMS
  fractional Rg error
  **33%**, Pearson *r* **0.79**, OLS slope **0.71** — comparable to the HPS-Urry
  force field (29% / 0.69 / 0.54) on the same benchmark. See the new *Validation
  against SAXS* section of `usage/disordered_regions` for the plot and protocol.
  **A run with a `disordered:` section that omits these keys will produce
  substantially more compact ensembles than before**; pin `eps_gen_kj`/`idr_scale`
  explicitly to reproduce older results, and do not mix old and new IDR trajectories
  in one analysis.
- **`idr_scale: 0` alone is no longer a self-avoiding chain.** Because `eps_gen_kj`
  now defaults to 2.25, a pure self-avoiding chain requires **both** `idr_scale: 0`
  and `eps_gen_kj: 0`.
- **IDR well positions use a transferable per-AA van der Waals radius.** Disordered
  residues now carry `rvdw` (~11% tighter than the bare `Rmin/2` they used before),
  and pair wells are the plain sum of per-bead radii. A folded bead keeps its native
  Karanicolas–Brooks radius in folded–IDR cross pairs (previously it was also
  shrunk). Folded–folded pairs are unchanged. The same radius now reaches both the
  intra-chain and nascent↔ribosome excluded-volume channels consistently. See
  `usage/disordered_regions` for how `rvdw` is derived.

- **TOPO is now described as "a unified coarse-grained model for globular and
  disordered proteins."** The old tagline ("TOPOlogy-based coarse-grained model for
  folded prOteins") predated IDR support and undersold what the model covers; the
  acronym expansion is dropped and TOPO is simply the name. Applied across the
  README, docs, `pyproject.toml` description, module docstrings, and `CITATION.cff`
  (title + abstract, so the next Zenodo release deposits under the new name).

### Fixed
- Minimizer no longer spins forever when the max force cannot reach the 10 kJ/mol/nm
  target: the tolerance loop now exits at the floor and reports progress per
  iteration.
- `model_parameters` uses standard average residue masses.

### Docs
- **`usage/model_theory` per-residue table corrected.** The masses were stale and
  several were plain wrong (ARG 114 → 156.19, HIS 114 → 137.14, PRO 114 → 97.12,
  CYS 114 → 103.14, ASP, GLU, GLN); the `Radii (nm)` column was neither the right
  header nor the right numbers — it is `Rmin_2` and the values were ~1.8× too large
  (ALA 0.504 → 0.2862). All 20 rows now match `model_parameters` exactly.
- **`Rmin_2` is documented as a transferable parameter.** New section explaining
  that the table is per residue *type* and is used only where a bead has no native
  structure to measure (ribosome scenery, IDR beads, the nascent-chain fallback) —
  a folded domain never uses it, taking per-residue Karanicolas–Brooks radii from
  the input structure instead.
- **The contact-potential pair-class table covers disorder.** It previously listed
  only native and non-native pairs; IDR–ordered (excluded volume, folded bead keeps
  its K–B radius) and IDR–IDR (`rvdw` sum, `max(eps_NN, eps_gen + s_IDR * eps_BT)`)
  are now spelled out alongside them.
- **IDP/IDR support is stated up front** in the README, `index`, `overview`,
  `modules/introduction`, and `usage/model_theory`, which all described TOPO as
  folded-proteins-only. Removed the note in `modules/introduction` claiming COSMO
  was the more appropriate tool for disordered proteins — TOPO handles them.
- Removed the stale "Heads-up for readers of older docs" note about a
  Gaussian-quartic dihedral, and rendered the 12-10-6 equations with proper
  fractions.

## [2026.2] — 2026-07-18

Headline: **intrinsically disordered regions (IDRs)** in the Cα model, together with
a per-part tutorial reorganization and a round of optimizer / config refinements.

### Added
- **Disordered / IDR regions.** An optional `disordered:` section in the
  `domain_def` YAML marks residues whose native contacts are removed and replaced by
  a weak, non-specific attraction. One knob — `idr_scale` (default `0.03`; `0` = a
  pure self-avoiding chain). The mask reaches the energy path (`apply_disorder`), the
  native-contact (Q) analysis, and the nscale optimizer (IDR-involving contacts are
  excluded from Q), and continuous synthesis gets it for free — all from the single
  section. Folded-only runs (no `disordered:` section) are byte-for-byte identical.
  `intra_domains` is now optional, so a fully-disordered chain needs only
  `disordered:` + `n_residues`.
- **Tutorial A.7 — a protein with IDRs** (mixed folded + disordered, P28566) and a
  **Disordered / IDR regions** user guide (how the model treats each pair class, how
  to write the `disordered:` section, and sourcing IDR ranges via MobiDB or the
  AlphaFold pLDDT < 70 proxy).
- IDR build-log reporting: a compact, range-collapsed domain/IDR overlap notice, and
  an "IDR masking" line reporting how many input-structure native contacts are
  excluded vs kept.

### Changed
- **Tutorials renumbered to a per-part scheme:** Part A `A.1–A.7`, Part B `B.1–B.2`
  (folders and doc stubs renamed accordingly, cross-references updated).
- **Optimizer / config:** control files no longer need an `[OPTIONS]` header; each
  round's `md.ini` is headerless; `outdir` is a control key; STRIDE is computed once
  into the optimization root and reused every round; the `--python` flag was dropped.
- **Default protocol:** `md_steps` 10 000, output frequency 5000, optimizer
  `ref_t` 300 K.
- Internal refactors: a single `run_stride` in `topo.utils.external`; the non-bonded
  energy constants flattened into named UPPER_CASE module constants.

### Fixed
- The build-time large-force check prints a concise notice instead of a multi-line
  `RuntimeWarning` for a benign, unminimized input.

### Docs
- README Citation section with Zenodo DOI badges; the enhanced-sampling and
  custom-MD examples split into self-contained folders; an optimizer control-options
  page plus option-table cleanup; stale references to an earlier tutorial layout
  removed; meta-commentary trimmed across the doc set.

## [2026.1] — 2026-07-12

**Initial tagged release.** Releases use CalVer `YEAR.N`; this first 2026 release
(`2026.1`) keeps TOPO in lockstep with its
sibling project [COSMO](https://github.com/vuqv/cosmo) (whose `cosmo.csp` mirrors
`topo.csp`). This entry summarizes TOPO's feature set at first release.

TOPO is a topology-based (Gō-like) coarse-grained MD engine for **folded proteins**,
built on OpenMM. From one folded-protein structure it builds a one-bead-per-residue,
structure-based model and powers two complementary workflows.

### Part A — Folded-protein simulation
- **Structure-based (Gō) model**: bonds, angles, sequence-dependent periodic torsions,
  Debye–Hückel electrostatics, and a native-contact potential (STRIDE secondary
  structure; PULCHRA back-mapping).
- **Per-domain contact scaling** — `nscale` per domain and per interface via a
  `domain.yaml` definition file.
- **`topo-mdrun`** simulation runner (`md.ini`): PBC, Langevin thermostat + barostat,
  minimization, and **checkpoint/restart**.
- **Temperature protocols** — annealing / quenching (jump and linear-ramp).
- **Multi-copy runs** — pack `n_copies` independent, non-interacting chains into one
  system to saturate a GPU and collect N trajectories per run (`split_chains`).
- **`topo-optimize`** — calibrate per-domain `nscale` from stability criteria.
- **Analysis** — native-contact and mirror-image (chirality) detection utilities.

### Part B — Co-translational protein synthesis (`topo.csp`)
- Grows the nascent chain N→C with codon-resolved kinetics, in two confinement models:
  - **Cylinder model** (`topo-cylinder`) — an analytic cylindrical exit tunnel (no
    ribosome beads; fast, never jams).
  - **CG-ribosome model** (`topo-csp`) — an explicit coarse-grained ribosome as rigid
    scenery, with the 3-stage elongation cycle and the A→P C-terminus switch.
- **Standalone CG ribosome** — no external CHARMM `.cor/.psf/.prm` at runtime; the
  ribosome loads from a truncated CG PDB. Structures are provided for **four organisms
  — E. coli, yeast, N. crassa, and human** — swapped via the `ribosome` key.
- **Per-codon kinetics** with dwell-time tables (E. coli, human, yeast, N. crassa);
  **mRNA generator** (`topo-make-mrna`) in fastest / slowest / median synonymous-codon
  modes.
- **tRNA tether**, **rigid-bond (`AllBonds`) support**, **resume** (continue from the
  last completed residue), and a post-synthesis **ejection** phase.
- **Movie tool** (`topo-csp-movie`) — stitch per-residue/-stage trajectories into a VMD
  movie, with `--tunnel` (analytic tunnel) or `--ribosome` (CG ribosome) scenery.

### Tooling & docs
- **Console commands**: `topo-mdrun`, `topo-optimize`, `topo-csp`, `topo-cylinder`,
  `topo-csp-movie`, `topo-make-mrna`.
- **Eight hands-on tutorials** (single-domain, multidomain, restart, multi-copy,
  nscale optimization, anneal/quench, cylinder synthesis, ribosome synthesis) and full
  Sphinx documentation (usage guides + API reference), including a
  "Visualizing the synthesis process" page.
- The CG ribosome pipeline is standalone with model parameters consolidated into a
  single source of truth (`model_parameters`), and 100% docstring coverage.

### Credit
The `topo.csp` continuous-synthesis subsystem follows the published continuous-synthesis
protocol (Jiang, Nissley & O'Brien), adapted to TOPO's structure-based Gō model.
