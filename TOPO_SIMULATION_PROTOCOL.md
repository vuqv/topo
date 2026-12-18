# TOPO protocol: from a protein to a misfolding propensity

Standalone instructions for preparing, running and analysing TOPO (Cα structure-based model)
temperature-quench refolding simulations of one or more proteins. Written so that an AI agent
(or a person) can read only this file and carry out every stage.

Pipeline, per protein:

```
setup  ->  optimization  ->  quench  ->  mirror check  ->  order parameters (Q, G)  ->  MSM  ->  propensity
(domains)  (nscale)          (100 x)     (exclude)         (per frame)                 (states)
```

Values below are recommended defaults. Change a default only when the user asks, and keep it fixed
within a study, otherwise proteins are not comparable. Placeholders in `<angle brackets>` must be
filled in for your site and study before starting.

---

## 0. Rules for the agent

- Plan first; show the plan (proteins, folders, which stages) and wait for approval.
- Never modify the input structure, the reference code, or files of a finished stage. Write new
  files; scripts skip files that already exist. Back up a derived table before regenerating it.
- Do not submit SLURM jobs, sync to/from scratch, delete anything, or commit to git unless the user
  says so in the current session.
- Domain revision (step 1.3) and any manual nscale override (step 2.4) are the user's decisions:
  propose, do not apply.
- After each stage, verify (the checks listed per stage) and report the result, including failures.
- Keep a progress table (one row per protein, one column per stage) and a dated log of decisions.

## 0.1 Site configuration (fill in / confirm before starting)

| Setting | What to fill in |
| --- | --- |
| Conda init | `<path>/miniconda3/etc/profile.d/conda.sh` |
| Simulation env | `<sim-env>` with topo and OpenMM; the OpenMM CUDA build must be supported by the GPU nodes' driver |
| Analysis env (GQ.py) | `<analysis-env>` (MDAnalysis, ParmEd, pandas, scipy, scikit-learn, deeptime/PyEMMA for the MSM) |
| STRIDE | `<path>/stride` (added to `PATH`) |
| SLURM GPU | `--partition=<gpu-partition> --account=<account> --gres=gpu:1` (check whether your site needs `srun`) |
| SLURM CPU | `<cpu-partition>` (mirror scan: 16 cores; GQ: 8 cores, `--requeue`) |
| Structures | AlphaFold v4 models `AF-<ACC>-F1-model_v4.pdb` (single chain A) |
| Work area | run on fast scratch storage, keep the master copy on permanent storage, sync back per finished protein |
| Reference code | `<your scripts folder>` (input generation, job scripts, analysis notebooks) |

## 0.2 Folder layout

One standalone folder per protein, named `<IDX>_<ACC>` (`IDX` zero-padded to 2 digits up to 99,
3 digits above; never re-pad existing folders):

```
<IDX>_<ACC>/
  setup/      <ACC>.pdb                 input structure (copy; never edited)
              domain.yaml               domain seed (TED/CATH), revised by hand
              domain_optimized.yaml     calibrated model, copied here by the opt job
              calibration_status.txt    CONVERGED / FALLBACK
  opt/        optimize.ini, job_opt.sh  ->  opt_out/ (rounds, optimization.log)
  quench/     md.ini, job_quench.sh     ->  traj/ (traj_quench.dcd, traj.dcd, traj_0..99.dcd, traj.psf,
                                               mirror/, OP/Q, OP/G),  <ACC>_stride.dat
  analysis/   gq_inputs/, QG.npy, free energies, MSM notebook + msm_results/
```

Project level: the protein list (`idx, ACC, group labels`), `proteins.txt`, `domain_summary.tsv`,
`PROGRESS.md`, `analysis_summary/`.

---

## 1. Setup

**1.1 Structure.** Copy the AlphaFold model to `setup/<ACC>.pdb`. Require one chain with Cα
residues numbered 1..N without gaps (topo's domain residues are 1-based over the PDB residues).
Stop and report otherwise. Use the full-length model; note if the AF sequence version differs from
current UniProt.

**1.2 Domain seed from TED.** Download `https://ted.cathdb.info/api/v1/uniprot/summary/<ACC>`
(keep the JSON; never overwrite). Use TED domains of the same AF model version (v4 chopping). Write
`setup/domain.yaml`, domains sorted by first residue:

```yaml
# UniProt ID : <ACC>
# AlphaFold  : https://alphafold.ebi.ac.uk/entry/<ACC>   (model AF-<ACC>-F1-model_v4)
# Protein    : <organism>, 190 residues, <study labels, if any>
#
# Domains below are a SEED taken strictly from TED (consensus domains, AF v4 chopping = the same
# model as setup/<ACC>.pdb). Review them against the structure and revise by hand (step 1.3).
#   residues : 1-based positions in setup/<ACC>.pdb; "a-b" ranges, several segments allowed.
#              Residues in no domain go to topo's automatic 'X' domain (nscale 1.0, NOT calibrated).
#   class    : from the CATH class digit, 1 alpha, 2 beta, 3 alpha-beta. FIXME = TED has no CATH
#              label: set it by hand. It selects the nscale ladder used by the optimizer.
#   nscale   : 1.0 is a PLACEHOLDER, not a model parameter. topo-optimize (step 2) calibrates it per
#              domain and per interface and writes the result to domain_optimized.yaml; this file
#              keeps 1.0. Do not tune it here.
#   names    : TEDnn = TED domain nn (TED's own number, ordered here by first residue).
#              Hand edits: split -> TED01a, TED01b; merge -> TED01_02; new domain -> D01, D02.
#              Allowed: letters, digits, '_'. Not allowed: '-', the name 'X'.
#              Interfaces are named by topo as <A>-<B> (e.g. TED01-TED02).
#
# Revision log (date, who, what):
#   YYYY-MM-DD  TED seed generated
n_residues: 190
intra_domains:
  TED01:   # CATH 3.30.70.270, consensus high, pLDDT 91
    residues: [5-120, 150-185]      # TED chopping "5-120_150-185" -> list of segments
    class: alpha-beta
    nscale: 1.0                     # placeholder, optimized in step 2
```

(Example values; the header lines are filled per protein. The UniProt ID sits alone on the first
line so it can be copied straight into the AlphaFold database search.)

**`n_residues` and residue numbering rules**
1. `n_residues` = the number of protein residues (Cα atoms) in `setup/<ACC>.pdb`, the exact file the
   simulation uses. Count it from that file, e.g.
   `grep -c '^ATOM.\{8\} CA ' setup/<ACC>.pdb`; never take it from UniProt, TED, the sequence length in a
   database, or the last residue number.
2. Every residue of that PDB is one bead: no trimming in the YAML. To simulate a fragment (e.g. drop
   disordered termini), make a trimmed PDB **renumbered 1..N**, save it as the setup structure, and set
   `n_residues` to the new N.
3. `residues` in `intra_domains` are **positions 1..n_residues in chain order** (bead index), not PDB
   residue numbers. They coincide only when the PDB is numbered 1..N without gaps, which is why step 1.1
   requires that numbering. If TED (or any source) uses a different numbering, convert it first
   (e.g. AF v4 vs current UniProt can differ by an offset; record it in the header).
4. Each listed range must lie within 1..n_residues. Residues not listed anywhere = the `X` domain.
5. Check: `topo-optimize` and `topo.analysis.native_contacts` stop when `n_residues` differs from the
   structure, but `topo-mdrun` does not check it. Verify `n_residues` = PDB Cα count yourself before any
   run (also after editing the domains), and report a mismatch instead of guessing.

**No residue in two domains (mandatory check).** Each residue belongs to at most one domain in
`intra_domains` (unlisted residues form `X`). topo does **not** detect an overlap: a residue listed in
two domains is silently assigned to one of them, so the domain and interface definitions, and the
nscale calibrated for them, no longer mean what the file says. Typical cause: TED or hand-edited
boundaries sharing end residues (e.g. `TED01: [1-118]`, `TED02: [115-199]`). Run this check on every
`domain.yaml` after generating it and after every edit, and do not start step 2 until it prints `OK`:

```bash
python - setup/domain.yaml setup/<ACC>.pdb <<'EOF'
import sys, yaml
y, pdb = sys.argv[1], sys.argv[2]
c = yaml.safe_load(open(y)); n = int(c["n_residues"])
nca = sum(1 for l in open(pdb) if l.startswith("ATOM") and l[12:16].strip() == "CA")
owner, err = {}, []
if n != nca: err.append(f"n_residues {n} != {nca} CA atoms in {pdb}")
for name, d in c.get("intra_domains", {}).items():
    if "-" in str(name) or name == "X": err.append(f"bad domain name {name}")
    if d.get("class") not in ("alpha", "beta", "alpha-beta"): err.append(f"{name}: class {d.get('class')}")
    if "nscale" not in d: err.append(f"{name}: no nscale")
    for seg in d["residues"]:
        a, _, b = str(seg).partition("-"); a = int(a); b = int(b or a)
        if not 1 <= a <= b <= n: err.append(f"{name}: segment {seg} outside 1..{n}")
        for r in range(a, b + 1):
            if r in owner: err.append(f"residue {r} in both {owner[r]} and {name}")
            owner.setdefault(r, name)
print("\n".join(err) if err else f"OK: {len(c.get('intra_domains', {}))} domains, "
      f"{len(owner)}/{n} residues assigned, {n - len(owner)} in X")
sys.exit(1 if err else 0)
EOF
```

It also checks `n_residues` against the PDB, segment ranges, names, `class` and `nscale`. Report every
failure to the user; fixing a boundary is the user's decision (step 1.3).

**Domain naming rules** (topo: names are YAML keys; interfaces are formed as `<A>-<B>` for every
pair; `X` is reserved for unassigned residues):
1. Keep TED's own number (`TED01`, `TED02`, …) so every domain traces back to TED; list them by first
   residue (TED numbering is not always in sequence order).
2. Split a TED domain → `TED01a`, `TED01b`; merge → `TED01_02`; a domain not from TED → `D01`, `D02`, ….
3. Letters, digits and `_` only; never `-` (makes interface names ambiguous) and never `X`.
4. Names must be unique and domains must not overlap (topo does not check overlap).
5. Do not rename after step 2 has started: `domain_optimized.yaml`, logs and analysis use the names.
6. Every change goes into the revision log in the header.

Residues in no domain fall into topo's automatic `X` domain (nscale 1.0, **not calibrated**).
Record per protein: N, number of TED domains, coverage %, unassigned residues, and flags
`TEDxx:no_CATH_class`, `coverage<70%`, `no_TED_domain` in `domain_summary.tsv`.

**1.3 Revise (user).** For every flagged protein: set `class` where FIXME (from the structure / CATH
superfamily), and decide whether large uncovered regions (low-pLDDT termini, linkers, small
folded regions) get their own domain or stay in `X`. Follow the naming rules above, add a line to
the header's revision log, rerun the domain check (no residue in two domains) until it prints `OK`,
and only then mark `Domain = Done` in the progress table.
Do not start step 2 on an unrevised `FIXME`.

## 2. Optimization (nscale calibration)

Goal: per domain and per domain-domain interface, the smallest contact strength `nscale` at which
the native unit is stable at the production temperature.

**2.1 `opt/optimize.ini`**

```ini
pdb_file   = ../setup/<ACC>.pdb
domain_def = ../setup/domain.yaml   ; residues + class used; nscale optimized
; stride_output_file not set -> topo runs STRIDE once and reuses it
ref_t      = 310                  ; K, = quench temperature
dt         = 0.015                ; ps
md_steps   = 66_666_667           ; 1 us per trajectory
nstxout    = 5_000                ; 75 ps frames for Q scoring
nstlog     = 50_000
nstchk     = 500_000
device     = GPU
ntraj          = 10               ; trajectories per round (one 10-copy run)
q_threshold    = 0.6688           ; unit folded when Q_unit > threshold
frame_fraction = 0.98             ; stable when folded in >= 98% of frames
max_rounds     = 6
min_contacts   = 0
```

**2.2 Run.** `cd opt && sbatch job_opt.sh`, which runs `topo-optimize -f optimize.ini -o opt_out`, then copies
`opt_out/domain_optimized.yaml` to `../setup/` and writes `../setup/calibration_status.txt`
(`CONVERGED` if `# CONVERGED` is in `optimization.log`, else `FALLBACK`). One GPU, 14-day limit,
16 GB. Not resumable: if it dies, delete `opt_out/` and resubmit.

**2.3 How it behaves.** Native contacts: heavy atoms ≤ 4.5 Å, |i−j| > 3. Each round raises unstable
units one level on a class ladder (e.g. 1.1556, 1.4213, 1.6871, 1.9644, 2.5044) and reruns 10 × 1 µs.
Units not stable after `max_rounds` get the median fallback nscale (1.8611 with topo's default
ladders) and the run ends as `FALLBACK`. Read `optimization.log`: folded fraction per trajectory and round, per unit.

**2.4 FALLBACK handling.** Default: use the optimizer output as is (`setup/domain_optimized.yaml` =
`opt_out/domain_optimized.yaml`, unstable units at the median fallback), with no manual override.
Record per protein which units stayed unstable and their folded fraction per round; an unstable unit
(typically an interface with few contacts) lowers whole-protein Q later without being a misfold, so
keep the list for the analysis.
A manual override (e.g. raising a unit that improves at the top level to 2.5044) is the user's
decision. If made, apply the same rule to every FALLBACK protein of the study, never case by case,
leave `opt_out/` unchanged, and record the override in the progress table.

## 3. Quench (production)

**3.1 `quench/md.ini`**

```ini
pdb_file   = ../setup/<ACC>.pdb
domain_def = ../setup/domain_optimized.yaml
model      = topo
n_copies   = 100                  ; independent, non-interacting copies in one run
dt         = 0.015
md_steps   = 100_000_000          ; 1.5 us at 310 K
tcoupl     = yes
ref_t      = 310
tau_t      = 0.05                 ; ps^-1
anneal       = yes                ; unfold first:
t_high       = 600                ;   600 K
anneal_steps = 1_000_000          ;   15 ns
anneal_ramp  = jump               ;   then instantaneous jump to 310 K
pcoupl     = no
pbc        = no
output_dir = traj
outname    = traj
nstxout    = 5_000                ; 75 ps -> 20,000 frames per copy
nstlog     = 50_000
nstchk     = 500_000              ; checkpoint every 7.5 ns
restart    = no                   ; yes to continue a stopped run (production only)
minimize   = no
device     = GPU
```

**3.2 Run.** `cd quench && sbatch job_quench.sh` (only after `setup/domain_optimized.yaml` exists), which runs
`topo-mdrun -f md.ini` and then splits the combined production trajectory per copy:
`python -m topo.utils.multichain -f traj/traj.dcd -tp traj/traj.psf -o traj --outname traj`
→ `traj/traj_0.dcd … traj_99.dcd` (re-centred). The 600 K phase stays in `traj/traj_quench.dcd`.

**3.3 Done when** `traj/traj_99.dcd` exists, the job ended `COMPLETED 0:0` and every `traj_<i>.dcd` has
20,000 frames. Sync the protein folder back to permanent storage; keep stale logs of crashed attempts
renamed (`*.crashed_<date>`), not deleted.

## 4. Mirror-image check and exclusion

A Cα model barely distinguishes handedness, so some copies refold into the mirror topology. They
are excluded before any analysis.

**4.1 Run** topo's detector once per copy (CPU job, 16 cores, copies in parallel):

```bash
python -m topo.analysis.mirror -r setup/<ACC>.pdb -f quench/traj/traj_<i>.dcd \
    -p quench/traj/traj.psf -s quench/<ACC>_stride.dat \
    -o quench/traj/mirror/mirror_<i>.csv --summary-last-frames 133   # ~ last 10 ns
```

Use the STRIDE file topo already wrote (`setup/` or `quench/<ACC>_stride.dat`); do not rerun STRIDE
(it garbles output for long absolute paths).

**4.2 Criterion (binary).** A copy is a mirror, and is **excluded**, when topo's `TRAJECTORY MIRROR`
verdict holds: means over the last 133 frames satisfy **Q > 0.5 and K < 0.3 and RMSD ratio < 0.9**
(K = chirality agreement with native, RMSD ratio = RMSD to native / RMSD to mirror image). Every other
copy is kept; no partial category. Collect `quench/traj/mirror/verdicts.tsv`
(`replica, Q_tail, K_tail, RMSD_ratio_tail, mirror_frames_tail, TRAJECTORY_MIRROR`).

**4.3 Report.** Mirrors per protein (n / 100, indices); proteins with fewer than 7 chirality
windows (K too coarse: "low resolution"); mirror rate vs chain length and vs study group. A mirror
rate that differs between groups changes the retained sample unevenly and must be reported.

## 5. Order parameters: Q and G

**5.1 Inputs** (`analysis/gq_inputs/`, never in `setup/`):
- `<ACC>_ca.cor`: native Cα coordinates, CHARMM CARD EXT (ParmEd); atom order must match `traj.psf`.
- `<ACC>_ss.dat`: STRIDE helix/strand elements ≥ 4 residues, lines `<name> <start> <end>`, 1-based.

**5.2 Run GQ.py** for every **non-mirror** copy (never on a protein without `verdicts.tsv`), CPU array,
10 copies per task, idempotent (skip when `.Q`, `.G`, `.EntInfo.pkl` exist):

```bash
python GQ.py --outpath quench/traj/OP --outname traj_<i> \
    --psf quench/traj/traj.psf --cor analysis/gq_inputs/<ACC>_ca.cor \
    --sec_elements analysis/gq_inputs/<ACC>_ss.dat --aa setup/<ACC>.pdb \
    --dcd quench/traj/traj_<i>.dcd --stride 1 --topoly False -t 8
```

- **Q**: fraction of native contacts. Native contact = heavy-atom contact (≤ 4.5 Å) in the all-atom
  model between residues in secondary-structure elements, |i−j| ≥ 4; formed in a frame when the Cα
  distance ≤ 1.2 × native.
- **G**: fraction of native contacts whose Gaussian linking number with the N- or C-terminal
  threading segment changed relative to native (loss / gain / chirality switch), i.e. change in
  entanglement. Values are k / N_native. `EntInfo.pkl` keeps the per-contact detail (which mechanism):
  large, ~0.1 GB per residue per 50 copies; check storage first.
- Outputs `OP/Q/traj_<i>.Q`, `OP/G/traj_<i>.G`, `OP/G/traj_<i>.EntInfo.pkl`. The `Time(ns)` column is
  wrong (placeholder DCD timestep): use `Frame`, time = Frame × 0.075 ns.

**5.3 Checks.** GQ on the native structure gives Q = 1, G = 0. Unfolding check on
`traj_quench.dcd`: Q near 0 and Rg plateaued before the jump (else refolding is biased). Triage
per protein: never collapsed (Rg/Rg_native > 1.3, force-field strength problem) vs collapsed but
not native (candidate misfolding). For FALLBACK proteins also compute per-domain / per-interface Q
(`topo.analysis.native_contacts`).

**5.4 Combine.** `analysis/QG.npy`, shape `(n_retained, 20000, 2)` = `[Q, G]` per frame, replica list in
`QG_info.json`; free energies F = −ln P (kT): F(Q) on 75 bins over [0, 1], F(G) on its discrete
levels, 2D F(Q, G) → `QG_free_energy.png`.

## 6. MSM and misfolding propensity

Keep one reference MSM notebook (or script) for the study; copy it into each protein's `analysis/`
and execute it there (never replace an executed copy unless the user asks). Per-protein changes are made in that copy and logged. Procedure:

1. Features (Q, G), StandardScaler. k-means, **400 microstates**, fixed seed (Q only if G is never
   sampled).
2. Count matrix at lag 1 frame; split into connected sets. For each set: maximum-likelihood MSM +
   PCCA+ (used as a state decomposition only, no kinetics claimed). Keep every set (no merging).
3. Number of macrostates, automatic: scan n = 1..10 on the largest set (1..2 on others), reject n that
   leaves a macrostate without microstates, use the **largest** accepted n. Record the scan figure.
   A manual n in the protein's copy overrides the scan.
4. Native state: among macrostates whose core microstate has Q > 0.80, take up to the two with the
   highest Q and pick the smaller G; if none has Q > 0.80, the highest-Q macrostate.
5. **Misfolding propensity** = 1 − fraction of frames in the native macrostate over the **last 200 ns**
   (last 2,666 frames) of all retained copies; 95% CI by bootstrap over whole trajectories (10,000).
6. Outputs: `msm_results/` (npz, model pickles), `QG_MSM*.png/pdf`, one row per protein in
   `analysis_summary/MSM_auto_summary.csv` (sets, macrostates, native core Q/G, native and misfolded
   fraction + CI).

**Checks.** Propensity recomputed from the saved discrete trajectories equals the table; report
sensitivity to the macrostate count and the k-means seed; look at proteins where n hits the ceiling.

**Group comparison** (if the study has groups): one protein = one observation. Use paired tests when
proteins are matched (Wilcoxon signed-rank, Holm correction across comparisons; median paired
difference with bootstrap CI); unpaired Mann-Whitney / Brunner-Munzel only as description. If
proteins are matched in several ways, test each matching separately; do not pool them.

## 7. Limitations to state in any report

The quench is a non-equilibrium relaxation: F(Q), F(G) are apparent free energies and MSM
populations are a state decomposition, not equilibrium values or kinetics. Zero misfolding means
none was sampled in 1.5 µs × retained copies. The mirror screen removes only topo-flagged copies.

## 8. Known pitfalls

- Job scripts: `source conda.sh; conda activate …` **before** `set -u` (activate hooks read unset
  `$PYTHONPATH`); add STRIDE to `PATH` and fail early if `which stride` fails; `cd $SLURM_SUBMIT_DIR`.
- OpenMM in the simulation env must be a CUDA build supported by the GPU nodes' driver.
- Optimization is not restartable; quench restarts with `restart = yes` (production phase only).
- STRIDE output breaks on long absolute paths: reuse topo's cached `<ACC>_stride.dat`.
- Domain ranges outside 1..N, or a PDB not numbered 1..N, must stop the setup, not be patched.
- Storage: trajectories ~ GBs per protein; `EntInfo.pkl` can reach TBs for 100+ proteins.
- Scratch is purged: sync finished proteins back and keep the permanent copy authoritative.
