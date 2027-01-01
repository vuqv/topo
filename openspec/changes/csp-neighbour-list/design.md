---
title: "Design: neighbour list for topo-csp"
project: chaperna
tags: [project/chaperna, openspec, topo, csp, performance, design]
date: 2026-12-31
---

# Design

> **Status: implemented on 2026-12-31, approved by Quyen and merged into `dev` on 2027-01-01, not into `main`.** Branch `feat/csp-neighbour-list`, from `dev` (`cf71a6a`).

> **Canonical copy** in the TOPO repo, `openspec/changes/csp-neighbour-list/`. The copy in the chaperna vault has the same text.

> **Update, 2027-01-02, approved by Quyen and merged into `dev`: the list kept the ribosome beads in a bad order.** Branch `fix/csp-list-bead-order`. The list is now 1.3 to 2.5 times faster and the switch is at **600** instead of 800. See "Order of the ribosome beads". Speeds and days in the other sections were measured before this.

## In short

- **Now:** TOPO gives OpenMM two sets of beads and asks for all pairs between them. The work grows with chain length.
- **Proposed:** OpenMM finds the pairs that are close to each other, by itself. The work hardly depends on chain length.
- **Same physics:** identical energies in double precision (difference 3 × 10⁻¹¹ kJ/mol).
- **Worth it above about 600 mobile beads** (800 before the correction of 2027-01-02). Below that the present method is faster and stays.

## Order of the ribosome beads (2027-01-02)

**Finding.** OpenMM computes pairs in blocks of 32 consecutive beads, which is fast when the beads of a block are close together. On a GPU it reorders beads to keep the blocks compact, but it may only swap identical molecules. Each fixed bead is a molecule of its own, and the ribosome has 23 kinds of bead. Each kind is reordered by itself, so the blocks become spread out.

**Correction.** `append_ribosome` adds bonds of zero energy between consecutive ribosome beads, with `list` only. The ribosome is then one molecule, and OpenMM keeps the order of the file. Energies and forces do not change.

Speed of JMJD3 without RNA on a T4, in steps/s; before the correction from `topo-csp` runs, after it from `order_test.py`:

| Ribosome | Beads | Residues | `groups` | `list` before | `list` after | Switch before | Switch after |
|---|---:|---:|---:|---:|---:|---:|---:|
| Truncated 60S | 5,795 | 1,682 | 3,300 | 6,200 | 8,100 | 810 | 530 |
| Whole 60S | 21,236 | 1,682 | 1,200 | 1,200 | 3,100 | 1,620 | 590 |
| Whole 80S | 32,074 | 1,682 | 850 | 1,100 | 2,200 | 1,310 | 590 |

- **Tests that point to the order:** sorting the beads in space without the bonds does not help, and a random order is the slowest.
- **One switch for all three:** the cost of `groups` grows with mobile times fixed beads and that of `list` with fixed beads, so the number of fixed beads nearly cancels.
- **Real `topo-csp` runs** (commit `8e14ac0`, T4, 64–133 s timed for each length): 9,080 and 7,920 steps/s on the truncated 60S at 600 and 1,682 residues, 3,200 and 3,010 on the whole 60S, 2,270 and 2,140 on the whole 80S.
- **Across the switch** (JMJD3 598 → 602, `auto`): `groups` to 599, `list` from 600, no stability warning. Killed during residue 601 and resumed.
- **Length of a timing run:** 15,000 timed steps give the same speed as 95,000–195,000 within 2%. The first 5,000 steps and the setup are not counted.
- **Not tested yet:** systems with RNA, other GPU models, and continuing a release checkpoint of an older `list` run.

## Be aware: 600 is not universal

The switch at 600 mobile beads was measured on **one GPU model, the T4**. A wrong value costs speed only; forces and energies are the same with both methods.

| What changes | Effect on the switch | Evidence |
|---|---|---|
| Protein or conformation | small | before the correction: about 800 for JMJD3 on a006 conformations; about 700 for P28566 with RNA, extended start |
| Ribosome size | small | 530 with the truncated 60S (5,795 beads), 590 with the whole 60S (21,236) and the whole 80S (32,074) |
| GPU model | **not known** | only the T4 was tested |
| Other organisms | expected small | their truncated files are of similar size or somewhat smaller; not tested |

- **Why ribosome size matters little:** it slows both methods. With 5.5 times more beads, `groups` became 4.4 times slower and `list` 5.9 times (1,500 mobile beads).
- **With RNA** its beads count as mobile, three for each nucleotide in `tis`.

**Run the benchmark first for each big project** (Quyen, 2026-12-31), and again for a new GPU model or ribosome file:

1. Take the `csp.ini` of the project. Choose three or four lengths, for example 400, 600, 800 and the full length.
2. For each length L, set `L0 = L`, `L_max = L + 2` (at the full length, start two residues earlier) and `ejection_steps = 0`. Make one run with `nonbonded_method = groups` and one with `list`, on the GPU of the production runs, with nothing else on it.
3. Compare the steps/s of stage 3, printed for every length (steps divided by seconds).
4. Keep `auto` if the methods cross near 600. Otherwise set the faster one with `nonbonded_method`.
5. Record GPU, ribosome file, lengths and speeds in the notes of the project.

- Six such runs of JMJD3 (V8) took about 15 minutes on a T4.
- Starting at L > 1 needs the cold-start file of the ribosome (`<ribosome stem>_coldstart.pdb`).
- The number is `LIST_MIN_MOBILE` in `topo/csp/ribosome.py`, with a comment that says how it was measured and that other projects should consider optimizing it. A key for it in `csp.ini` is not planned now.

## How it works now

The system has L mobile beads (the protein) and M fixed ones (the ribosome, 5,795 for the truncated human 60S). Two forces act on pairs of beads:

| Force | What it does | Reach |
|---|---|---|
| Ashbaugh–Hatch | excluded volume, and attraction in disordered regions | 2 nm; with the ribosome only at contact |
| Yukawa | screened charges | 2 nm |

`append_ribosome` adds two **interaction groups** to each force:

```python
force.addInteractionGroup(nascent_idx, nascent_idx)   # protein with protein
force.addInteractionGroup(nascent_idx, ribo_idx)      # protein with ribosome
```

- **Good:** ribosome–ribosome pairs are never computed. The ribosome is rigid, so they have no effect.
- **Bad:** the measured cost grows with the number of mobile beads times the number of ribosome beads.

## How it would work

Without groups, OpenMM uses its **neighbour list**: for each bead it keeps a list of the beads nearby, renews the list when beads have moved, and computes only those pairs.

- **Good:** a longer protein adds only its own neighbours.
- **Bad:** ribosome–ribosome pairs within 2 nm are computed too. This is a fixed cost, about the same at every length, and the reason why short chains are slower with the list.

These extra pairs must not change anything. That needs three points:

| Extra pairs | What would happen | Correction |
|---|---|---|
| Forces between fixed beads | nothing: fixed beads have no mass and do not move | none needed |
| Excluded volume between fixed beads | a constant is added to the energy | ε = 0 for these pairs |
| Charges between fixed beads | a constant is added, 5,460 kJ/mol for the truncated 60S | subtract the constant |

## Measurements

**JMJD3 on the truncated 60S**, no RNA, starting from the conformations of the a006 translations (`r001`, `r004`); T4, 15 fs, harmonic bonds, code of `dev`, 60,000 steps each (`real.py`):

| Residues | Groups (steps/s) | List (steps/s) | List / groups |
|---:|---:|---:|---:|
| 60 | 21,300 | 7,000 | 0.3 |
| 200 | 13,300 | 6,700–6,900 | 0.5 |
| 400 | 11,200 | 6,600 | 0.6 |
| 600 | 8,000 | 6,400 | 0.8 |
| 700 | 7,400 | 6,600 | 0.9 |
| **800** | **6,600** | **6,500** | **1.0** |
| 900 | 5,600 | 6,300 | 1.1 |
| 1,000 | 5,200 | 6,400 | 1.2 |
| 1,200 | 4,300 | 6,200 | 1.4 |
| 1,400 | 3,900 | 6,100 | 1.6 |
| 1,682 | 3,100–3,300 | 5,800–6,000 | 1.9 |

**Same energies and forces** (15 conformations, with the corrections above):

| Precision | Energy difference | Largest force difference |
|---|---|---|
| Double (Reference platform, 200 residues) | 3 × 10⁻¹¹ kJ/mol | 5 × 10⁻¹³ kJ/mol/nm |
| Mixed (T4) | 0.0004 kJ/mol | 0.001 of about 1,000 kJ/mol/nm |

**Days for one JMJD3 translation** at the production schedule on a T4, from the speeds in the first table:

| Start | Groups (now) | With the switch at 800 | Saved |
|---|---:|---:|---:|
| Residue 1 | 8.8 | 6.9 | 1.9 (22%) |
| Residue 900 | 5.7 | 3.8 | 1.9 (33%) |

- [[computational/a006_synthesis_no_utr/a006_synthesis_no_utr#Rigid and harmonic bonds (2026-12-30)|a006]] gives 10 and 6 days for the present method. Those come from real runs on `main`, with output; the numbers here are short timings on `dev`. The days saved are the result, not the absolute values.
- Building and minimizing at each length are in neither.

**Other systems** (P28566 with TIS RNA, extended start; `switch.py`): with the truncated 60S both methods are equal near 700 mobile beads, and with the whole 80S (32,074 beads) near 1,100. With the whole 80S the list runs at about 1,000–1,200 steps/s at any length.

## Decisions

Approved by Quyen, 2027-01-01.

**D1. Where.** Only in `append_ribosome`, the one place that adds the two groups. With `list` it does not add them.

**D2. Excluded volume between fixed beads is zero.** The pair table gets ε = 0 for two beads of kind `ribosome`, for this system only. The table of kinds in `beads.py`, which holds the approved rules, does not change.

**D3. The constant charge energy is subtracted inside the system.** It is computed once when the ribosome is loaded (31,845 charged pairs, 0.01 s) and added as a constant force term, `−E₀`, in the energy group of the Yukawa force.

- The log, the Yukawa column and the stability check then see the right energy without any change to them. The stability check compares the total energy with a limit of 10⁹ kJ/mol.
- The alternative, a correction in the log only, would leave the total energy wrong everywhere else.

**D4. When.** `nonbonded_method` in `csp.ini`:

| Value | Meaning |
|---|---|
| `auto` (default) | `list` from 600 mobile beads, otherwise `groups` |
| `groups` | always as now |
| `list` | always the neighbour list |

- Mobile beads are protein plus RNA. The choice is made at the start of each length. TOPO builds a new system there anyway, so the change costs no extra time and the coordinates continue as usual.
- **Example, 2,000 residues without RNA:** residues 1–599 with `groups`, 600–2,000 and the release with `list`.
- **With RNA** the message counts too (three beads for each nucleotide in `tis`), so a long message gives `list` from the start. The count falls as the message is read; a short system can therefore go back to `groups`.
- One fixed number, not a timing at the start: the same input then always gives the same choice.

**D5. Flexible L24 loop: always `groups`.** This option frees a loop of one ribosomal protein and adds groups of its own, with rules that a plain list cannot express. `list` together with the loop stops with a message.

**D6. The method is recorded** in `traj_runinfo.log` for each stage, and in the resume data. A restart from a checkpoint of the release phase uses the method of the original run, because an OpenMM checkpoint only fits the same system.

## What to expect in the results

- **Not identical trajectories.** Rounding differs, so two runs with the same seed separate after a while, as they do between two GPU models. Averages and rates stay the same.
- **No change to the model,** so `nscale` and all calibrations stay valid.

## Considered and not proposed

- **Exclude all ribosome–ribosome pairs:** 16.8 million exclusions for the truncated 60S and 514 million for the 80S.
- **Fewer ribosome beads:** a separate question, D4 of [[openspec/changes/csp-mobile-rna/design|csp-mobile-rna]].
- **The same change on `main`:** several forces with their own groups; a larger change to code that is about to be replaced.

## Validation

| | Test | Pass |
|---|---|---|
| V1 | Energies and forces, `list` against `groups`: folded, disordered and mixed chain, protein with RNA | double precision: energy within 10⁻⁶ kJ/mol, forces within 10⁻⁶ kJ/mol/nm |
| V2 | `groups`, before and after the change | identical |
| V3 | Constant E₀ against OpenMM's own energy of the ribosome alone | within 10⁻⁶ kJ/mol |
| V4 | CPU platform, `list` | runs, same energies as V1 |
| V5 | L24 loop | `auto` uses `groups`; `list` stops with a message |
| V6 | Synthesis across the switch, JMJD3 795 → 805 | no jump in energy, no smaller time step; a resume continues |
| V7 | Release phase, stop and restart from the checkpoint | continues with the same method |
| V8 | Speed in a real synthesis at 900, 1,200 and 1,682 residues, with output | within 10% of the table above |
| V9 | Several copies of a short synthesis with each method (P0CX28) | Q and Rg agree within the noise |

### Results (2026-12-31)

Commit `066a64a`; T4 of the interactive sessions. The test suite passes (474 tests, 16 of them new).

| | Result |
|---|---|
| V1 | Pass: folded, mixed and disordered chain, protein with RNA |
| V2 | Pass: the tests against stored energies of the earlier version are unchanged |
| V3 | Pass |
| V4 | Pass, within single precision |
| V5 | Pass |
| V6 | Pass: JMJD3 795 → 805 with `auto`. `groups` to 799, `list` from 800. No smaller time step. Killed during residue 801 and resumed |
| V7 | Pass: release restarted from the checkpoint with `nonbonded_method = groups` in the file; it kept the recorded `list` |
| V8 | Pass, table below |
| V9 | Pass, but a weak test (below): six copies of P0CX28 with each method agree in Q and Rg |

Speed inside a real `topo-csp` run of JMJD3, 10× schedule, stage 3 of three residues, with output:

| Residues | `groups` (steps/s) | `list` (steps/s) | Ratio |
|---|---:|---:|---:|
| 900–902 | 5,730 | 6,330 | 1.1 |
| 1,200–1,202 | 4,400 | 6,240 | 1.4 |
| 1,680–1,682 | 3,280 | 6,120 | 1.9 |

V9, mean ± standard error of six copies, last 15 ns of a 30 ns release (`v9.py`):

| | `groups` | `list` | Difference |
|---|---:|---:|---:|
| Q | 0.327 ± 0.005 | 0.333 ± 0.006 | 0.006 ± 0.008 |
| Rg (nm) | 2.79 ± 0.10 | 2.90 ± 0.13 | 0.11 ± 0.16 |

- No run needed a smaller time step.
- **Limit:** with the 50 times faster schedule the protein is still mostly unfolded, so V9 does not test folding. That both methods give the same physics rests on V1.

**Size of the change:** about 130 lines added in `topo/`, of which about half are comments and docstrings; the estimate was 30–50.

## Accepted cost: ribosome–ribosome pairs

- `list` also computes pairs of two fixed ribosome beads within 2 nm: about 0.1 ms per step with the truncated 60S, more than half of the step at 1,682 residues, and most of the step (about 0.9 ms) with the whole 80S. This work is wasted and accepted in this change (Quyen, 2027-01-01).

## Risks

- **Other GPUs.** The switch at 600 was measured on a T4 only. See "Be aware: 600 is not universal"; the results do not depend on it.
- **Two ways to compute the same energy.** Both must be kept correct. V1 stays in the test suite.

## Questions for Quyen

1. **a006:** stay on `main` until its runs are complete? Suggested: yes. Quyen decides later (2026-12-31).

## Answered (Quyen, 2026-12-31)

- **Order:** this comes before the mobile RNA, on its own branch.
- **Benchmark:** each big project runs it first.
- **Switch (2027-01-01; 600 since 2027-01-02):** 800 residues of the nascent chain is the default with a ribosome; a shorter chain uses `groups` only.
