---
title: "Design: one nonbonded force and a bead registry"
project: chaperna
tags: [project/chaperna, openspec, topo, force-field, design]
date: 2026-12-31
---

# Design

> **Status: approved by Quyen and implemented on 2026-12-31; validation passed; merged into `dev` on 2026-12-31 (`68280e3`), not into `main`.** The last version before it has the tag `pre-unified-nonbonded` (`6173292`).

> **Canonical copy** in the TOPO repo, `openspec/changes/unified-nonbonded/`. The copy in the chaperna vault has the same text. The scripts and output behind the numbers are in `evidence/` of the TOPO copy.

## Energy

$$U = \sum_{\text{native}} U_{12\text{-}10\text{-}6} + \sum_{\text{other pairs}} U_{AH} + \sum_{\text{charged}} U_{Yukawa}$$

With $L(r) = (R/r)^{12} - 2(R/r)^6$ and $R = R_i + R_j$ (each an Rmin/2):

- $r \le R$: $U_{AH} = \varepsilon [L(r) + 1 - \lambda]$
- $r > R$: $U_{AH} = \lambda \varepsilon L(r)$

This is the AH form already in TOPO.

## Decisions

**D1. Native contacts replace AH (Quyen, 2026-12-30).** Two residues in contact in the input structure interact through the 12-10-6 with parameters from the structure. The pair is excluded from AH. If AH were added on top, its core would push against native contacts shorter than R.

**D2. The native term is a bond list that also carries the charge.**

- OpenMM's CPU platform needs the same exclusions in every `CustomNonbondedForce`, so a native pair leaves Yukawa too.
- A second bond force therefore gives native contacts between charged residues their Yukawa energy, and the log reports it with the other Yukawa energy. The folded domain of JMJD3 has 46 native pairs in which both residues are charged.
- Both use the same switch (1.8 to 2.0 nm) as the nonbonded forces, so that the native energy equals the present one.

**D3. Radii are not rescaled (Quyen, 2026-12-31); two ε values.** The present soft core (12-10-6, ε = 0.000132) and AH with ε = 0.2 differ in size at the same R, so ε has to carry the difference:

| Core | U = 0.1 kT | U = 1 kT | U = 10 kT |
|---|---|---|---|
| 12-10-6, ε = 0.000132 (now) | 0.687 R | 0.584 R | 0.491 R |
| **AH, λ = 0, ε = 0.00092** | 0.693 R | 0.580 R | 0.481 R |
| AH, λ = 0, ε = 0.2 | 0.930 R | 0.846 R | 0.733 R |

- ε = 0.00092 kcal/mol (0.00387 kJ/mol) gives the same second virial coefficient, that is, the same excluded volume of a pair.
- The number 0.000132 cannot be used in AH: the r⁻¹² term has a prefactor of 13 in the 12-10-6 and 1 in AH, so the bead would be too small (0.50 R).

| Pair | ε (kcal/mol) | λ |
|---|---|---|
| IDR–IDR, IDR–folded | 0.2 | IDR model |
| RNA–RNA, RNA–IDR, RNA–folded | 0.2 | RNA model |
| folded–folded, non-native | 0.00092 | 0 |
| ribosome–any mobile bead | 0.00092 | 0 |

**D4. Alternatives not taken.** Repulsive energy of all folded non-native pairs in the native structure of the JMJD3 folded domain (485 folded residues, native energy −1378 kcal/mol):

| Radii of folded residues | ε | Total (kcal/mol) | Largest pair |
|---|---|---|---|
| **structure-derived, as now** | **0.00092** | **0.19** (0.14 with the present 12-10-6) | 0.001 |
| structure-derived, as now | 0.2 | 40.5 (467 pairs) | 0.20 |
| transferable, from the table | 0.2 | 108.7 (111 pairs) | 34.4 |

- **One ε = 0.2 with the present radii:** strains the native state. It also brings the ribosome phosphates about 2.6 Å further into the tunnel (contact with an average IDR residue 5.7 → 8.2 Å), because these radii belong to a soft core.
- **The same option in simulation (Quyen asked for the test, 2026-12-31):** 1AKE and P28566 with ε = 0.2 for folded pairs, present radii and the `nscale` of the present model. Scratch copy of the code, not on the branch. It changes the protein:

| 1AKE, 20 copies × 0.5 µs | Present | Choice 1 | ε = 0.2 | ε = 0.2 minus present |
|---|---|---|---|---|
| Q of domain A, 300 K | 0.915 | 0.916 | 0.915 | −0.001 [−0.002, 0.000] |
| Q of domain B, 300 K | 0.479 | 0.478 | 0.339 | −0.139 [−0.145, −0.134] |
| Q of domain B, 320 K | 0.391 | 0.390 | 0.289 | −0.103 [−0.105, −0.100] |
| Copies in which domain A unfolds, 340 K | 7 of 20 | 6 of 20 | 13 of 20 | |
| Copies in which domain A refolds after the quench | 20 of 20 | 20 of 20 | 2 of 20 | |

  Domain B is outside the limit of 0.02 at every temperature, so `nscale` would have to be calibrated again. The loss of refolding within 0.5 µs is the larger problem, and a new `nscale` may not repair it. The reason was not studied; larger cores that slow the rearrangement of a compact chain are a possible one. P28566, simulated from the native state only, changes little (Q of the whole protein 0.958 → 0.961).
- **One ε = 0.2 with radii × 0.709:** no strain, but not wanted (Quyen, 2026-12-31).
- **Transferable radii for folded residues:** the native structure is not a minimum.

**D5. One force, with parameters by kind of bead (Quyen, 2026-12-31).** Each particle has a type (its name) and a kind. The AH expression is written once and reads ε and λ from this table:

```yaml
default:          {epsilon: 0.2,     lambda: 0}       # kcal/mol
[idr, idr]:       {epsilon: 0.2,     lambda: model}
[idr, folded]:    {epsilon: 0.2,     lambda: model}
[rna, rna]:       {epsilon: 0.2,     lambda: model}
[rna, idr]:       {epsilon: 0.2,     lambda: model}
[rna, folded]:    {epsilon: 0.2,     lambda: model}
[folded, folded]: {epsilon: 0.00092, lambda: 0}
[ribosome, any]:  {epsilon: 0.00092, lambda: 0}
```

- `model` means the λ table of the chosen IDR or RNA model, by residue and bead name.
- R = R_i + R_j. An explicit entry for two bead names overrides R, ε or λ, for example 3.2 Å for `tis` base–base.
- *Alternative:* one force object for each group of pairs, restricted with OpenMM interaction groups. These groups take no parameters, so each group needs its own force, and a pair that is in two groups is counted twice without an error (tested with OpenMM 8.6). It gives separate energies for each group. Its speed is compared in V4.
- The build log prints the values for every pair of types and kinds present and marks the defaults.

**D6. Bead names.** Different parameters need different names. The same bead in a different role keeps its name and gets a different kind.

*Protein (Quyen, 2026-12-31):* one name for each residue, `ALA` and so on. The kind is `folded` or `idr` from the domain file, or `ribosome` for ribosomal proteins. Folded residues carry their own radius from the structure; the others use the table.

*RNA (Quyen, 2026-12-31):* a system has one RNA model, chosen with `rna_model`; two RNA models never occur together. Only the beads of the chosen model are loaded, and they keep their short names. The ribosome beads are the only ones that can be present beside them, so only these get new names.

| Beads | Names | Rmin/2 (Å) | Kind |
|---|---|---|---|
| RNA, `tis` | `P`, `S`, `A`, `C`, `G`, `U`, `PT` | 1.89, 2.61, 2.52, 2.43, 2.70, 2.43, 1.89 | `rna` |
| **or** RNA, `calvados2` | `P`, `B` | 3.90, 3.50 | `rna` |
| **or** RNA, `hps_urry` | `A`, `C`, `G`, `U` | 4.74, 4.61, 4.78, 4.59 | `rna` |
| ribosome RNA (O'Brien) | `RIBO_P`, `RIBO_R`, `RIBO_BR` (now `P`, `R`, `BR`) | 6.45, 5.23, 5.34 | `ribosome` |

- The ribosome names are internal. Ribosome PDB files keep `P`, `R` and `BR`, and TOPO maps them when it reads the file.
- Mass, charge and Rmin/2 belong to the name. Fixed or mobile belongs to the molecule.

**D7. The present TOPO is the reference.** Because the radii and core sizes are kept, the new code must agree with the present one. A difference points to an error in the code.

**D8. Three levels of extension.**

1. **New bead:** a YAML file with mass, charge and Rmin/2, and optional pair entries. No code.
2. **New molecule:** a template with beads, bonds, angles and excluded pairs. No code if these terms are harmonic. *Not part of this change;* the registry is designed so that it can be added.
3. **New interaction form:** one class. It lists the pairs it owns, and TOPO removes them from AH, as in D1.

```yaml
beads:
  X: {mass: 95.0, charge: -1.0, Rmin_2: 0.35, kind: other}   # Da, e, nm
pairs:
  X-LYS: {lambda: 0.30}
  X-Y:   {Rmin: 0.32}                           # nm
```

**D9. Force count.** Off the ribosome: one AH, one native, one Yukawa. On the ribosome the same three. The interaction groups that now split pairs between forces are no longer needed; the only ones left keep ribosome–ribosome pairs out. They must not overlap (D5).

## Risks

- **`nscale` was calibrated with the present model.** The folded core is matched, but not identical. Checked in validation.
- **RNA with the ribosome is new:** there is no present value to match. With the soft core, a `tis` phosphate meets a ribosome phosphate at about 4.8 Å (U = kT).
- **λ values of different models are not meant to be mixed.** The registry allows it; it is the user's task to validate such a pair. The present pairing rule of IDR and RNA models stays.
- **Speed:** measured in V4; not slower in any system tested so far.
- **Large beads:** if R exceeds the 2 nm cutoff the build stops.

## Validation plan

Simulations run on Roar from the branch worktree, never in `topo-prod`.

| Stage | Test | Passes when |
|---|---|---|
| V1 | Energies and forces against the present code, same coordinates: IDR alone, each RNA model, IDR + RNA, native term, charges | equal within numerical precision |
| V2 | Energies against the present code: folded protein, mixed protein, ribosome | native, IDR and charge terms equal; soft pairs differ only by the difference between the two curves (evidence) |
| V3 | One and several copies, periodic box, restart, CPU and GPU | same energies |
| V4 | Speed: folded, mixed, RNA and ribosome systems; one force against one for each group | reported |
| V5 | 1AKE, the two-domain protein of tutorial A2 (Quyen, 2026-12-31): Q of each domain and of the interface at 300, 320, 340 and 360 K, 20 copies × 0.5 µs, present and new model, same `nscale` | to be set by Quyen |
| V6 | Only if V5 fails: find the cause; `topo-optimize` if the model itself is the cause | cause recorded |
| V7 | Quench of 1AKE from 600 to 300 K, 20 copies × 0.5 µs: refolding, present against new | reported |
| V8 | Mixed protein (tutorial A7): IDR–folded contacts, present against new | reported |
| V9 | Synthesis on the ribosome: short runs of a folded and a disordered chain, then P0CX28 at full length, present against new | chain passes the tunnel; no instability at 15 fs |
| V10 | RNA (Quyen, 2026-12-31): each of the three models alone (30 nt, 50 copies × 0.3 µs) and with P0CX28, residues 1–20 disordered (20 copies × 0.3 µs, 15 nm box), present against new | differences within the noise |

IDR benchmark: no new simulation is needed, because V1 shows that the energies are identical.

## Results so far (2026-12-31)

| Stage | Result |
|---|---|
| V1 | Passed. Bonded, stacking, Yukawa and IDR/RNA energies and forces of 12 systems equal the previous version (relative difference below 1e-7, double precision) |
| V2 | Passed. The only difference is the soft core, and it equals the difference between the two curves, summed over the pairs of each conformation. Since the review, the forces on every bead are compared as well |
| V3 | Passed: copies, periodic box, restart, and the Reference, CPU and GPU platforms |
| V4 | Tesla T4, ns/day, old → new: 1AKE 40,500 → 41,100; 20 copies of 1AKE 20,000 → 19,800; mixed protein, 10 copies, 16,000 → 18,600; protein with 60 nt RNA, 10 copies, 17,700 → 22,300. With ribosome beads and 60 residues, steps/s: folded chain 17,500 → 22,000; mixed chain 16,600 → 22,100 |
| V9 | P0CX28 with ribosome beads: residues 1–40 folded, 1–12 with the flexible L24 loop, and 1–12 fully disordered; with the cylinder: residues 1–12. All finished at 15 fs without a restart at a smaller time step. These are short tests; the full-length synthesis is below |
| V5 | 1AKE: no difference found, see the table below |
| V7 | Quench of 1AKE: all 20 copies refold in both versions; mean time 40.9 ns (old) and 41.6 ns (new), difference 0.7 ns [−13, +15] |
| V8 | P28566, 10 copies × 0.3 µs: Q 0.958 in both; IDR residues touching the fold 5.73 and 5.70, difference −0.04 [−0.19, +0.11] |
| V9, full length | Ten syntheses of P0CX28 for each version, all finished without a smaller time step. Q at the start of the release 0.334 (old) and 0.328 (new), difference −0.007 [−0.025, +0.011]; Q in the last 20% of the release 0.389 and 0.391, difference +0.002 [−0.067, +0.082]. One chain of ten passes Q = 0.5 in each version, and none reaches 0.8, so folding after release is not tested |
| V10 | RNA alone: Rg and end-to-end distance agree for all three models (differences below 0.3%). With protein: agreement for `calvados2` and `hps_urry`. For `tis`, seed 1 gave 0.50 more residues in contact with the new version (p = 0.003 among 24 comparisons). Three new seeds, 60 copies for each version, do not repeat it: 19.28 and 19.33, difference +0.05 [−0.13, +0.22] |

Test suite: 428 passed.

**1AKE, mean Q over the last 80% of each run (20 copies × 0.5 µs).** Differences are new − old, with 95% bootstrap intervals over copies.

| Temperature | Q of domain A, old → new | Difference | Q of domain B, old → new | Difference | Q of the interface, difference |
|---|---|---|---|---|---|
| 300 K | 0.915 → 0.916 | +0.000 [−0.001, +0.001] | 0.479 → 0.478 | −0.001 [−0.007, +0.005] | −0.002 [−0.006, +0.001] |
| 320 K | 0.862 → 0.862 | 0.000 [−0.003, +0.003] | 0.391 → 0.390 | −0.001 [−0.004, +0.002] | −0.001 [−0.004, +0.002] |
| 340 K | 0.638 → 0.647 | +0.009 [−0.12, +0.14] | 0.293 → 0.295 | +0.002 [−0.02, +0.03] | +0.003 [−0.03, +0.03] |
| 360 K | 0.160 → 0.160 | +0.001 [0.000, +0.001] | 0.167 → 0.166 | −0.001 [−0.003, +0.001] | −0.001 [−0.003, 0.000] |

- At 340 K domain A unfolds during the run in 7 of 20 copies (old) and 6 of 20 (new), so the interval is wide. This temperature does not test a difference of 0.02.
- Domain B has a low Q in both versions with the `nscale` of the tutorial. This is not an effect of the redesign.
- All runs used flexible bonds. Scripts and output: `/scratch/qzv5006/topo_unified/` on Roar.

## Changes made during implementation

- **A native contact scaled to zero** (`nscale: 0`) had no interaction at all in the previous version, so the two beads could overlap. It now has excluded volume.
- **`nascent_ev_radii = per_aa` is removed.** It gave a nascent bead one radius for the chain and another for the ribosome, and one force has one radius for each bead.
- **Free single beads** can be placed from Python (`extra_beads`), because a bead type is of no use without a way to place it. There is no control-file key for this yet.
- **The A-site and P-site points** of synthesis are still found with the old 12-10-6, so that they do not move. This is a placement step, not part of the dynamics.
- **The flexible L24 loop** still has no electrostatics with the rest of the ribosome, as before.
- **The report of pair parameters** is written by `topo-mdrun`, not by `topo-csp`.

## Question for Quyen

None.

## Answered (Quyen, 2026-12-31)

- Radii are not rescaled.
- **Limit for V5:** mean Q within 0.02 of the present model for each domain is enough to keep `nscale`. 1AKE passes at 300, 320 and 360 K; at 340 K the interval is too wide to test it.
- One AH force with parameters by kind of bead, not one force for each group.
- One name for each amino acid; folded, disordered and ribosomal are kinds.
- One RNA model in a system. RNA beads keep their short names; only the ribosome beads get their own.

## Discussion

### Reviewer comments (2026-12-31)

By a separate agent in the reviewer role (`agents/reviewer.md` of the chaperna vault), on `c7fc127` against `6173292`. Quyen agreed to R1–R7 and answered R8 on 2026-12-31; see the answers below.

**Verdict:** no major error. In every setup tested, each pair is counted once, and the energies differ from the old code only by the intended change of the soft core.

- **R1 (minor, verified): contacts between chains change periodic wrapping.** Native contacts are bonds, so OpenMM treats two chains with contacts as one molecule and wraps them together when it writes coordinates. Energies are correct. An analysis that expects each chain inside the box would change. Document it and add a two-chain test.
- **R2 (minor, verified): leftovers in the docs.** `model_theory.rst` (lines 408 and 551, and the opening section), `modules/models.rst`, `_diagrams/callflow.html` and `ref_energy.txt` of tutorial A1 still describe the old forces.
- **R3 (minor, verified): a pair entry does not act on native contacts.** Neither the docs nor `<outname>_pairs.csv` say so. A λ alone has almost no effect on folded–folded and ribosome pairs, because their ε is small.
- **R4 (minor, verified): some wrong bead files are accepted.** A key given twice, `.nan`, a λ of 30, and an empty pair entry.
- **R5 (minor, verified): two `ribosome` beads are missing from the report and the cutoff check,** although the flexible L24 loop evaluates such pairs. No effect on present runs.
- **R6 (minor, verified): records in this note.** The RNA in V10 has 30 nt, not 35. The saved log of the cylinder test shows the failed first try (a wrong path), not the later run that finished.
- **R7 (minor, verified): cases without a test.** A nascent chain that is still fully disordered; `calvados2` and `hps_urry` on the ribosome; forces, not only energies, of the short-range terms; a protein with two chains; `bead_files` in `topo-csp` and the cylinder. The reviewer checked the first four by hand and found them correct.
- **R8 (question for Quyen): is V5 enough to keep `nscale`?** It passes the proposed limit of 0.02 at 300, 320 and 360 K. At 340 K the interval is too wide to test it.

**Not checked:** GPU and mixed precision, contacts in V8, full-length synthesis, pressure coupling with several chains.

### Answers to the reviewer (2026-12-31)

- **R1:** described in `outputs.rst` and the changelog. New test with 1AKE cut into two chains.
- **R2:** corrected in the four places.
- **R3:** both limits are stated under "Adding a bead". The code is unchanged: a pair entry is not meant to act on native contacts.
- **R4:** a key given twice, a value that is not a number and an empty pair entry stop the build. A λ above 2 or below −2 gives a warning.
- **R5:** pairs of ribosome beads are in the report and the cutoff check if one of the two types has a mobile bead.
- **R6:** V2 and V10 corrected. The log of the cylinder run that finished is `rest/cyl/run.log` in the scratch folder.
- **R7:** all listed cases are now tests. The reference file was made again with `6173292`; its earlier entries are identical.
- **R8:** accepted by Quyen, limit 0.02.
