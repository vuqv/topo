---
title: "Design: one nonbonded force and a bead registry"
project: chaperna
tags: [project/chaperna, openspec, topo, force-field, design]
date: 2026-12-31
---

# Design

> **Status: draft for review by Quyen. Nothing is implemented.** Branch `feat/unified-nonbonded`, from `dev` (`6173292`), worktree `src/topo-unified` on Roar.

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
- The native term therefore adds the Yukawa energy of its pair. The folded domain of JMJD3 has 46 native pairs in which both residues are charged.
- It uses the same switch (1.8 to 2.0 nm) as the nonbonded forces, so that the native energy equals the present one.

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

*RNA (proposed):* the prefix is the model that the parameters come from.

| Model | Names | Now | Rmin/2 (Å) | Kind |
|---|---|---|---|---|
| `tis` | `TIS_P`, `TIS_S`, `TIS_A`, `TIS_C`, `TIS_G`, `TIS_U`, `TIS_PT` | `P`, `S`, `A`, `C`, `G`, `U`, `PT` | 1.89, 2.61, 2.52, 2.43, 2.70, 2.43, 1.89 | `rna` |
| `calvados2` | `CAL_P`, `CAL_B` | `P`, `B` | 3.90, 3.50 | `rna` |
| `hps_urry` | `HPS_A`, `HPS_C`, `HPS_G`, `HPS_U` | `A`, `C`, `G`, `U` | 4.74, 4.61, 4.78, 4.59 | `rna` |
| O'Brien ribosome | `OB_P`, `OB_R`, `OB_BR` | `P`, `R`, `BR` | 6.45, 5.23, 5.34 | `ribosome` |

- Now `P` stands for three beads, and `A`, `C`, `G`, `U` for two each: a base in `tis`, a whole nucleotide in `hps_urry`.
- The beads cannot be merged: they stand for different groups of atoms, and each radius was set together with its model.
- The names are internal. PDB files keep the short atom names, which have at most four characters, and each model's own files keep its short names. TOPO adds the prefix when it reads them.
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
- **Speed is not known.** One force instead of two or three may be faster; a list of about 1,300 native bonds per copy is new. Measured, not assumed.
- **Large beads:** if R exceeds the 2 nm cutoff the build stops.

## Validation plan

Simulations run on Roar from the branch worktree, never in `topo-prod`.

| Stage | Test | Passes when |
|---|---|---|
| V1 | Energies and forces against the present code, same coordinates: IDR alone, each RNA model, IDR + RNA, native term, charges | equal within numerical precision |
| V2 | Energies against the present code: folded protein, mixed protein, ribosome | native, IDR and charge terms equal; soft pairs differ only by the difference between the two curves (evidence) |
| V3 | One and several copies, periodic box, restart, CPU and GPU | same energies |
| V4 | Speed: folded, mixed, RNA and ribosome systems; one force against one for each group | reported |
| V5 | Folded proteins P0CX28, 1AKE, P0A6E6 and the JMJD3 folded domain: Q at the working temperature, present and new model, at the present `nscale` | to be set by Quyen |
| V6 | Only if V5 fails: find the cause; `topo-optimize` if the model itself is the cause | cause recorded |
| V7 | Temperature quench of one small protein: folding and entanglement, present against new | reported |
| V8 | Mixed protein (tutorial A7): IDR–folded contacts, present against new | reported |
| V9 | Short synthesis on the ribosome, folded and disordered chain | chain passes the tunnel; no instability at 15 fs |

IDR benchmark: no new simulation is needed, because V1 shows that the energies are identical.

## Questions for Quyen

1. **D6:** RNA names with the model as prefix (`TIS_P`, `CAL_P`, `HPS_A`, `OB_P`)?
2. **V5:** how much may Q differ? Proposed: mean Q within 0.02 of the present model for each domain.

## Answered (Quyen, 2026-12-31)

- Radii are not rescaled.
- One AH force with parameters by kind of bead, not one force for each group.
- One name for each amino acid; folded, disordered and ribosomal are kinds.
