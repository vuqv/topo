# Design

## Context

See `proposal.md` for the motivation. "V5" below is the published model: Zhang, Maity and Nguyen, *Biophys. J.* 125, 3456 (2026).

State of TOPO before the change (commit `12077fb`):

- A protein with folded and disordered residues has five forces: double-Gaussian angle, periodic torsion, Yukawa, 12-10-6 and AH. Protein bonds are rigid by default.
- AH has two interaction groups, IDR × IDR and IDR × folded. It is not created for a fully folded protein, and the 12-10-6 then has no interaction group at all.
- All nonbonded forces exclude 1-2 and 1-3 pairs. OpenMM's CPU platform requires the same exclusion list on every `CustomNonbondedForce`.
- ε is 0.8368 kJ/mol in all three IDR models (`bt`, `hps_urry`, `calvados2`).

## Goals / Non-Goals

**Goals:** one AH force for all RNA pairs; no change to protein-only systems; each term testable on its own.

**Non-Goals:** the ribosome and co-translational synthesis; a residue–nucleotide contact table; V5's reduced phosphate charge, except as an optional test setting (D8).

## Decisions

**D1. Reuse the AH force for RNA, with λ = 0 (Quyen, 2026-12-24).** AH with λ = 0 has the same form as the V5 excluded volume. One ε = 0.2 kcal/mol serves every pair, so no extra nonbonded force is needed. *Alternative:* ε = 1 kcal/mol for RNA–RNA, as in V5. This needs a second force. At 298 K the distance where the repulsion equals kT is 0.91 R with ε = 1 and 0.85 R with ε = 0.2. All stacking distances are at least 3.66 Å, beyond the 3.2 Å base–base contact, so the stacking minimum is not affected.

**D2. Folded–RNA pairs go to AH, not to the 12-10-6 (Quyen, 2026-12-24).** The 12-10-6 describes native contacts, and there are none between protein and RNA.

**D3. Interaction groups.** AH gets two new groups. OpenMM takes the union of a force's groups, so each force's groups are set in one place.

| Force | Groups |
|---|---|
| 12-10-6 | folded × folded, always set explicitly when RNA is present |
| AH | IDR × IDR, IDR × folded, RNA × (folded + IDR), RNA × RNA |
| Yukawa | all beads |

**D4. Contact distances through the per-pair table (revised by Quyen, 2026-12-24).** Each RNA bead has one Rmin/2, the V5 radius as printed, for RNA and protein partners alike. The V5 repulsion ends at its minimum, R_i + R_j, so these radii are already Rmin/2 and take no factor 2^(1/6). The only exception is base–base, fixed at 3.2 Å.

**D9. AH is written in R (Quyen, 2026-12-24).** U = ε(x² − 2x + 1 − λ) for r < R and λε(x² − 2x) beyond, with x = (R/r)⁶. R is the sum of the two Rmin/2 values, so nothing is converted to σ. A published σ is converted once, when it is entered: Rmin/2 = 2^(1/6)σ/2.

**D5. One merged exclusion list.** The list is built once, with 1-2 and 1-3 pairs for protein chains and 1-2 pairs only for RNA, and given to every nonbonded force. Using TOPO's bond-based rule for the whole system would remove the P(i)–P(i+1) repulsion.

**D6. Three new force objects.** `HarmonicBondForce` and `HarmonicAngleForce` take 2k, because OpenMM uses ½k(x − x0)². Stacking is a seven-bead `CustomCompoundBondForce`. The multi-copy code raises an error for the last two types today, so it needs a branch for each.

**D7. Force count.** Isolated RNA: 5 (bond, angle, stacking, AH, Yukawa). Protein with RNA: 8.

**D8. Test setting for the phosphate charge.** The builder accepts a phosphate charge other than −1, for validation only. The published chain sizes were obtained with V5's reduced charge, so the code is tested with that charge first and then with −1.

## Parameters

Taken from the V5 authors' code (commit 6be0895) and **checked against SI tables S1 to S4 (PDF) on 2026-12-24.** The authors' code has no licence, so only numbers are used from it. All values agree with the SI to its printed precision, with two exceptions:

- **Backbone bond lengths:** Table S1 has them swapped. The corrected values are used (both author codes use them, and in PDB 1L2X the distances are about 4.5 Å for P(i)–S(i) and 3.7 Å for S(i)–P(i+1)).
- **Mass of G:** 150.132 in Table S3, 150.0421 in the code. The SI value is used here; the difference (0.06%) does not affect equilibrium properties.

The equilibrium dihedrals (−2.587 and 3.071 rad), kr and kφ are given in the main text and agree with the code, which has more digits.

Bonds, k(r − r0)²:

| Bond | k (kcal/mol/Å²) | r0 (Å) |
|---|---|---|
| P(i)–S(i) | 23 | 4.601 |
| S(i)–P(i+1), also S–terminal P | 64 | 3.8157 |
| S–A / S–C / S–G / S–U | 10 | 4.8515 / 4.2738 / 4.9659 / 4.2733 |

Angles, k(θ − θ0)²:

| Angle | k (kcal/mol/rad²) | θ0 (rad) |
|---|---|---|
| P(i)–S(i)–P(i+1) | 20 | 1.4440 |
| S(i)–P(i+1)–S(i+1) | 20 | 1.5256 |
| P(i)–S(i)–base(i), A / C / G / U | 5 | 1.7029 / 1.5803 / 1.7690 / 1.5735 |
| base(i)–S(i)–P(i+1), A / C / G / U | 5 | 1.9259 / 1.9655 / 1.9150 / 1.9663 |

Stacking: kr = 1.4 Å⁻², kφ = 4.0 rad⁻², φ1,0 = −2.58684, φ2,0 = 3.07135 rad, kB = 0.001985875 kcal/mol/K.

| Step (5′→3′) | r0 (Å) | h (kcal/mol) | s | Tm (K) |
|---|---|---|---|---|
| AA | 4.1806530 | 4.980 | −0.309 | 299.15 |
| AC | 3.8260185 | 4.970 | −0.700 | 299.15 |
| AG | 4.4255305 | 5.735 | 5.280 | 341.15 |
| AU | 3.8260185 | 4.970 | −0.289 | 299.15 |
| CA | 4.7010580 | 4.940 | −0.309 | 299.15 |
| CC | 4.2500910 | 4.700 | −1.567 | 286.15 |
| CG | 4.9790760 | 5.450 | 0.300 | 315.15 |
| CU | 4.2273615 | 4.700 | −1.567 | 286.15 |
| GA | 4.0128560 | 5.732 | 5.240 | 341.15 |
| GC | 3.6784360 | 5.783 | 4.000 | 343.15 |
| GG | 4.2427250 | 6.198 | 7.346 | 366.15 |
| GU | 3.6616930 | 5.700 | 2.200 | 338.15 |
| UA | 4.7010580 | 4.963 | −0.319 | 299.15 |
| UC | 4.2679180 | 4.690 | −1.567 | 286.15 |
| UG | 4.9977560 | 5.700 | 2.200 | 338.15 |
| UU | 4.2453650 | 4.100 | −3.563 | 252.15 |

Masses (amu): S 117.0557, P 78.9596, A 134.0472, G 150.132, C 110.0360, U 111.0200, terminal P 80.9742.

## Settled choices

Settled by Quyen, 2026-12-24:

- **Phosphate charge:** −1, with TOPO's own electrostatics (confirmed by Quyen, 2026-12-24, after the rU30 and rA30 runs).
- **Terminal phosphate (Q1):** neutral by default, as in SI Table S3. A build option can set another charge, for example −1 when the RNA is a fragment of a longer message.
- **Bead masses (Q2):** from SI Table S3.
- **Temperature changes during a run with RNA (Q3):** refused. The stacking force stores the temperature as one adjustable parameter, so that U0 could follow the temperature in a later version.
- **Input (Q4):** an RNA sequence. TOPO generates an extended starting chain without overlaps; a saved random seed varies the starting shape. T is read as U, with a message. `init_position` can supply bead coordinates instead.
- **RNA with a protein, start (task group 4; default chosen by Claude, 2026-12-24):** the RNA gets a random orientation and direction from the seed, and is moved towards the protein until its closest bead is a set distance away (`rna_distance`, default 1 nm).
- **RNA read from `pdb_file` (requested by Quyen, 2026-12-24; details chosen by Claude):** beads are centers of mass: phosphate P, OP1, OP2, O5′; sugar with O3′; base. Putting O5′ in the phosphate gives the published bead masses and, over 160 nucleotides of six crystal structures, bond lengths closer to the published ones than O3′ does (P–S median 4.52 Å against 4.45 Å; published 4.60 Å). A missing first phosphate and the terminal phosphate are placed with ideal geometry. One RNA chain only.

## Risks / Trade-offs

- **Softer RNA beads than V5** → compare Rg of rU30 and rA30 with the published values.
- **Charge −1 instead of V5's reduced charge makes the chain more expanded** → D8 separates this effect from coding errors.
- **Time step 15 fs, against 2 fs in the paper** → test stability and energy conservation; fall back to 10–12 fs.
- **Two forces acting on the same pair without an error** → a test compares the forces with an independent pair-by-pair calculation.
- **Preference of the RNA for the IDR can come only from charge and accessibility** → known limit of this version. A residue–nucleotide contact table could be added later to the same AH force, as λ > 0 for chosen pairs.

## Validation

**Code.** Each energy term of an isolated chain agrees with an independent calculation from the published equations (`tests/test_rna.py`). With a protein, every term equals the sum of the separate models plus a pair-by-pair sum of the protein–RNA terms (`tests/test_rna_protein.py`). A complex read from a file gives the same energies as the protein and sequence given separately (`tests/test_rna_complex.py`). The stored protein energy snapshot is unchanged.

**Time step.** For rU30 at 293 K, 15 fs and 5 fs give the same temperature, Rg and energy terms. Without a thermostat the energy drifts by 0.001 kT per degree of freedom per ns at 15 fs.

**Chain size.** 100 copies of 300 ns at 293.15 K, 100 mM salt, no Mg²⁺. Rg in Å; the standard error of the TOPO values is 0.01 to 0.02 Å.

| | rU30 | rA30 |
|---|---|---|
| Experiment (paper, Table S5) | 26.8 ± 0.6 | 24.5 ± 0.3 |
| Simulation in the paper | 26.29 | 25.40 |
| TOPO, charge −1 (default) | 26.87 | 25.49 |
| TOPO, charge −0.615 (the paper's) | 25.41 | 24.41 |
| TOPO code with the paper's ε, charge and electrostatics (40 ns) | 26.20 ± 0.03 | 25.11 ± 0.02 |

**Not validated:** dinucleotide stacking free energies, and protein–RNA binding against any experiment.

## Known limits

- One RNA chain per system. Bead indexing assumes a single chain (P, S, B, ..., terminal phosphate). To extend later (Quyen, 2026-12-25): build bonds, angles, stacking and exclusions per chain, and accept several chains in the input and the starting placement.
- No base pairing, tertiary stacking or explicit Mg²⁺.
- No protein–RNA attraction other than charge. In a test from PDB 5EN1 (7 nucleotides) the RNA left its binding site in less than 0.1 ns.
