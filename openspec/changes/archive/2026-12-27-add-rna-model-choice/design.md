# Design

## Context

- The RNA code assumes TIS: bead i of nucleotide n is found by counting in threes, the RNA–protein λ is zero, and only directly bonded pairs are excluded.
- All IDR models use ε = 0.8368 kJ/mol. CALVADOS RNA and HPS RNA use the same value, so one Ashbaugh–Hatch (AH) force still holds every pair.
- `calvados2` and `hps_urry` in TOPO take only λ and ε from the published protein models. This does not change: the 22-protein benchmark gives RMS errors in Rg of 10.2% and 17.5% (9.9% for `bt`).

## Goals / Non-Goals

**Goals:** choose the RNA model by name; keep each model's own parameters; leave present energies unchanged; add a later model without `if model == ...` checks in the builder.

**Non-Goals:** mixing RNA models, several RNA chains, base pairing, new fitting, RNA with the ribosome.

## Decisions

**D1. One RNA model for each IDR model (Quyen, 2026-12-26).** `bt`–`tis`, `calvados2`–`calvados2`, `hps_urry`–`hps_urry`. Any other pair is an error. *Alternative:* allow `bt` with every RNA model; not wanted now.

**D2. Names (Quyen, 2026-12-26).** The RNA option is `calvados2`, the same word as the IDR model. No separate `calvados`. The HPS option is `hps_urry`, also the word used for the IDR model, although the nucleotide values come from HPS-KR. This is accepted for consistency; the `source` line of the λ file, the docs and the log name HPS-KR.

**D3. `rna_model` is in `md.ini`, default `tis`.** RNA alone has no `domain.yaml`. The model is not taken from the IDR model silently: a missing key with `calvados2` or `hps_urry` is an error, so that no input changes its physics without a message.

**D4. Protein without disordered residues.** There is no IDR model to match, so every `rna_model` is allowed. Residue λ then comes from the partner in D1: CALVADOS 2 for `calvados2`, HPS-Urry for `hps_urry`.

**D5. HPS cross term (Quyen, 2026-12-26).** Residue λ from HPS-Urry (shift of 0.08 already applied) and nucleotide λ as printed by Regy et al. 2020, averaged. Nothing is rescaled.

- The nucleotide values were scaled to the older Kapcha–Rossky (KR) protein set. No publication was found that tests them with HPS-Urry. The docs must say that this pair is not validated.
- Example values with U: Arg 0.226, Lys 0.138, Tyr 0.395, Glu −0.053.
- *Alternatives:* KR values for the protein in the cross term (Arg–U would be −0.01); λ = 0; the 0.08 shift applied to the RNA too.

**D6. Same λ rule for folded and disordered residues.** This is what TOPO does for IDR–folded pairs. With `calvados2` every residue is then attracted to an RNA base by 0.20 (Glu) to 0.36 kT (Trp) at 300 K, folded ones included.

**D7. One λ file for each RNA model, separate from the protein files (Quyen, 2026-12-26).** New folder `topo/parameters/data/rna/`:

| File | Protein–RNA λ | RNA–RNA λ | `pairs_with` |
|---|---|---|---|
| `tis.yaml` | 20 × 7, all 0 | 7 × 7, all 0 | `bt` |
| `calvados2.yaml` | 20 × 2 | 2 × 2 | `calvados2` |
| `hps_urry.yaml` | 20 × 4 | 4 × 4 | `hps_urry` |

```yaml
name: hps_urry
pairs_with: hps_urry
epsilon_kj: 0.8368
citation: "..."
source: "..."
lambda_protein_rna:
  ALA: {A: 0.2345, C: 0.248, G: 0.167, U: 0.248}
  # ... all 20 residues
lambda_rna_rna:
  A: {A: -0.054, C: -0.0405, G: -0.1215, U: -0.0405}
  # ... all beads
```

- The protein files in `data/idr/` do not change, so protein energies cannot change through them.
- During the build, TOPO joins the protein table and the RNA file, for example into 24 × 24 for `hps_urry` with `hps_urry`.
- `tis.yaml` holds zeros on purpose, and its `source` line says so. TIS is then loaded like the other models.
- TIS beads: P, S, A, C, G, U and PT (terminal phosphate). CALVADOS beads: P (backbone) and B (base).
- `pairs_with` holds the rule of D1. The code compares it with the IDR model and has no list of pairs of its own.
- Entries of `calvados2` and `hps_urry` are (λ_i + λ_j)/2, computed from the full-precision values and rounded to 4 decimals. `scripts/make_idr_lambda_tables.py` writes all files.
- The files hold only λ, ε and the pairing. Sizes, charges, masses, bonds, angles, stacking and the fixed 3.2 Å base–base distance of TIS stay in the parameter file of each RNA model (D8).
- *Alternative:* add the RNA beads to the protein tables (24 × 24 and 22 × 22 files). Not chosen: it changes the protein files and puts HPS-Urry and HPS-KR values under one name.

**D8. What the RNA model owns, and where it is stored (Quyen, 2026-12-26).** Beads, masses, charges, sizes, λ, bonds, angles, stacking and exclusions.

| Item | Location |
|---|---|
| Beads, masses, charges, sizes (Rmin/2) | `topo/parameters/rna.py` |
| Bonds, angles, stacking constants | `topo/parameters/rna.py` |
| λ, ε and the pairing | `topo/parameters/data/rna/<model>.yaml` |
| Excluded pairs | the class of the RNA model, in `topo/core/` |

- One parameter file, `rna.py`, holds the three models as the classes `tis`, `calvados2` and `hps_urry` (Quyen, 2026-12-27). It replaces one file per model.
- All values are in kJ/mol, nm and rad, and every bond and angle is `(equilibrium value, k)` for ½k(x − x0)². The TIS values were converted from kcal/mol, Å and k(x − x0)²; the energies do not change.
- The layout follows the protein: mass, size and charge in a `.py` file, λ in a `.yaml` file. `model_parameters.py` and `data/idr/` do not change.
- Excluded pairs are a rule, not a number, so they are code.
- ε is stored once, in the YAML file. It is removed from the TIS parameter file.

**D9. What TOPO owns.** Debye length (1 nm), dielectric constant (78.5), and the cutoff (2 nm, switched from 1.8 nm) of both nonbonded forces, for every RNA model. A system has one electrostatic force, and protein energies must not change. Chain sizes will differ somewhat from the published ones; the validation measures by how much.

**D10. One class for each RNA model, and a table from name to class.** The builder asks the object for what it needs and never tests its name:

| The class supplies | Used by |
|---|---|
| bead types, masses, charges, Rmin/2 | the bead properties |
| bonds, angles, stacking | the bonded forces; a model may leave out angles and stacking |
| list of excluded pairs | `_add_exclusions` |
| RNA–RNA contact distances | the AH force |
| the name of its λ file (D7) and the bead names used in it | `mixed_matrices` |
| coordinates from a sequence, and from a structure | the builders |
| whether it needs one fixed temperature | `config.py` checks |

Shared code: reading and checking a sequence, finding the RNA chain in a file, placing the RNA next to a protein, and appending it. *Alternatives:* one generic builder driven by YAML files (stacking still needs code, and TIS would be rewritten); one builder for each model (repeated code).

**D11. Exclusions are a list of pairs.** The CALVADOS rule cannot be written as a number of bonds: neighbouring bases B(i)–B(i+1) are three bonds apart and excluded, while P(i)–B(i+1) is two bonds apart and not excluded.

**D12. CALVADOS stacking as a two-bead `CustomCompoundBondForce`.** The copy code (`multichain.py`) already handles this force type, and the force list in `system.py` already has places for RNA angles and stacking.

**D13. Bead positions from a structure.** CALVADOS: atom P, and N9 (A, G) or N1 (C, U). HPS: atom P. The papers give the first; for HPS the paper gives no atom, and P is the choice of the `cosmo` package. If the first nucleotide has no P, its O5′ position is used.

**D14. Options that belong to TIS.** `rna_phosphate_charge` and `rna_terminal_charge` are errors with the other models, whose charges are fixed. `tcoupl = yes` and the ban on `anneal` apply to TIS only.

**D15. Order of work.** TIS moved first with no change in energy, then CALVADOS (reference code and stored Rg values exist), then HPS.

## Parameters

Energies in kJ/mol, lengths in nm. Rmin/2 = 2^(1/6) σ/2. ε = 0.8368. Bonds and angles use ½k(x − x0)², the OpenMM form.

**CALVADOS RNA.** Taken from the authors' code, not from the paper (Quyen, 2026-12-26). Read in `examples/single_RNA` and `calvados/components.py` of github.com/KULL-Centre/CALVADOS (commit b17e255), and in the input files of github.com/KULL-Centre/_2024_yasuda_RNA (commit c421eca).

| Bead | Mass (Da) | Charge | σ | Rmin/2 | λ |
|---|---|---|---|---|---|
| Backbone (P) | 194.1 | −1 | 0.6954 | 0.3903 | 0 |
| Base (B) | 126.3 | 0 | 0.6238 | 0.3501 | 1.18 |

| Term | Values |
|---|---|
| Bond P(i)–P(i+1) | r0 = 0.59, k = 1400 |
| Bond P(i)–B(i) | r0 = 0.54, k = 2200 |
| Angle P(i)–P(i+1)–P(i+2) | θ0 = 180°, k = 4.2 per rad² |
| Stacking B(i)–B(i+1) | AH form, σ = 0.4, λ = 1.18, multiplied by 15 (depth 14.81 at 0.449) |
| Excluded pairs | both bond types, P(i)–P(i+2), B(i)–B(i+1) |

- The same bead is used for all four bases, so the sequence has no effect.
- The authors' code shifts AH and stacking to zero at 2 nm. TOPO switches AH instead and does not shift the stacking; the shift is a constant 0.004 for each stack and has no effect on forces.
- In the authors' code every backbone bead has charge −1, the ends included.

**HPS RNA.** Taken from the `cosmo` package (Quyen, 2026-12-26): `hps_kr` in `cosmo/parameters/model_parameters.py`, commit 3b53b4e. Masses, charges, σ and λ equal Table 1 of Regy et al., Nucleic Acids Res. 48, 12593 (2020).

| Nucleotide | Mass (Da) | Charge | σ | Rmin/2 | λ |
|---|---|---|---|---|---|
| A | 329.2 | −1 | 0.844 | 0.4737 | −0.054 |
| C | 305.2 | −1 | 0.822 | 0.4613 | −0.027 |
| G | 345.2 | −1 | 0.851 | 0.4776 | −0.189 |
| U | 306.2 | −1 | 0.817 | 0.4585 | −0.027 |

- Bond: r0 = 0.50, k = 8368, as in `cosmo`. The paper prints 10 kJ/Å² (k = 1000). No angle and no stacking.
- Excluded pairs: directly bonded only, as in `cosmo`.

## Validation plan

**What each model was fitted to**

- CALVADOS RNA: bond, angle and stacking terms from atomistic structures; λ from the Rg of rU30 and rA30 at 20 to 600 mM salt (rA30 at 100 mM was left out of the fit, according to the authors' notebook).
- HPS RNA: not fitted to RNA size. λ comes from atomic partial charges, the bond length from DNA.

**Rg to reproduce with published electrostatics (Å)**

| Salt (mM) | 20 | 100 | 200 | 400 | 600 |
|---|---|---|---|---|---|
| CALVADOS RNA, 30 nt, 293 K, 4 nm cutoff (authors' data) | 31.7 | 28.8 | 26.4 | 23.8 | 22.5 |
| HPS RNA, rU30 (Valdes-Garcia et al. 2023) | 29.2 | 27.0 | 25.7 | 24.3 | 23.6 |
| HPS RNA, rA30 (Valdes-Garcia et al. 2023) | 29.6 | 27.5 | 26.2 | 24.9 | 24.4 |
| Experiment, rU30 (Plumridge et al. 2019) | 30.6 | 26.8 | 25.1 | 23.3 | 23.3 |
| Experiment, rA30 (Plumridge et al. 2019) | 27.2 | 24.5 | 25.1 | 23.8 | 22.2 |

- The code is right when it reproduces each model's own published Rg, not when it matches experiment.
- For HPS RNA the energies are compared with `cosmo` and its settings (Debye length 1 nm, dielectric constant 80, electrostatic cutoff 3.5 nm). The published Rg values are from Valdes-Garcia et al., not from the authors of the model. Their settings were not found and their bond constant may differ, so a small difference is expected.
- Published electrostatics are set in the validation script only, as was done for TIS. They are not a user option.
- The runs with TOPO's electrostatics give the working values and are reported beside these.

**How the comparison is done (Quyen, 2026-12-27).**

- **Rg:** TOPO's value is compared with the published value. No simulation is run with the CALVADOS package or `cosmo`. If the difference is too large, Quyen decides whether to run one. For TIS a difference of about 2% was accepted.
- **Energies and forces:** compared with the CALVADOS package and with `cosmo` at the same coordinates, for several chain shapes. This needs no simulation. The reference numbers are stored in TOPO's tests.

**Time step.** 15 fs for all three RNA models, without a separate test (Quyen, 2026-12-26). The fastest vibration has a period of about 690 fs (CALVADOS stacking) and 850 fs (HPS bond), slower than the 190 fs of TIS, which was tested at 15 fs.

## Risks / Trade-offs

- **CALVADOS attracts every residue type** → it may bind folded domains that do not bind RNA in experiment. For JMJD3, test the folded domain with RNA before production.
- **HPS cross term is not validated** → stated in the docs and printed in the log.
- **TOPO's shorter electrostatic cutoff changes Rg** → measured, and reported with the published settings beside it.
- **Moving the TIS code could change energies** → done as its own stage, with a stored energy reference made before the move.
- **Switching the IDR model to use another RNA model changes the protein** → `nscale` calibrated with `bt` must be checked again.
