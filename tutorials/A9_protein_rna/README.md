# Tutorial A.9: Protein with RNA

**Goal:** simulate one protein with one RNA chain, starting in either of two ways: from an RNA
sequence, or from the PDB file of a protein–RNA complex.

**Time:** about 4 minutes per run on a T4 GPU.

**Prerequisite:** [Tutorial A.1](A1_single_domain.md) and [Tutorial A.8](A8_rna_chain.md).

---

## Which start do I need?

| | From a sequence | From a complex |
|---|---|---|
| Control file | `md_sequence.ini` | `md_complex.ini` |
| `pdb_file` | the protein only | protein **and** RNA, all-atom |
| `rna_sequence` | needed | must not be set |
| RNA at the start | generated, `rna_distance` away from the protein | where it is in the file |

The energy function is the same in both cases. A complex only sets the starting position: its
protein–RNA contacts do **not** become native contacts.

![The two starting structures](img/two_starts.png)

*Starting structures of the two runs, after energy minimization.*

## Files in this folder

| File | Role |
|------|------|
| `md_sequence.ini` | P0CX28 with rU30, RNA built from its sequence. |
| `P0CX28_clean.pdb`, `P0CX28_domain.yaml` | The protein of Tutorial A.1 and its calibrated `nscale`. |
| `md_complex.ini` | hnRNP A2/B1 with 7 nucleotides, both read from one file. |
| `5EN1_complex.pdb`, `5EN1_domain.yaml` | PDB 5EN1 without solvent; the `nscale` is a placeholder. |
| `contacts.py` | Protein–RNA contacts, and native contacts kept by the protein. |

## How protein and RNA interact

This tutorial uses `rna_model = tis`, the default:

- **Excluded volume** between every residue and every RNA bead.
- **Electrostatics** between charged residues and the phosphates (charge −1).

Charge is the only attraction. There is no base-specific or aromatic binding. The other two RNA
models add a short-range attraction; see [Choose another RNA model](#choose-another-rna-model).

## Start 1: from a sequence

```ini
pdb_file = P0CX28_clean.pdb
domain_def = P0CX28_domain.yaml
rna_sequence = UUUUUUUUUUUUUUUUUUUUUUUUUUUUUU
rna_model = tis
rna_seed = 1
rna_distance = 1.0
pbc = yes
box_dimension = 20
```

```bash
topo-mdrun -f md_sequence.ini
python contacts.py md_sequence.ini
```

Use a periodic box: without it nothing keeps the two molecules together. The box size sets the
concentration.

![rU30 stays on the surface of P0CX28](img/process_sequence.gif)

*P0CX28 with rU30 over 1.8 ns, aligned on the protein. Orange: RNA. Blue: positive residues. Red: negative residues. The RNA stays bound and moves over the surface.*

## Start 2: from a complex

```ini
pdb_file = 5EN1_complex.pdb
domain_def = 5EN1_domain.yaml
rna_model = tis
minimize = yes
```

```bash
topo-mdrun -f md_complex.ini
python contacts.py md_complex.ini
```

Prepare the PDB file first. It needs one RNA chain without breaks, with all heavy atoms and only
A, C, G and U; remove water, ions and ligands. A file that does not fit stops the run with a
message that names the residue. The phosphate of the first nucleotide may be absent.

`minimize = yes` is needed here, because beads of a crystal complex start closer than their
contact distance.

![The RNA leaves hnRNP A2/B1](img/process_complex.gif)

*The 5EN1 complex during the first 0.36 ns, in the same colors. The RNA leaves its binding site.*

## What to look for

Each run has 20 copies of 7.5 ns. Errors are the standard error over the copies.

| | P0CX28 + rU30 | 5EN1 complex |
|---|---|---|
| Frames with protein–RNA contact | 99.9 ± 0.1% | 2.4 ± 0.5% |
| Copies in contact in the first saved frame (0.075 ns) | 95% | 20% |
| Contact probability per positive residue | 0.218 | 0.001 |
| per neutral residue | 0.125 | < 0.001 |
| per negative residue | 0.061 | < 0.001 |
| Native contacts kept by the protein | 78.0 ± 0.1% | 88.0 ± 0.1% |

![Contact over time, and contact probability of each residue of P0CX28](img/contacts.png)

*Left: share of the 20 copies with protein–RNA contact. Right: contact probability of each residue of P0CX28, colored by charge. The figures on this page come from a repeat of the runs, so their values differ slightly from the tables.*

- **P0CX28** has a charge of +27 and holds the RNA all the time, mostly through its positive
  residues. The RNA does not unfold it: without RNA it keeps 77.5 ± 0.2% of its native contacts.
- **This run shows that contact persists, not that the RNA finds the protein.** The RNA is generated
  1 nm away, inside the 2 nm cutoff, and energy minimization brings it into contact before the
  dynamics begins. Contact in 100% of the frames says nothing about the affinity. To study
  association, start runs from both separated and bound states and run until they agree.
  `distance_start_nm` in `traj_rna.json` gives the closest distance after minimization.
- **Native contacts** are counted here by geometry: Cα pairs closer than 8 Å in the input
  structure. This is not the list of native contacts in TOPO's force field.
- **5EN1**: the RNA leaves its binding site at once and rarely returns. It is short, and its real
  binding depends on specific contacts that the model does not have. Do not use this model to ask
  whether a specific complex is stable.

## Choose another RNA model

Both proteins here are fully folded, so any `rna_model` is allowed. Change these lines in the
control file and run as before:

```ini
rna_model = calvados2          ; or hps_urry
output_dir = traj/sequence_calvados2
```

With these two models residues also have a short-range attraction to the RNA, whether they are
folded or not. Its strength λ is the mean of a published residue value and a published RNA value.
The one exception is glutamate with `hps_urry`, where λ is slightly negative and the pair repels.

| | `tis` | `hps_urry` | `calvados2` |
|---|---|---|---|
| **P0CX28 + rU30** | | | |
| Frames with protein–RNA contact | 99.9% | 100% | 100% |
| Contact probability per positive residue | 0.218 | 0.401 | 0.530 |
| per neutral residue | 0.125 | 0.286 | 0.413 |
| per negative residue | 0.061 | 0.171 | 0.383 |
| Native contacts kept by the protein | 78.0% | 78.4% | 78.1% |
| **5EN1 complex** | | | |
| Frames with protein–RNA contact | 2.4 ± 0.5% | 4.6 ± 1.0% | 37 ± 6% |
| the same, in each quarter of the run | 5, 1, 1, 2% | 11, 3, 4, 1% | 63, 38, 29, 15% |
| Native contacts kept by the protein | 88.0% | 88.1% | 87.9% |

![Contacts with the three RNA models](img/models.png)

*Left: contact probability per residue of P0CX28, by charge. Right: contact in the 5EN1 runs, by quarter of the run. Error bars: standard error over the 20 copies.*

- **RNA sticks to folded surfaces.** The effect is strongest with `calvados2`, where the RNA
  touches negative residues almost as often as positive ones. Check this for your own protein
  before you interpret binding.
- **None of the three RNAs unfolds the protein.** The native-contact fractions agree within 0.4
  points; the standard errors are 0.1 to 0.2 points.
- **The 5EN1 runs are not converged.** They start in the complex, and contact still falls during the
  run, most clearly with `calvados2`. Do not read these numbers as affinities.
- The models differ in the number and size of their beads, so compare the contact probabilities
  only roughly.
- **Not validated:** we found no publication that tests the nucleotide values of `hps_urry`
  (HPS-KR) with HPS-Urry residues.

**A protein with disordered residues** needs the RNA model that matches its IDR model. Any other
pair stops with an error that names the key to change.

| `disordered: model:` in the domain file | `rna_model` in the control file |
|---|---|
| `bt` | `tis` |
| `calvados2` | `calvados2` |
| `hps_urry` | `hps_urry` |

## Try next

- **A partly disordered protein.** Add a `disordered:` section to the domain file, as in
  [Tutorial A.7](A7_idr_mixed.md), and set the matching `rna_model`. RNA interacts with folded and
  disordered residues in the same way.
- **Your own protein.** Calibrate its `nscale` first ([Tutorial A.5](A5_opt_nscal.md)).

## Limits

- **One RNA chain per system.** Several RNA chains with the same protein, such as a duplex,
  are not supported: a PDB file with more than one RNA chain stops the run with an error.
  `n_copies` does not change this. It runs independent copies, each with one protein and one
  RNA, that do not interact with each other.
- Constant temperature with `rna_model = tis`, also after a restart.
- No base pairing.

Limits of the model and planned extensions are listed in
[Unstructured RNA](../usage/model_theory.rst).
