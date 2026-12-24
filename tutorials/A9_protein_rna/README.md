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

## Files in this folder

| File | Role |
|------|------|
| `md_sequence.ini` | P0CX28 with rU30, RNA built from its sequence. |
| `P0CX28_clean.pdb`, `P0CX28_domain.yaml` | The protein of Tutorial A.1 and its calibrated `nscale`. |
| `md_complex.ini` | hnRNP A2/B1 with 7 nucleotides, both read from one file. |
| `5EN1_complex.pdb`, `5EN1_domain.yaml` | PDB 5EN1 without solvent; the `nscale` is a placeholder. |
| `contacts.py` | Protein–RNA contacts, and native contacts kept by the protein. |

## How protein and RNA interact

- **Excluded volume** between every residue and every RNA bead.
- **Electrostatics** between charged residues and the phosphates (charge −1).

Charge is the only attraction. There is no base-specific or aromatic binding.

## Start 1: from a sequence

```ini
pdb_file = P0CX28_clean.pdb
domain_def = P0CX28_domain.yaml
rna_sequence = UUUUUUUUUUUUUUUUUUUUUUUUUUUUUU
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

## Start 2: from a complex

```ini
pdb_file = 5EN1_complex.pdb
domain_def = 5EN1_domain.yaml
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

## What to look for

| | P0CX28 + rU30 | 5EN1 complex |
|---|---|---|
| Frames with protein–RNA contact | 100% | 2% |
| Contact probability per positive residue | 0.218 | 0.001 |
| per neutral residue | 0.125 | < 0.001 |
| per negative residue | 0.061 | < 0.001 |
| Native contacts kept by the protein | 77% | 89% |

- **P0CX28** has a charge of +27 and holds the RNA all the time, mostly through its positive
  residues. The RNA does not unfold it: without RNA it also keeps 77% of its native contacts.
- **5EN1**: the RNA leaves its binding site at once and rarely returns. It is short, and its real
  binding depends on specific contacts that the model does not have. Do not use this model to ask
  whether a specific complex is stable.

## Try next

- **A partly disordered protein.** Add a `disordered:` section to the domain file, as in
  [Tutorial A.7](A7_idr_mixed.md). RNA interacts with folded and disordered residues in the same way.
- **Your own protein.** Calibrate its `nscale` first ([Tutorial A.5](A5_opt_nscal.md)).

## Limits

- **One RNA chain per system.** Several RNA chains with the same protein, such as a duplex,
  are not supported: a PDB file with more than one RNA chain stops the run with an error.
  `n_copies` does not change this. It runs independent copies, each with one protein and one
  RNA, that do not interact with each other.
- Constant temperature.
- No base pairing.

Limits of the model and planned extensions are listed in
[Unstructured RNA](../usage/model_theory.rst).
