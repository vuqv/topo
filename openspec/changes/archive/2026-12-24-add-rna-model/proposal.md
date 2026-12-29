# Proposal

> **Status:** approved by Quyen Vu and implemented on 2026-12-24, on branch `feat/tis-mrna` (commits f288e45 to ea861b2). The change was planned in the Chaperna project and copied here, so that the reasons stay with the code.

## Why

TOPO can simulate folded and disordered protein, but it has no mobile RNA. The first use is the Chaperna project, which asks whether a 3′ UTR shifts a protein from IDR–domain contacts to IDR–IDR contacts, so it needs an mRNA chain that moves and interacts with both parts of the protein.

## What Changes

"RNA" below means the mobile chain added here, not the ribosome's own RNA beads. The model is general; the mRNA and its 3′ UTR are one use of it.

- Add a mobile, unstructured RNA chain to TOPO with three beads per nucleotide (phosphate, sugar, base), using the three-interaction-site (TIS) parameters of Zhang, Maity and Nguyen, *Biophys. J.* 125, 3456 (2026).
- Add three bonded terms for the RNA: harmonic bonds, harmonic angles, and stacking between consecutive bases.
- Extend the existing Ashbaugh–Hatch (AH) force to every pair with an RNA bead, with λ = 0 (excluded volume only) and ε = 0.2 kcal/mol. This covers RNA–RNA, RNA–IDR and RNA–folded pairs.
- Read a protein–RNA complex from one structure file, as the starting coordinates only.
- Extend the existing Yukawa force to the RNA phosphates, with charge −1.
- Keep the 12-10-6 force for folded–folded pairs only.
- Leave protein-only simulations unchanged.

The work has two stages: first an isolated RNA chain, then RNA with a protein.

Not included: the ribosome, hydrogen bonds and tertiary stacking in the RNA, explicit Mg²⁺, and any specific protein–RNA attraction.

## Capabilities

### New Capabilities

- `rna-chain-model`: the RNA chain itself: beads, bonded terms, stacking, chain ends and exclusions.
- `rna-interactions`: how RNA beads interact with each other and with folded and disordered residues, and how pairs are divided between the forces.

### Modified Capabilities

None yet. The spec `intrinsically-disordered-regions` still needs an update, because its AH force no longer acts only on pairs with a disordered residue. This waits until the open change `idr-lambda-form` is archived.

## Impact

- **Code:** mainly `topo/core/system.py`, `topo/core/models.py`, `topo/parameters/`, `topo/utils/multichain.py`, `topo/utils/config.py`, tests and docs.
- **Protein-only simulations:** no change.
