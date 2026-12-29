# Proposal

> **Status:** open tasks of `idr-lambda-form`, moved here when that change was archived (approved by Quyen, 2026-12-26). No date is set.

## Why

The three IDR models are in use, but some checks were left open. The 22-protein benchmark ran `bt` and `hps_urry` with the older bead sizes and `calvados2` with the present ones (difference up to 1.4%).

## What Changes

- Run the benchmark of all three models with the present bead sizes.
- Compare `hps_urry` in TOPO with the published HPS-Urry chain sizes, and document the difference.
- Check the CALVADOS 2 values against the publication.
- Repeat the O'Brien 4c5c reproduction with the present ribosomal-protein radii, or record that it used the older table.

No code change is planned.

## Capabilities

### New Capabilities

None.

### Modified Capabilities

- `intrinsically-disordered-regions`: adds the requirement that the shipped models are compared with the same bead sizes.

## Impact

Simulations and documentation only.
