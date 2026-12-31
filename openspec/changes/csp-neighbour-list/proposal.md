---
title: "Proposal: neighbour list for topo-csp"
project: chaperna
tags: [project/chaperna, openspec, topo, csp, performance, proposal]
date: 2026-12-31
---

# Proposal

> **Status: implemented on the branch at Quyen's request (2026-12-31), before the review of this spec. Not merged, not pushed; the review may still change it.** Branch `feat/csp-neighbour-list`, from `dev` (`cf71a6a`), worktree `src/topo-nlist` on Roar.

> **Canonical copy** in the TOPO repo, `openspec/changes/csp-neighbour-list/`. The copy in the chaperna vault has the same text.

## Why

- With a ribosome, `topo-csp` gets slower as the protein grows: 13,000 steps/s at 200 residues, 3,100–3,300 at 1,682 (JMJD3, truncated 60S, T4).
- The cause is how TOPO tells OpenMM which pairs to compute, not the force field. OpenMM's ordinary neighbour list runs at about 6,000 steps/s at any length.
- For JMJD3 at the production schedule this saves about 2 days for each copy. With a long mobile RNA it is needed: 2 to 6 times faster at 400–1,900 nt.

## What changes

- For many mobile beads, `topo-csp` uses one neighbour list. For few it works as now.
- One new key in `csp.ini`, `nonbonded_method = auto | groups | list`.

## What does not change

- The force field: every force on the protein and every reported energy.
- Runs with fewer than 800 mobile beads.
- `topo-mdrun`, `topo-cylinder` and TOPO `main`.

## Impact

- **Code:** about 30–50 lines, mostly `topo/csp/ribosome.py`; small edits in `topo/parameters/beads.py`, `core.py` and the reader of `csp.ini`. Estimate, without tests and docs.
- **Release:** with 2027.1. `main` has several separate short-range forces, some with their own groups, so there the change would be much larger.
- **Chaperna:** a006 stays on `main` and does not get faster until `dev` is merged, which also changes the energy function. No run should switch halfway.
- **Mobile RNA:** decision D11 of [[openspec/changes/csp-mobile-rna/design|csp-mobile-rna]] becomes this change.
