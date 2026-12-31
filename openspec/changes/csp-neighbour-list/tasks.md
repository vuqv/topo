---
title: "Tasks: neighbour list for topo-csp"
project: chaperna
tags: [project/chaperna, openspec, topo, csp, performance, tasks]
date: 2026-12-31
---

# Tasks

> **Status: draft for review by Quyen, 2026-12-31. Nothing is implemented.** Branch `feat/csp-neighbour-list`, from `dev` (`cf71a6a`), worktree `src/topo-nlist` on Roar.

> **Canonical copy** in the TOPO repo, `openspec/changes/csp-neighbour-list/`. The copy in the chaperna vault has the same text.

## 0. Spec

- [x] 0.1 Measure speed and energies on a006 conformations.
- [x] 0.2 Write the spec.
- [ ] 0.3 **Review by Quyen** and answers to the questions in `design.md`.
- [x] 0.4 Branch and worktree `feat/csp-neighbour-list` from `dev`; copy the spec and the evidence.

## 1. Code

- [ ] 1.1 ε = 0 between fixed ribosome beads (D2).
- [ ] 1.2 Constant energy E₀ (D3).
- [ ] 1.3 Choice of the method in `append_ribosome`, key in `csp.ini` (D1, D4).
- [ ] 1.4 L24 loop keeps `groups` (D5).
- [ ] 1.5 Record of the method; restart (D6).
- **Verify:** V1–V5, and the whole test suite.

## 2. Runs

- [ ] 2.1 V6 and V7.
- [ ] 2.2 V8 and V9.

## 3. Finish

- [ ] 3.1 `synthesis_control` in the docs, changelog.
- [ ] 3.2 **Decision by Quyen** on the merge into `dev`; then delete branch and worktree.
