---
title: "Tasks: neighbour list for topo-csp"
project: chaperna
tags: [project/chaperna, openspec, topo, csp, performance, tasks]
date: 2026-12-31
---

# Tasks

> **Status: implemented on the branch at Quyen's request (2026-12-31), before the review of this spec. Not merged, not pushed; the review may still change it.** Branch `feat/csp-neighbour-list`, from `dev` (`cf71a6a`), worktree `src/topo-nlist` on Roar.

> **Canonical copy** in the TOPO repo, `openspec/changes/csp-neighbour-list/`. The copy in the chaperna vault has the same text.

## 0. Spec

- [x] 0.1 Measure speed and energies on a006 conformations.
- [x] 0.2 Write the spec.
- [ ] 0.3 **Review by Quyen** and answers to the questions in `design.md`.
- [x] 0.4 Branch and worktree `feat/csp-neighbour-list` from `dev`; copy the spec and the evidence.

## 1. Code

- [x] 1.1 ε = 0 between fixed ribosome beads (D2).
- [x] 1.2 Constant energy E₀ (D3).
- [x] 1.3 Choice of the method in `append_ribosome`, key in `csp.ini` (D1, D4).
- [x] 1.4 L24 loop keeps `groups` (D5).
- [x] 1.5 Record of the method; restart (D6).
- **Verify:** V1–V5, and the whole test suite.

## 2. Runs

- [x] 2.1 V6 and V7.
- [x] 2.2 V8.
- [x] 2.3 V9.

## 3. Finish

- [x] 3.1 `synthesis_control` in the docs, changelog.
- [x] 3.1b Comment at `LIST_MIN_MOBILE`: how 800 was measured, optimize the number for other projects.
- [ ] 3.1c The benchmark recipe in the docs (`synthesis_control`).
- [ ] 3.2 **Decision by Quyen** on the merge into `dev`; then delete branch and worktree.
