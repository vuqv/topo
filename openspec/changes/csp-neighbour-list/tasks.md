---
title: "Tasks: neighbour list for topo-csp"
project: chaperna
tags: [project/chaperna, openspec, topo, csp, performance, tasks]
date: 2026-12-31
---

# Tasks

> **Status: implemented on 2026-12-31, approved by Quyen and merged into `dev` on 2027-01-01, not into `main`.** Branch `feat/csp-neighbour-list`, from `dev` (`cf71a6a`).

> **Canonical copy** in the TOPO repo, `openspec/changes/csp-neighbour-list/`. The copy in the chaperna vault has the same text.

## 0. Spec

- [x] 0.1 Measure speed and energies on a006 conformations.
- [x] 0.2 Write the spec.
- [x] 0.3 **Review by Quyen** and answers to the questions in `design.md`.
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
- [x] 3.2 **Decision by Quyen** on the merge into `dev`; then delete branch and worktree.

## 4. Order of the ribosome beads (2027-01-02)

- [x] 4.1 `keep_bead_order` in `append_ribosome`, with a test.
- [x] 4.2 Switch 600, comment at `LIST_MIN_MOBILE`, docs, changelog, spec.
- [x] 4.3 JMJD3 across the switch in a real `topo-csp` run, with a resume.
- [x] 4.4 Speed in real `topo-csp` runs on the three ribosomes.
- [x] 4.5 **Review by Quyen**, merge into `dev`.
