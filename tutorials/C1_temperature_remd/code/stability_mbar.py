#!/usr/bin/env python3
"""
stability_mbar.py -- folding stability dG(T) from a temperature-REMD run, using the
MBAR reweighting of analyze_remd.py. Run analyze_remd.py first (it caches Q_repNN.npy).

    P_N(T) = sum of MBAR weights at T of frames with Q > Q_cut
    dG(T)  = -kB T ln[P_N / (1 - P_N)]          (negative = folded state favoured)

Cutoffs: 'median'  Q at which the cumulative P(Q) is 0.5 at Tm (so dG(Tm)=0)
         'barrier' minimum of P(Q) at Tm between the unfolded and native peaks
         plus any fixed values given with --qcut.
Cutoffs are set once from all the data. sem = standard error over --blocks contiguous
blocks, each solved with its own MBAR.

Output: <analysis>/stability.csv
"""
import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from analyze_remd import KB, KJ2KCAL, Reweighter, peak, read_energies  # noqa: E402


def dg(rw, Q, T, qcut):
    """(P_N, dG in kcal/mol). Both populations are summed directly, so a tiny P_U is not
    lost to rounding in 1 - P_N."""
    w = rw.weights(T)
    pn, pu = w[Q > qcut].sum(), w[Q <= qcut].sum()
    return pn, (-KB * T * np.log(pn / pu) * KJ2KCAL if pn > 0 and pu > 0 else np.nan)


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--data', required=True, help='folder with remd_energies.dat')
    p.add_argument('--analysis', required=True, help='folder with Q_repNN.npy')
    p.add_argument('--temps', type=float, nargs='+', default=[298.0, 310.0])
    p.add_argument('--qcut', type=float, nargs='*', default=[0.4, 0.5, 0.6, 0.7])
    p.add_argument('--equil-frac', type=float, default=0.1)
    p.add_argument('--blocks', type=int, default=5)
    a = p.parse_args()

    ladder, U = read_energies(Path(a.data) / 'remd_energies.dat')
    Q = np.array([np.load(Path(a.analysis) / f'Q_rep{k:02d}.npy')
                  for k in range(len(ladder))]).T
    assert Q.shape == U.shape
    n0 = int(a.equil_frac * len(U))
    U, Q = U[n0:], Q[n0:]

    def solve(idx):
        return (Reweighter(ladder, [U[idx, k] for k in range(len(ladder))]),
                np.concatenate([Q[idx, k] for k in range(len(ladder))]))

    rw, Qp = solve(np.arange(len(U)))
    grid = np.arange(ladder[0], ladder[-1], 0.5)
    tm0 = grid[np.argmax(rw.cv_curve(grid, Qp)[0])]
    fine = np.arange(tm0 - 2, tm0 + 2, 0.1)
    tm, _ = peak(fine, rw.cv_curve(fine, Qp)[0])

    # P(Q) at Tm on the discrete Q values -> median and barrier
    qv, inv = np.unique(Qp, return_inverse=True)
    pq = np.bincount(inv, weights=rw.weights(tm))
    q_med = qv[np.searchsorted(np.cumsum(pq), 0.5)]
    smooth = np.convolve(pq, np.ones(5) / 5, mode='same')
    mid = (qv > 0.35) & (qv < 0.75)
    q_bar = qv[mid][np.argmin(smooth[mid])]
    cuts = [('median', q_med), ('barrier', q_bar)] + [('fixed', q) for q in a.qcut]

    blocks = [solve(b) for b in np.array_split(np.arange(len(U)), a.blocks)]
    print(f'{a.data}: Tm (Cv peak) = {tm:.2f} K, {len(U)} frames/rung')
    rows = []
    for name, qc in cuts:
        for T in a.temps + [tm]:
            pn, g = dg(rw, Qp, T, qc)
            b = np.array([dg(r, q, T, qc)[1] for r, q in blocks])
            sem = b.std(ddof=1) / np.sqrt(len(b))
            rows.append((T, name, qc, pn, g, sem))
            print(f'  {name:8s} Qcut={qc:.3f}  T={T:6.1f}  P_N={pn:.6f}  '
                  f'dG={g:7.2f} +- {sem:.2f} kcal/mol')

    # check: direct counting at the simulated temperatures, no reweighting
    print('  direct count vs MBAR at ladder temperatures (barrier cutoff):')
    for k, T in enumerate(ladder):
        n_u = int((Q[:, k] <= q_bar).sum())
        f = 1 - n_u / len(Q)
        g = -KB * T * np.log(f / (1 - f)) * KJ2KCAL if 0 < f < 1 else np.nan
        print(f'    T={T:6.1f}  unfolded frames={n_u:6d}  count={g:6.2f}  '
              f'MBAR={dg(rw, Qp, T, q_bar)[1]:6.2f}')

    with open(Path(a.analysis) / 'stability.csv', 'w') as fh:
        fh.write('T_K,cutoff,Q_cut,P_N,dG_kcal_mol,sem\n')
        for T, name, qc, pn, g, sem in rows:
            fh.write(f'{T:.2f},{name},{qc:.4f},{pn:.8f},{g:.4f},{sem:.4f}\n')


if __name__ == '__main__':
    main()
