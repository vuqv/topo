#!/usr/bin/env python3
"""
simple_mbar.py -- MBAR, Cv, Tm, P(Q) and folding stability in plain numpy.

A teaching script: every step of the tutorial in the order it is explained, with no
MBAR library. Use analyze_remd.py and stability_mbar.py for real work.

    python code/simple_mbar.py --data example_data/scratch.npz          # included data
    python code/simple_mbar.py --data scratch/out --qdir scratch/analysis   # your own run
"""
import argparse
from pathlib import Path

import numpy as np

KB = 0.0083144626            # Boltzmann constant, kJ/mol/K
KCAL = 4.184                 # kJ per kcal

p = argparse.ArgumentParser()
p.add_argument('--data', required=True, help='example .npz file, or folder with remd_energies.dat')
p.add_argument('--qdir', help='folder with Q_repNN.npy (not needed for an .npz file)')
p.add_argument('--skip', type=int, default=10000, help='first frames to discard')
p.add_argument('--stride', type=int, default=10, help='use every n-th frame')
p.add_argument('--temp', type=float, default=298.0, help='temperature for dG (K)')
a = p.parse_args()


def logsumexp(x, axis):
    """log(sum(exp(x))) without overflow."""
    m = x.max(axis=axis, keepdims=True)
    return (m + np.log(np.exp(x - m).sum(axis=axis, keepdims=True))).squeeze(axis)


# ---- STEP 1: read the data ------------------------------------------------------
# T_k: simulated temperatures; U and Q: one row per frame, one column per temperature
if a.data.endswith('.npz'):
    d = np.load(a.data)
    T_k, U, Q = d['T'], d['U_centi_kJ'] / 100, d['n_formed'] / d['n_native']
else:
    path = Path(a.data) / 'remd_energies.dat'
    with open(path) as fh:
        header = next(line for line in fh if line.startswith('# ladder'))
    T_k = np.array(header.split(':')[1].split(), float)
    U = np.loadtxt(path)[:, 1:]
    Q = np.column_stack([np.load(Path(a.qdir) / f'Q_rep{k:02d}.npy') for k in range(len(T_k))])
K = len(T_k)
U, Q = U[a.skip::a.stride], Q[a.skip::a.stride]
N_k = np.full(K, len(U))                                         # frames per temperature
U, Q = U.ravel(), Q.ravel()                                      # pool ALL frames
beta_k = 1 / (KB * T_k)
print(f'{K} temperatures x {N_k[0]} frames = {len(U)} pooled frames')

# ---- STEP 2: solve the MBAR equations for the free energies f_k --------------------
# f_k = -ln sum_n exp(-beta_k U_n) / D_n ,  D_n = sum_j N_j exp(f_j - beta_j U_n)
minus_bU = -beta_k[:, None] * U[None, :]                         # shape (K, n_frames)
f_k = np.zeros(K)
for iteration in range(1, 2001):
    log_D = logsumexp(np.log(N_k)[:, None] + f_k[:, None] + minus_bU, axis=0)
    f_new = -logsumexp(minus_bU - log_D, axis=1)
    f_new -= f_new[0]                                            # only differences matter
    change = np.abs(f_new - f_k).max()
    f_k = f_new
    if change < 1e-7:
        break
print(f'MBAR converged after {iteration} iterations (last change {change:.1e})')
log_D = logsumexp(np.log(N_k)[:, None] + f_k[:, None] + minus_bU, axis=0)


def weights(T):
    """Weight of every pooled frame at temperature T (the weights sum to 1)."""
    log_w = -U / (KB * T) - log_D
    return np.exp(log_w - logsumexp(log_w, axis=0))


# ---- STEP 3: Cv(T) from energy fluctuations; Tm is its peak ------------------------
T_grid = np.arange(T_k[0], T_k[-1], 0.1)
Cv = np.empty(len(T_grid))
for i, T in enumerate(T_grid):
    w = weights(T)
    U_mean = np.sum(w * U)
    Cv[i] = np.sum(w * (U - U_mean) ** 2) / (KB * T ** 2)
Tm = T_grid[np.argmax(Cv)]
print(f'Tm = {Tm:.1f} K, Cv max = {Cv.max() / KCAL:.2f} kcal/mol/K')

# ---- STEP 4: P(Q) at Tm, and two ways to choose the folded/unfolded cutoff ---------
q_values, which = np.unique(Q, return_inverse=True)              # Q is discrete
P_Q = np.bincount(which, weights=weights(Tm))                    # sums to 1
Q_median = q_values[np.searchsorted(np.cumsum(P_Q), 0.5)]
smooth = np.convolve(P_Q, np.ones(5) / 5, mode='same')
middle = (q_values > 0.35) & (q_values < 0.75)                   # look between the peaks
Q_minimum = q_values[middle][np.argmin(smooth[middle])]

# ---- STEP 5: populations and stability at the temperature you want -----------------
w = weights(a.temp)
for name, cut in (('minimum of P(Q)', Q_minimum), ('median of P(Q)', Q_median)):
    P_N, P_U = w[Q > cut].sum(), w[Q <= cut].sum()
    dG = -KB * a.temp * np.log(P_N / P_U) / KCAL
    print(f'{name:16s}: Q_cut = {cut:.3f}, P_N({a.temp:.0f} K) = {P_N:.5f}, '
          f'dG = {dG:.2f} kcal/mol')
