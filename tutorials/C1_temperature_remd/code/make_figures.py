#!/usr/bin/env python3
"""
make_figures.py -- draw every figure of this tutorial from example_data/.

    python code/make_figures.py

Reads example_data/{scratch,openmmtools}.npz; writes img/*.png and prints the numbers
quoted in the tutorial. Figures 1-8 use the scratch run; figure 9 compares both.
"""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent.parent
from analyze_remd import KB, KJ2KCAL, Reweighter, peak
from stability_mbar import dg

FIG = HERE / 'img'


def load(route):
    """Temperatures, U (kJ/mol), Q, walkers and swap acceptance of one route."""
    d = np.load(HERE / f'example_data/{route}.npz')
    return (d['T'], d['U_centi_kJ'] / 100, d['n_formed'] / d['n_native'],
            d['walkers'].astype(int), d['acceptance'])


FIG.mkdir(exist_ok=True)

INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
BLUE, ORANGE, AQUA = '#257de0', '#f47230', '#00b894'
RAMP = ['#84b9f3', '#6aabf1', '#519ced', '#338ced', '#257de0',
        '#2370cd', '#1b64be', '#1757ac', '#0f4a96', '#0e3d7e']      # cold -> hot
plt.rcParams.update({
    'font.size': 10, 'axes.edgecolor': AXIS, 'axes.labelcolor': INK2, 'text.color': INK,
    'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False,
    'axes.spines.right': False, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.8,
    'axes.axisbelow': True, 'axes.titlesize': 11, 'axes.titlelocation': 'left',
    'lines.linewidth': 2, 'legend.frameon': False, 'savefig.dpi': 170})


def save(fig, name):
    fig.tight_layout()
    fig.savefig(FIG / name)
    plt.close(fig)


# ---------------------------------------------------------------- data + MBAR
T, Uall, Qall, W, acc = load('scratch')
K = len(T)
U, Q = Uall[len(Uall) // 10:], Qall[len(Qall) // 10:]


def solve(idx):
    return (Reweighter(T, [U[idx, k] for k in range(K)]),
            np.concatenate([Q[idx, k] for k in range(K)]))


def curve(rw, Qp, grid):
    cv, um, qm = rw.cv_curve(grid, Qp)
    return cv * KJ2KCAL, um * KJ2KCAL, qm


rw, Qp = solve(np.arange(len(U)))
grid = np.arange(T[0], T[-1] + 1e-9, 0.5)
cv, um, qm = curve(rw, Qp, grid)
fine = np.arange(grid[cv.argmax()] - 2, grid[cv.argmax()] + 2, 0.1)
Tm = peak(fine, rw.cv_curve(fine, Qp)[0])[0]
qv, inv = np.unique(Qp, return_inverse=True)


def pq(temp):
    return np.bincount(inv, weights=rw.weights(temp))


p_tm = pq(Tm)
cdf = np.cumsum(p_tm)
Qmed = qv[np.searchsorted(cdf, 0.5)]
mid = (qv > 0.35) & (qv < 0.75)
Qmin = qv[mid][np.argmin(np.convolve(p_tm, np.ones(5) / 5, mode='same')[mid])]
print(f'Tm={Tm:.2f}  Qmed={Qmed:.3f}  Qmin={Qmin:.3f}  cdf(Qmin)={cdf[qv <= Qmin][-1]:.3f}')

# ---------------------------------------------------------------- 1 energy overlap
fig, ax = plt.subplots(figsize=(7.4, 3.8))
bins = np.linspace(U.min(), U.max(), 160) * KJ2KCAL
for k in range(K):
    h, e = np.histogram(U[:, k] * KJ2KCAL, bins=bins, density=True)
    c = (e[1:] + e[:-1]) / 2
    ax.plot(c, h, color=RAMP[k], lw=1.8)
    shift = {0: (0, 5), 3: (22, 2), 4: (30, -2), 5: (-22, 2), 9: (0, 5)}     # labelled rungs
    if k in shift:
        i = h.argmax()
        ax.annotate(f'{T[k]:.0f} K', (c[i], h[i]), xytext=shift[k],
                    textcoords='offset points', ha='center', color=INK, fontsize=9)
ax.set(xlabel='Potential energy (kcal/mol)', ylabel='Probability density',
       title='Energies at neighbouring temperatures must overlap')
ax.set_ylim(0, ax.get_ylim()[1] * 1.06)
save(fig, '01_energy_overlap.png')

# ---------------------------------------------------------------- 2 Q time series
fig, axs = plt.subplots(3, 1, figsize=(7.4, 5), sharex=True, sharey=True)
for ax, k in zip(axs, (0, 4, 9)):
    ax.plot(np.arange(len(Qall))[::50] / 1000, Qall[::50, k], '.', ms=2, color=BLUE)
    ax.set_title(f'{T[k]:.0f} K')
    ax.set_ylim(0, 1)
    ax.axvspan(0, len(Qall) / 1e4, color='#efefef', zorder=0)
axs[0].text(5, 0.08, 'discarded', ha='center', color=INK2, fontsize=9)
axs[1].set_ylabel('Q, fraction of native contacts')
axs[2].set_xlabel('Exchange cycle (thousands)')
save(fig, '02_q_timeseries.png')

# ---------------------------------------------------------------- 3 exchange + walker
pos = np.argsort(W, axis=1)                       # rung occupied by each walker
trips = []
for w in range(K):
    s = pos[:, w]
    e = s[(s == 0) | (s == K - 1)]
    e = e[np.r_[True, e[1:] != e[:-1]]]
    trips.append((len(e) - 1) // 2)
print('round trips per walker', trips, 'total', sum(trips))
print('acceptance', acc)
fig, axs = plt.subplots(1, 2, figsize=(9.6, 3.8), gridspec_kw={'width_ratios': [1, 1.25]})
ax = axs[0]
y = np.arange(K - 1)
ax.barh(y, acc, height=0.62, color=BLUE)
for i, v in enumerate(acc):
    ax.text(v + 0.015, i, f'{v:.2f}', va='center', fontsize=9)
ax.set_yticks(y, [f'{T[i]:.0f}–{T[i + 1]:.0f} K' for i in y])
ax.grid(axis='y', visible=False)
ax.set(xlim=(0, 0.9), xlabel='Fraction of swaps accepted', title='Swap acceptance')
ax = axs[1]
w = int(np.argmax(trips))
ax.plot(np.arange(len(W))[::100] / 1000, T[pos[::100, w]], color=BLUE, lw=0.8)
ax.axhline(Tm, color=INK2, lw=1, ls='--')
ax.text(100.8, Tm, '$T_m$', va='center', color=INK)
ax.set(xlabel='Exchange cycle (thousands)', ylabel='Temperature visited (K)',
       title=f'One replica ({trips[w]} round trips)', xlim=(0, 100))
save(fig, '03_exchange.png')

# ---------------------------------------------------------------- 4 Cv, <U>, <Q>
fig, axs = plt.subplots(3, 1, figsize=(7.4, 7.2), sharex=True,
                        gridspec_kw={'height_ratios': [1.6, 1, 1]})
for ax, yv, lab in zip(axs, (cv, um, qm),
                       (r'$C_v$ (kcal/mol/K)', r'$\langle U\rangle$ (kcal/mol)',
                        r'$\langle Q\rangle$')):
    ax.plot(grid, yv, color=BLUE)
    ax.axvline(Tm, color=INK2, lw=1, ls='--')
    ax.set_ylabel(lab)
axs[1].plot(T, U.mean(0) * KJ2KCAL, 'o', ms=6, color=ORANGE, mec='white',
            label='direct average of each simulation')
axs[2].plot(T, Q.mean(0), 'o', ms=6, color=ORANGE, mec='white')
axs[1].plot([], [], color=BLUE, label='MBAR')
axs[1].legend(loc='upper left', fontsize=9)
axs[0].plot(Tm, cv.max(), 'o', ms=8, color=BLUE, mec='white')
axs[0].annotate(f'$T_m$ = {Tm:.1f} K', (Tm, cv.max()), xytext=(12, -4),
                textcoords='offset points')
axs[0].set_title('Heat capacity peaks where energy and Q change fastest')
axs[2].set_xlabel('Temperature (K)')
save(fig, '04_heat_capacity.png')

# ---------------------------------------------------------------- 5 P(Q) vs T
dens = 1 / np.diff(qv).mean()                     # probability -> density
fig, axs = plt.subplots(1, 3, figsize=(9.6, 3.2), sharey=True)
for ax, t, name in zip(axs, (298.0, Tm, 350.0), ('folded', 'both states', 'unfolded')):
    y = pq(t) * dens
    ax.fill_between(qv, y, color=BLUE, alpha=0.15, lw=0)
    ax.plot(qv, y, color=BLUE)
    ax.set_title(f'{t:.0f} K: {name}')
    ax.set(xlabel='Q', xlim=(0, 1))
axs[0].set_ylabel('P(Q)')
axs[0].set_ylim(0)
save(fig, '05_pq_temperatures.png')

# ---------------------------------------------------------------- 6 cutoff choice
fig, axs = plt.subplots(2, 1, figsize=(7.4, 5.8), sharex=True)
y = p_tm * dens
axs[0].plot(qv, y, color=BLUE)
axs[1].plot(qv, cdf, color=BLUE)
axs[1].axhline(0.5, color=AXIS, lw=1)
for ax in axs:
    ax.axvline(Qmed, color=ORANGE, lw=1.6, ls='--')
    ax.axvline(Qmin, color=AQUA, lw=1.6)
axs[0].set_ylim(0, y.max() * 1.22)
axs[0].text(Qmed - 0.012, y.max() * 1.14, f'median, Q = {Qmed:.2f}', ha='right')
axs[0].text(Qmin + 0.012, y.max() * 1.14, f'minimum, Q = {Qmin:.2f}', ha='left')
axs[0].text(0.23, y.max() * 0.30, 'unfolded', ha='center', color=INK2)
axs[0].text(0.80, y.max() * 0.30, 'folded', ha='center', color=INK2)
axs[0].set(ylabel='P(Q) at $T_m$', title='Two ways to separate folded from unfolded')
axs[1].set(xlabel='Q, fraction of native contacts', ylabel='Cumulative probability',
           xlim=(0, 1), ylim=(0, 1.02))
save(fig, '06_cutoff.png')

# ---------------------------------------------------------------- 7 stability curve
tg = np.arange(285, 350.1, 1.0)
g = np.array([dg(rw, Qp, t, Qmin)[1] for t in tg])
fig, ax = plt.subplots(figsize=(7.4, 4))
ax.axhline(0, color=AXIS, lw=1)
ax.plot(tg, g, color=BLUE, label='MBAR')
tc, gc = [], []
for k in range(K):
    n_u = (Q[:, k] <= Qmin).sum()
    if 20 <= n_u <= len(Q) - 20 and tg[0] <= T[k] <= tg[-1]:
        tc.append(T[k])
        gc.append(-KB * T[k] * np.log((len(Q) - n_u) / n_u) * KJ2KCAL)
ax.plot(tc, gc, 'o', ms=8, color=ORANGE, mec='white', label='direct counting')
g298 = dg(rw, Qp, 298.0, Qmin)[1]
ax.plot(298, g298, 'o', ms=8, color=BLUE, mec='white')
ax.annotate(f'{g298:.1f} kcal/mol at 298 K', (298, g298), xytext=(10, -10),
            textcoords='offset points')
t0 = np.interp(0, g, tg)
ax.text(349.5, 0.15, 'unfolded favoured', ha='right', color=INK2, fontsize=9)
ax.text(349.5, -0.45, 'folded favoured', ha='right', color=INK2, fontsize=9)
ax.set(xlabel='Temperature (K)', ylabel=r'$\Delta G$ (kcal/mol)',
       title='Folding stability (cutoff at the minimum of P(Q))')
ax.legend(loc='upper left')
save(fig, '07_stability.png')
print(f'dG(298)={g298:.2f}  dG=0 at {t0:.1f} K')

# ---------------------------------------------------------------- 8 convergence
blocks = [solve(b) for b in np.array_split(np.arange(len(U)), 5)]
fig, axs = plt.subplots(1, 2, figsize=(9.6, 3.8))
ax, tms = axs[0], []
zoom = np.arange(315, 345.01, 0.25)
for r, q in blocks:
    c = curve(r, q, zoom)[0]
    tms.append(peak(zoom, c)[0])
    ax.plot(zoom, c, color='#9c9c9c', lw=1)
ax.plot([], [], color='#9c9c9c', lw=1, label='five time blocks')
ax.plot(zoom, curve(rw, Qp, zoom)[0], color=BLUE, label='all data')
ax.legend(loc='lower center', fontsize=9)
ax.set(xlabel='Temperature (K)', ylabel=r'$C_v$ (kcal/mol/K)', title='Is $T_m$ converged?')
tms = np.array(tms)
print('block Tm', tms.round(2), f'sem={tms.std(ddof=1) / 5 ** .5:.2f}')
ax = axs[1]
cuts = np.arange(0.35, 0.751, 0.025)
gq = np.array([dg(rw, Qp, 298.0, c)[1] for c in cuts])
ax.plot(cuts, gq, color=BLUE)
for c, col, name, ha, dx in ((Qmed, ORANGE, 'median', 'left', 10),
                             (Qmin, AQUA, 'minimum', 'left', 10)):
    v = dg(rw, Qp, 298.0, c)[1]
    ax.plot(c, v, 'o', ms=9, color=col, mec='white')
    ax.annotate(f'{name}: {v:.1f}', (c, v), xytext=(dx, -12), textcoords='offset points',
                ha=ha)
ax.set(xlabel='Folded/unfolded cutoff in Q', ylabel=r'$\Delta G$ at 298 K (kcal/mol)',
       title='How much does the cutoff matter?')
save(fig, '08_uncertainty.png')

# ---------------------------------------------------------------- 9 the two routes
_, U2all, Q2all, _, _ = load('openmmtools')
n0 = len(U2all) // 10
rw2 = Reweighter(T, [U2all[n0:, k] for k in range(K)])
Q2 = np.concatenate([Q2all[n0:, k] for k in range(K)])
fig, axs = plt.subplots(1, 2, figsize=(9.6, 3.8))
axs[0].plot(grid, cv, color=BLUE, label='scratch')
axs[0].plot(grid, curve(rw2, Q2, grid)[0], color=ORANGE, ls='--', label='openmmtools')
axs[0].set(xlabel='Temperature (K)', ylabel=r'$C_v$ (kcal/mol/K)', title='Heat capacity')
axs[0].legend(fontsize=9)
qv2, inv2 = np.unique(Q2, return_inverse=True)
axs[1].plot(qv, p_tm * dens, color=BLUE)
axs[1].plot(qv2, np.bincount(inv2, weights=rw2.weights(Tm)) / np.diff(qv2).mean(),
            color=ORANGE, ls='--')
axs[1].set(xlabel='Q, fraction of native contacts', ylabel='P(Q)', xlim=(0, 1),
           title=f'Distribution of Q at {Tm:.1f} K')
axs[1].set_ylim(0)
save(fig, '09_two_routes.png')
