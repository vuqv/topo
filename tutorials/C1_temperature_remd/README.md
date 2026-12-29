# Tutorial C.1: Temperature replica-exchange MD (T-REMD)

**Goal:** calculate a protein's heat capacity, melting temperature and folding stability from a temperature replica-exchange simulation, also called parallel tempering.

**Time:** a few seconds with the included data; about 5 minutes for a practice simulation; about 22 hours on 10 CPU cores for the full one.

**Prerequisite:** do [Tutorial A.1](A1_single_domain.md) first.

You will simulate a small protein at ten temperatures, then calculate:

- its **heat capacity** curve, C<sub>v</sub>(T)
- its **melting temperature**, T<sub>m</sub>
- its **folding stability**, ΔG, at 298 K

The protein is 1JO8, an SH3 domain of 58 residues. The model is TOPO's usual one-bead-per-residue model ([theory](../usage/model_theory.rst)).

![1JO8 at 298 K and at 400 K](img/00_two_states.png)

*The two states this tutorial counts: 12 frames each from ordinary simulations (15 ns) below and above the melting temperature. Q is the fraction of native contacts. Orange: helix. Blue: strands. Grey: the rest. These two runs are not part of the REMD data.*

**The answer you should reach:**

| Quantity | Value |
|---|---|
| T<sub>m</sub> | 330.2 ± 0.7 K |
| Maximum C<sub>v</sub> | 3.99 kcal/mol/K |
| ΔG at 298 K | −4.3 ± 0.1 kcal/mol (folded state favoured) |

There are **two ways to run the simulation**, and this tutorial covers both:

- **Route A, scratch:** a short REMD program written by hand.
- **Route B, openmmtools:** an established library.

They differ only in step 3. After that, the files and the analysis are the same.

The tutorial folder contains the programs, the input files and the data from two real runs of 100,000 cycles, one per route. Figures 1–8 use the scratch run.

---

## 0. The idea in one page

**The goal.** Stability is a population ratio. If the protein is folded 99.9% of the time, it is stable. So we need to know how often it is folded at a given temperature.

**The problem.** At 298 K, 1JO8 is unfolded less than 0.1% of the time. An ordinary simulation at 298 K could run for a very long time and hardly ever see it unfold.

**The solution has two parts.**

1. **REMD** (replica-exchange MD) runs copies of the protein at many temperatures and lets them swap. Hot copies unfold easily. Cold copies stay folded. Swapping lets every copy visit both states.
2. **MBAR** combines the data from *all* temperatures. It gives each saved frame a weight that says how much that frame counts at any temperature you choose, including ones you did not simulate.

**The workflow:**

```
structure → REMD at 10 temperatures → energy U and Q for every frame
            (Route A or B)
                                              │
                                            MBAR
                                              │
        ┌─────────────────────┬───────────────┴──────────────┐
   Cv(T) → Tm          P(Q) at Tm → cutoff        P_N at 298 K → ΔG
```

**Q** is the fraction of native contacts formed. Q near 1 means folded, and Q near 0 means unfolded.

---

## 1. Set up

You need TOPO installed ([installation](../modules/installation.rst)). The analysis and Route B need a few more packages:

```bash
conda install -c conda-forge pymbar matplotlib            # analysis
conda install -c conda-forge openmmtools mpi4py netcdf4   # Route B only
```

Work inside this tutorial's folder:

```bash
cd tutorials/C1_temperature_remd
export JAX_PLATFORMS=cpu        # avoids a harmless GPU error message from MBAR
```

| Path | What it is |
|---|---|
| `setup/` | input files for the simulation |
| `scratch/` | Route A: SLURM scripts for the full run and its analysis |
| `openmmtools/` | Route B: the same |
| `example_data/` | energies, Q and replica positions from both finished runs (one compressed file per route) |
| `code/simple_mbar.py` | the whole analysis in about 100 lines, for learning |
| `code/make_figures.py` | draws the figures on this page |
| `code/` (other files) | the programs used for real work |

Before using the job scripts, edit the account and partition at the top, and activate your Python environment where the comment says.

The trajectories are not included because they are large (about 0.7 GB per run). You only need them to recalculate Q.

> **No time to simulate?** Read steps 2–4, then start at step 5. The commands there use `example_data/`.

---

## 2. Prepare the input files

The model needs four files, all in `setup/`:

| File | Purpose |
|---|---|
| `1JO8.pdb` | native structure; defines which residues are in contact |
| `1JO8_stride.dat` | backbone hydrogen bonds, found by STRIDE |
| `1JO8_domain_topo.yaml` | strength of the native contacts (`nscale: 1.4`) |
| `md.ini` | time step, friction, output settings |

`nscale` multiplies the side-chain contact energies. A larger value makes the protein more stable.

### Hydrogen bonds: use `stride -h`

The hydrogen-bond file is made with:

```bash
cd setup
stride -h 1JO8.pdb > 1JO8_stride.dat
grep -c '^DNR' 1JO8_stride.dat       # must print 31, never 0
cd ..
```

The file is already in `setup/`, so you can skip this command if STRIDE is not installed.

> **Do not forget `-h`.** Without it, STRIDE writes no hydrogen bonds and the model is built without them, **with no warning**. For this protein, T<sub>m</sub> then comes out at 288 K instead of 330 K. Always check that the `DNR` count is not zero.

### Main simulation settings

| Setting | Value | Meaning |
|---|---|---|
| `dt` | 0.015 ps | time step (15 fs) |
| `tau_t` | 0.05 ps⁻¹ | friction of the Langevin thermostat |
| `nstxout`, `nstlog` | 3000 | save a frame every 3000 steps |

`nstxout` **must equal the exchange interval** used in step 3. Then every saved frame has exactly one matching energy, which MBAR needs.

---

## 3. Run REMD

### How a swap works

1. Run all ten copies for 3000 steps (45 ps), each at its own temperature.
2. Compare neighbouring temperatures, *i* and *j*. Accept a swap of their structures with probability

$$
p = \min\left(1,\; e^{(\beta_i-\beta_j)(U_i-U_j)}\right), \qquad \beta = \frac{1}{k_BT}
$$

3. Repeat. One round is called a **cycle**.

In words: the swap is always accepted if the colder simulation has the higher energy. Otherwise it is accepted only sometimes. This rule keeps the results at every temperature physically correct.

### Choosing the temperatures

We use ten temperatures from 280 to 400 K, spaced by a constant *ratio*:

`280.0  291.3  303.1  315.3  328.1  341.4  355.2  369.5  384.5  400.0 K`

- The range must extend well **below and above T<sub>m</sub>**, so both states are sampled.
- Neighbours must be close enough to **swap often** (checked in step 4).

### Choose a route

| | Route A: scratch | Route B: openmmtools |
|---|---|---|
| What it is | one readable script, `code/remd_scratch.py` | a library used by many groups, called from `code/remd_openmmtools.py` |
| Best for | learning, because you can read every step | standard methods, and extending to other kinds of exchange |
| Swaps tried each cycle | neighbouring temperatures only | many random pairs, at any distance |
| Runs in parallel with | threads in one program | MPI, one process per replica |
| Raw output | one trajectory per temperature | one large NetCDF file, which must be **exported** |

**New to REMD? Start with Route A.** (For minimal versions of both programs, see [`examples/`](https://github.com/vuqv/topo/tree/main/examples).) Follow one route from start to finish; do not mix their commands.

Both accept or reject swaps with the same physics, so both give correct results.

---

### Route A: scratch

**A1. Practice run** (about 4 minutes on 4 cores). Start in the tutorial folder:

```bash
mkdir practice_scratch && cd practice_scratch
export OPENMM_CPU_THREADS=1
python ../code/remd_scratch.py -f ../setup/md.ini \
    --tmin 280 --tmax 400 --nreplicas 10 \
    --exchange-interval 3000 --cycles 100 --seed 1 --threads 4
cd ..
```

| Option | Meaning |
|---|---|
| `--tmin`, `--tmax`, `--nreplicas` | lowest and highest temperature, and how many |
| `--exchange-interval` | MD steps between swap attempts |
| `--cycles` | number of rounds |
| `--seed` | seed for the random accept/reject decisions |
| `--threads` | how many copies run at the same time |

**A2. Full run** (about 22 hours on 10 cores):

```bash
cd scratch
sbatch run.sh
```

**A3. Output**, in `out/`:

| File | Contents |
|---|---|
| `remd_energies.dat` | potential energy (kJ/mol): one row per cycle, one column per temperature |
| `remd_rep00.dcd` … `remd_rep09.dcd` | structures at each temperature (00 = 280 K, 09 = 400 K) |
| `remd_walkers.dat` | which copy is at which temperature after each cycle |
| `remd_remd.log` | every swap attempt, with the acceptance of each pair at the end |

---

### Route B: openmmtools

**B1. Practice run** (about 5 minutes on 4 cores). Start in the tutorial folder:

```bash
mkdir practice_openmmtools && cd practice_openmmtools
export OPENMM_CPU_THREADS=1
mpirun --oversubscribe -np 4 python ../code/remd_openmmtools.py -f ../setup/md.ini \
    --tmin 280 --tmax 400 --nreplicas 10 \
    --exchange-interval 3000 --cycles 100 --checkpoint-interval 50
```

The options mean the same as in Route A, with two differences:

| Option | Meaning |
|---|---|
| `-np 4` | number of MPI processes; they share the ten copies between them |
| `--checkpoint-interval` | cycles between restart points |

`--oversubscribe` lets `mpirun` start more processes than your session has reserved. The full job does not need it.

**B2. Export.** openmmtools follows each *copy* as it changes temperature, but the analysis needs the data sorted by *temperature*. This sorting is called **demultiplexing**, or "demux":

```bash
python ../code/export_openmmtools.py out/remd_remd.nc --psf out/remd.psf -o out/demux
cd ..
```

**B3. Full run** (about 21 hours on 10 cores). The export runs automatically at the end:

```bash
cd openmmtools
sbatch run.sh
```

**B4. Output:**

| File | Contents |
|---|---|
| `out/remd_remd.nc` | everything, stored by copy |
| `out/remd_remd_checkpoint.nc` | restart information |
| `out/demux/remd_energies.dat`, `remd_rep00.dcd` …, `remd_walkers.dat` | the **same files as Route A** |

> **From here on, the two routes are the same.** Only the data folder differs: `out` for Route A and `out/demux` for Route B.

---

### For both routes

- **The practice run only checks that everything works. Its T<sub>m</sub> will be wrong.** When we analysed ours, we got about 358 K; the full run gives 330 K. Every copy starts folded, even at high temperature, and 100 cycles is too short for the hot copies to unfold properly. The protein therefore looks more stable than it really is.
- **The full run** is 100,000 cycles, or 4.5 μs at each temperature. If it stops at its time limit, it resubmits itself and continues from the last checkpoint.
- **Row *k* of the energy file belongs to frame *k* of each trajectory.** The analysis depends on this.

---

## 4. Check the simulation before analysing it

MBAR will always give you numbers, even from a bad simulation. Do these three checks first.

### Check 1: do neighbouring energies overlap?

![Energy distributions at the ten temperatures](img/01_energy_overlap.png)

> **Figure 1.** Potential energy distribution at each of the ten temperatures, from cold (light blue) to hot (dark blue). Five are labelled. Neighbouring curves overlap, and the 328 K curve has two peaks: folded on the left, unfolded on the right.

Each curve should overlap its neighbours. Without overlap, swaps fail and MBAR cannot connect the temperatures.

Look at 328 K: it has **two peaks**, one folded (low energy) and one unfolded (high energy). That is the sign of a temperature close to T<sub>m</sub>.

### Check 2: does the protein fold and unfold?

![Q over time at three temperatures](img/02_q_timeseries.png)

> **Figure 2.** Fraction of native contacts, Q, during the run at 280, 328 and 400 K. Each dot is one saved frame (every 50th is shown). The shaded first 10% is discarded as equilibration.

- **280 K:** always folded.
- **328 K:** jumps between folded and unfolded many times. This is what you want near T<sub>m</sub>.
- **400 K:** always unfolded. The very first points are still folded, because every copy *starts* folded.

That starting structure is why we **discard the first 10%** (10,000 cycles). This part is called equilibration.

### Check 3: do the copies move through all temperatures?

![Swap acceptance, and the path of one replica](img/03_exchange.png)

> **Figure 3.** **Left:** fraction of swaps accepted between each pair of neighbouring temperatures. **Right:** the temperature of one copy of the protein during the run; the dashed line marks T<sub>m</sub>. This is the copy with the *most* round trips (20). A typical copy made about 10, and the fewest was 8.

**Left: swap acceptance.** Route A prints it at the end of `remd_remd.log`. Aim for at least 0.2 for every pair. The lowest here is 0.28, next to T<sub>m</sub>. This is normal, because folded and unfolded energies are so different.

**Right: one copy's journey.** A **round trip** means going from the lowest temperature to the highest and back (or the reverse). The copy must reach **both ends**:

- `280 → 303 → 291 → 328 → 355 → 400 → 369 → 315 → 280` is **one round trip**.
- `280 → 303 → 328 → 315 → 280` is **not**, because it never reached 400 K.

At 400 K the protein unfolds, and at 280 K it folds. So each round trip usually gives a new, fairly independent folding event. This is the more important test. Good swap acceptance does not help if copies stay stuck on one side of T<sub>m</sub>.

| Run | Round trips | Verdict |
|---|---|---|
| Route A | 109 in total, at least 8 per copy | good |
| Route B | 100 in total, at least 7 per copy | good |

---

## 5. Combine all temperatures with MBAR

### What MBAR does

You have 10 simulations with 90,000 frames each. MBAR puts all 900,000 frames into **one pool**, then gives every frame *n* a weight at any temperature *T*:

$$
w_n(T) \;\propto\; \frac{e^{-\beta U_n}}{\sum_{k} N_k\, e^{\,f_k-\beta_k U_n}}
$$

- **Top:** how likely this energy is at the temperature you want (the Boltzmann factor).
- **Bottom:** how likely this frame was to appear in your ten simulations combined. Dividing by it corrects for frames that were easy to sample.
- **N<sub>k</sub>:** the number of frames from simulation *k*.
- **f<sub>k</sub>:** the free energy of simulation *k*, in units of k<sub>B</sub>T. These are the only unknowns. MBAR starts with a guess and repeats until they stop changing.

The weights add up to 1. Then the average of *any* quantity A, at *any* temperature, is a weighted sum:

$$
\langle A\rangle_T = \sum_n w_n(T)\,A_n
$$

**Everything else in this tutorial uses this one formula.**

> **Stay inside 280–400 K.** MBAR can fill in between your temperatures, but it cannot invent structures you never sampled.

> **What about WHAM?** WHAM solves the same problem, traditionally by sorting energies into bins. On this data, WHAM gives the same T<sub>m</sub> (330.2 K) and the same C<sub>v</sub> curve.

### Run the analysis

**To learn:** the short script does every step in plain numpy and takes a few seconds. Read it next to this tutorial; its steps are numbered.

```bash
python code/simple_mbar.py --data example_data/scratch.npz          # Route A data
python code/simple_mbar.py --data example_data/openmmtools.npz      # Route B data
```

Route A prints:

```
10 temperatures x 9000 frames = 90000 pooled frames
MBAR converged after 175 iterations (last change 9.5e-08)
Tm = 330.2 K, Cv max = 3.98 kcal/mol/K
minimum of P(Q) : Q_cut = 0.543, P_N(298 K) = 0.99926, dG = -4.26 kcal/mol
median of P(Q)  : Q_cut = 0.457, P_N(298 K) = 0.99968, dG = -4.77 kcal/mol
```

It uses every 10th frame to be fast, so its numbers differ very slightly from the full analysis.

**For real work,** after your own full run has finished:

```bash
cd scratch          # Route B: cd openmmtools
sbatch analyze.sh
```

This runs two programs on all the frames:

1. `analyze_remd.py` calculates Q for every frame, then C<sub>v</sub>, T<sub>m</sub> and P(Q).
2. `stability_mbar.py` calculates ΔG with error bars.

Results go to `analysis/`. Open `summary.txt` first, then `stability.csv`.

---

## 6. Heat capacity and Tm

The heat capacity tells you how much energy is needed to warm the system by one degree. It can be calculated from how much the energy *fluctuates*:

$$
C_v(T) = \frac{\langle U^2\rangle_T-\langle U\rangle_T^2}{k_BT^2}
$$

**Why does it peak?** Near T<sub>m</sub> the protein keeps jumping between folded (low energy) and unfolded (high energy). The energy therefore fluctuates most there. **T<sub>m</sub> is the temperature of the peak.**

![Heat capacity, average energy and average Q against temperature](img/04_heat_capacity.png)

> **Figure 4.** Heat capacity (top), average potential energy (middle) and average Q (bottom) against temperature. Blue lines: MBAR. Orange points: plain averages from each simulation, without MBAR. Dashed line: T<sub>m</sub>.

How to read it:

- **Top:** C<sub>v</sub> peaks at **330.2 K**. This is not one of the ten simulated temperatures. MBAR filled the gap between 328.1 and 341.4 K.
- **Middle and bottom:** the energy rises and Q falls most steeply at the same place.
- **The points lie on the lines.** This is a good test: where you *can* calculate an average directly, MBAR agrees.

This C<sub>v</sub> uses potential energy only. The kinetic part adds a constant, so it raises the curve but does not move the peak.

---

## 7. Separate folded from unfolded

To count folded and unfolded frames, you need a dividing value of Q. To choose it, look at the distribution of Q. MBAR gives it at any temperature: add up the weights of the frames at each value of Q.

![P(Q) at 298, 330 and 350 K](img/05_pq_temperatures.png)

> **Figure 5.** Distribution of Q at three temperatures, calculated with MBAR. None of the three was simulated directly. The protein is folded at 298 K, unfolded at 350 K, and a mixture of both near T<sub>m</sub>.

At 298 K almost everything is folded, and at 350 K almost everything is unfolded. Near T<sub>m</sub> **both peaks are visible**, so that is the best place to choose the cutoff.

![P(Q) at Tm with the two cutoffs, and the cumulative probability](img/06_cutoff.png)

> **Figure 6.** Choosing the cutoff between folded and unfolded at T<sub>m</sub>. **Top:** distribution of Q. **Bottom:** cumulative probability, which is the fraction of the population with Q at or below each value. Green line: minimum of P(Q). Orange dashed line: median, where the cumulative probability reaches 0.5 (grey line).

There are two common rules:

| Rule | How it works | Cutoff for 1JO8 |
|---|---|---|
| **Minimum** (green) | the lowest point between the two peaks | Q = 0.54 |
| **Median** (orange, dashed) | where the *cumulative* probability reaches 0.5 | Q = 0.46 |

**We recommend the minimum.** It separates the two groups where there are fewest frames, so few are misclassified.

The median rule assumes that exactly half the protein is folded at T<sub>m</sub>. That is only approximately true: here, 55% of the population is below the minimum. To reach exactly 50%, the median has to move onto the side of the unfolded peak.

Whichever rule you choose, say which one you used.

---

## 8. Folding stability

Now choose the temperature you care about, for example 298 K.

1. Get the MBAR weights at 298 K.
2. Add up the weights of the folded frames (Q above the cutoff). This is P<sub>N</sub>.
3. The rest is unfolded: P<sub>U</sub> = 1 − P<sub>N</sub>.
4. Convert the ratio to a free energy:

$$
\Delta G(T) = -k_BT\,\ln\frac{P_N}{P_U}
$$

**Worked example for 1JO8 at 298 K:**

- P<sub>N</sub> = 0.999264, so P<sub>U</sub> = 0.000736
- k<sub>B</sub>T = 0.0019872 × 298 = 0.592 kcal/mol
- ΔG = −0.592 × ln(0.999264 / 0.000736) = **−4.27 kcal/mol**

**The sign:** negative means folded is favoured, and zero means 50/50. Some papers define ΔG the other way round (unfolding), so check before comparing.

![Stability against temperature](img/07_stability.png)

> **Figure 7.** Folding stability against temperature, with the cutoff at the minimum of P(Q). Blue line: MBAR. Orange points: counting frames directly at the simulated temperatures. Blue point: the value at 298 K. Below zero, the folded state is favoured.

- Counting and MBAR agree.
- Counting becomes unreliable when one state is rare. At 291 K only 22 of 90,000 frames are unfolded, so that point is noisier.
- ΔG crosses zero at 329.4 K, less than 1 K from the C<sub>v</sub> peak. Two different methods agreeing this well suggests that 1JO8 behaves roughly as a two-state folder.

---

## 9. How sure are you?

A number without an error bar is not finished. There are two separate questions.

![Cv from five time blocks, and stability against cutoff](img/08_uncertainty.png)

> **Figure 8.** Two kinds of uncertainty. **Left:** heat capacity from five separate blocks of the run (grey) and from all the data (blue). **Right:** ΔG at 298 K for different choices of the cutoff; the dots mark the two rules from step 7.

### Is there enough data? (left)

Cut the run into five blocks of time and repeat the *whole* analysis on each one. The spread between blocks gives the error:

$$
\text{standard error} = \frac{\text{standard deviation of the block results}}{\sqrt{\text{number of blocks}}}
$$

The block values of T<sub>m</sub> range from 328.3 to 332.1 K, which gives **330.2 ± 0.7 K**. For ΔG at 298 K, the same method gives **−4.27 ± 0.07 kcal/mol**.

### Does the answer depend on your choices? (right)

More data does not fix this kind of uncertainty. Moving the cutoff from the minimum to the median changes ΔG from −4.3 to −4.8 kcal/mol. That is **much larger than the statistical error**, so always report your cutoff.

### A good extra test

Repeat the run with a different program, random seed or starting structure. Step 10 does this with the two routes. The strongest version of this test starts from *unfolded* structures.

### What these numbers do not tell you

They describe **this model** with `nscale = 1.4`. They are not a prediction of the experimental T<sub>m</sub> or ΔG. A small statistical error means the simulation is well sampled, not that the model is right.

---

## 10. Compare the two routes

Running both is a good test, because the swapping is done by two independent programs.

![Heat capacity and P(Q) from both routes](img/09_two_routes.png)

> **Figure 9.** Results from Route A (scratch, blue) and Route B (openmmtools, orange dashed). **Left:** heat capacity. **Right:** distribution of Q at 330.2 K. The curves almost coincide.

| | A: scratch | B: openmmtools |
|---|---|---|
| T<sub>m</sub> | 330.2 ± 0.7 K | 330.1 ± 0.2 K |
| Maximum C<sub>v</sub> | 3.99 kcal/mol/K | 3.96 kcal/mol/K |
| Cutoff (minimum of P(Q)) | Q = 0.54 | Q = 0.56 |
| ΔG at 298 K, that cutoff | −4.27 ± 0.07 kcal/mol | −4.18 ± 0.03 kcal/mol |
| ΔG at 298 K, same cutoff (Q = 0.50) | −4.45 ± 0.07 kcal/mol | −4.41 ± 0.03 kcal/mol |
| Lowest swap acceptance | 0.28 | 0.26 |
| Round trips | 109 | 100 |
| Time on 10 cores | 21.7 h | 20.9 h |

The results agree within their errors. Do not conclude that one route is more precise: an error bar from only five blocks is itself uncertain.

This test has limits. Both routes use the same model and start from the same folded structure, so it cannot reveal a mistake in the model, such as missing hydrogen bonds.

---

## 11. Common problems

| What you see | Likely cause | What to do |
|---|---|---|
| T<sub>m</sub> is far too low | hydrogen bonds missing from the model | check `grep -c '^DNR'`; rerun `stride -h` |
| T<sub>m</sub> differs a lot between time blocks | run too short | run longer; discard more at the start |
| Swap acceptance below 0.2 for one pair | temperatures too far apart, often near T<sub>m</sub> | add temperatures there |
| Good acceptance but few round trips | copies stuck on one side of T<sub>m</sub> | add temperatures near T<sub>m</sub>; run longer |
| C<sub>v</sub> peak at the edge of the range | T<sub>m</sub> is outside your temperatures | change `--tmin` or `--tmax` |
| P(Q) at T<sub>m</sub> has no clear minimum | not a two-state folder | do not force a two-state ΔG |
| `mpirun`: not enough slots (Route B) | fewer job slots than processes | add `--oversubscribe`, or request more tasks |
| `nstxout != exchange interval` warning | frames and energies do not match up | make them equal in `md.ini` and rerun |
| JAX/CUDA error text in the log | MBAR looked for a GPU | harmless if the results are written; set `JAX_PLATFORMS=cpu` |

### Exercises

1. Run `simple_mbar.py` with `--temp 310`. Is the protein more or less stable than at 298 K? *(Answer: less, about −2.8 kcal/mol.)*
2. Run it with `--skip 0`. Does keeping the first 10% change T<sub>m</sub>?
3. Analyse your practice run with `analyze_remd.py`, and compare its T<sub>m</sub> with 330 K:

```bash
cd practice_scratch             # Route B: cd practice_openmmtools
python ../code/analyze_remd.py --data out --psf out/remd.psf --ref ../setup/1JO8.pdb \
    --domain ../setup/1JO8_domain_topo.yaml --out analysis
                                # Route B: use --data out/demux
```

---

## 12. Glossary

| Term | Meaning |
|---|---|
| **Replica (walker)** | one copy of the protein, moving between temperatures |
| **Temperature ladder** | the list of simulated temperatures |
| **Cycle** | one round of MD followed by swap attempts |
| **Round trip** | a replica going from one end of the ladder to the other and back |
| **U** | potential energy of a frame |
| **Q** | fraction of native contacts formed. A contact is a pair of residues more than 3 apart in sequence, with heavy atoms within 4.5 Å in the native structure. It counts as formed when the Cα–Cα distance is at most 1.2 times the native one |
| **β** | 1 / (k<sub>B</sub>T) |
| **Reweighting** | calculating averages at one temperature from frames sampled at others |
| **MBAR** | multistate Bennett acceptance ratio, the reweighting method used here |
| **WHAM** | weighted histogram analysis method, an older relative of MBAR |
| **T<sub>m</sub>** | melting temperature, here the peak of C<sub>v</sub> |
| **P<sub>N</sub>, P<sub>U</sub>** | probability of being folded (native) or unfolded |
| **ΔG** | folding free energy; negative means folded is favoured |

## Further reading

- REMD: Sugita & Okamoto (1999), *Chem. Phys. Lett.* 314, 141–151.
- MBAR: Shirts & Chodera (2008), *J. Chem. Phys.* 129, 124105.
- WHAM: Kumar et al. (1992), *J. Comput. Chem.* 13, 1011–1021.
