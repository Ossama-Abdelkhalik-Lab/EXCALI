# ExCALI vs ExCALI_v0 vs ivLam

Elliptic single-revolution Lambert problems.

## Files

| File | Content |
|---|---|
| `excali.F90` | ExCALI (one source; `-DEXCALI_VECTOR` gives the vectorized build) |
| `exact_v1.F90` | ExCALI_v0 (code as received 2026-10-19; `-DEXACT_STANDALONE` adds the benchmark interface) |
| `ivLam/` | ivLam runtime (`ivLamRuntimeV2p50_739981p74401.f90`, unchanged) + coefficient file |
| `benchmark.f90` | speed, \|dV1\| percentiles (50/90/99/99.9/99.99%), error histograms; `sweep` mode: time per solution vs problems per call (Q = 1 ... 5M) |
| `generate_data.f90` | test-data generator (build line in its header) |
| `plot_results.py` | `results/error_histogram.png`, `results/vector_size.png` |
| `run.sh` | build and run everything: `bash run.sh`, then `python plot_results.py` |
| `EXCALI_documentation.tex` / `.pdf` | full documentation (method, interface, results, build/run) |
| `results/` | created by `run.sh`: `data/` (raw outputs, prefix `excali_` or `v1_`) and the two figures |

- Test data: `../fortranInterface/datalambert_fortran.bin`. Single thread (`OMP_NUM_THREADS=1`).
- Builds:
  - serial: `-O3 -fno-tree-vectorize -fno-tree-slp-vectorize`
  - vectorized: `-O3 -march=native -fno-trapping-math -DEXCALI_VECTOR`

## Calling ExCALI

```fortran
use excali, only: dp, excali_solve
call excali_solve(R1, R2, dt, mu, H, V1, V2, Q)
```

| Argument | In/out | Meaning |
|---|---|---|
| `R1(3,Q)`, `R2(3,Q)` | in | start and end positions |
| `dt(Q)` | in | times of flight |
| `mu` | in | gravitational parameter |
| `H(3,Q)` | in | direction of motion of each problem: any vector on the side of the orbit normal (only the sign of (R1 × R2) · H is used) |
| `V1(3,Q)`, `V2(3,Q)` | out | velocities at start and end; NaN when a problem has no solution |
| `Q` | in | number of problems |

ExCALI_v0 (`-DEXACT_STANDALONE`) has the same interface as `exact_v1_solve` in module `exact_v1`.

## How to run

Git Bash / MSYS2 terminal with gfortran; Python with matplotlib for the figures.

**1. Make the test data once** (10M problems, 1.1 GB, a few seconds), in `../fortranInterface`:

```bash
mkdir -p ../fortranInterface
gfortran -O2 -fopenmp -fwrapv generate_data.f90 -o ../fortranInterface/gen.exe
cd ../fortranInterface && ./gen.exe && cd -
```

**2. Build and run all benchmarks** (several minutes), from this folder:

```bash
bash run.sh          # both solvers
bash run.sh excali     # ExCALI only
bash run.sh v1       # ExCALI_v0 only
```

For each solver and build (serial, vectorized): compiles `build/<solver>_<ser|vect>/benchmark.exe`, runs the 5M-problem benchmark 3 times, then the vector-size sweep. Outputs in `results/data/`:

| File | Content |
|---|---|
| `<solver>_bench_<ser\|vect>_<1\|2\|3>.txt` | times, \|dV1\| percentiles (`PCT` lines), refused-case counts |
| `<solver>_hist_<ser\|vect>.csv` | error histograms |
| `<solver>_bad_cases_<ser\|vect>.txt` | refused / failed problems |
| `<solver>_sweep_<ser\|vect>.csv` | ns per solution vs problems per call |

**3. Make the figures** (needs both excali and v1 results):

```bash
python plot_results.py   # -> results/error_histogram.png, results/vector_size.png
```

**Optional: run one benchmark by hand** (after `run.sh` has built it):

```bash
OMP_NUM_THREADS=1 build/excali_vect/benchmark.exe 100000 ivLam/ivLamTree_20210202_160219_i2d8.bin
OMP_NUM_THREADS=1 build/excali_vect/benchmark.exe sweep 100000 ivLam/ivLamTree_20210202_160219_i2d8.bin
```

## Methods

**ExCALI**
1. Guess z from a 64 x 32 lookup table (Taylor step near z = 0).
2. One precomputed thin rectangle (height 1e-7) around the guess, upper half only; 8 Gauss-Legendre points on the top edge + 1 per side; root = ratio of two weighted sums.
3. One Newton correction; retry on the correct rectangle if the guess picked the wrong one.
4. Refuses the same 1,606 problems as ivLam (dt below the parabolic time); 180 deg fix for A.

**ExCALI_v0**
1. Coarse half circle, center 2π², radius 19.5 (covers z = 0.24 ... 39.24), 17 points.
2. Fine half circle around the coarse root, radius ≤ 2, 9 points, complex sin/sinh/cos/cosh.
3. One complex-step Newton correction.

No lookup table, no retry, no check that the root lies inside the contour; OpenMP parallel loop (run here with 1 thread).

**ivLam**: Russell's interpolation tree + corrections (reference).

## Accuracy

\|dV1\|, 4,988,570 problems that ivLam solves (info = 0). 99.9th percentile, median in parentheses.

| Solver | serial build | vectorized build |
|---|---|---|
| ExCALI | **3.75e-13** (2.99e-16) | **3.72e-13** (2.83e-16) |
| ExCALI_v0 | 1.69e-01 (5.58e-16) | 1.69e-01 (5.14e-16) |
| ivLam | 6.49e-13 (3.31e-16) | 6.31e-13 (3.16e-16) |

- ExCALI_v0: 1% of problems have error above 1.4e-5, 0.1% above 0.17.
- Refused problems: ExCALI 1,606 (same set as ivLam); ExCALI_v0 0 (returns values for the 1,606 problems ivLam refuses, errors 0.15 to Infinity).

## Speed

5M problems in one call, ns per problem, median of 3 runs; ivLam timed in the same runs.

| Solver | serial | vectorized |
|---|---|---|
| ExCALI | **98.8** | **42.6** |
| ExCALI_v0 | 918.3 | 871.4 |
| ivLam | ~140 | ~145 |

- ExCALI vs ivLam: 1.5x faster serial, 3.5x faster vectorized
- ExCALI_v0 vs ivLam: 6.5x slower serial, 6.0x slower vectorized
- ExCALI vs ExCALI_v0: 9.3x faster serial, 20x faster vectorized

## Vector size

ns per problem, problems split into calls of Q.

| Q | ExCALI ser | ExCALI vect | v1 ser | v1 vect | ivLam ser | ivLam vect |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 130 | 139 | 5777 | 5660 | 139 | 139 |
| 10 | 91 | 52 | 1375 | 1341 | 134 | 137 |
| 100 | 95 | 38 | 952 | 964 | 144 | 137 |
| 1000 | 89 | 35 | 897 | 870 | 138 | 134 |
| 1M | 86 | 38 | 892 | 890 | 136 | 138 |
