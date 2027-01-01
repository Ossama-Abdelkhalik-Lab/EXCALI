# Validation

Accuracy, speed and limits of the current solver. [HISTORY.md](HISTORY.md) has the dated record behind each number. Unless noted: Apple M1 Pro, GNU Fortran 16.2, one thread.

## Against ivLam

Three sets of one million random cases from [Lamberts-Comparison](https://github.com/Ossama-Abdelkhalik-Lab/Lamberts-Comparison), run on 2026-12-30. Both solvers are built with the same flags (`-O3 -fno-fast-math`) and return velocities only. A case passes if both velocity errors are at most `1e-10 + 1e-10*|v|`.

| Set | Cases | EXCALI passed | ivLam passed | EXCALI max error | ivLam max error |
|---|---|---:|---:|---:|---:|
| easy | ellipses, no full revolution | 1,000,000 | 999,999 | 3.5e-11 | 2.8e-10 |
| hard | half ellipses with up to 20 revolutions, half hyperbolas | 1,000,000 | 999,717 | 1.8e-12 | 1.0 |
| widest | 50% ellipses with up to 100 revolutions, 30% hyperbolas, 20% parabolas, and 9 special cases | 1,000,004 of 1,000,009 | 999,734 | 1.5e-9 | 0.97 |

The 5 cases EXCALI fails are all among the 9 special ones: two have no unique transfer plane, and three lie next to such a geometry, where the double-precision inputs and truth limit the comparison.

Time per case, in ns:

| Set | EXCALI single | ivLam single | EXCALI batch | EXCALI batch, 6 threads | ivLam, 6 threads |
|---|---:|---:|---:|---:|---:|
| easy | 98 | 209 | 45 | 8.1 | 45 |
| hard | 121 | 238 | 60 | 10.7 | 48 |
| widest | 112 | 225 | 56 | 10.2 | 47 |

ivLam is called case by case and has no vectorized batch here. The batch columns use all cases in one call.

## Accuracy against quad precision

Relative velocity error in units of 2^-52, single solves:

| Set | Cases | median | 99% | 99.9% | max |
|---|---:|---:|---:|---:|---:|
| no full revolution | 100,000 | 0.95 | 12.2 | 58 | 552 |
| multiple revolutions | 10,000 | 1.47 | 57.8 | 754 | 4,718 |
| mixed | 24,000 | 0.95 | 12.8 | 83 | 955 |
| adversarial | 4,771 | 0.95 | 23.9 | 90 | 152 |

These are from 2026-12-29, just before a last correction to fast long-way hyperbolas.

## Velocity derivatives

Median error about 5e-16 for every ordinary kind of transfer, against 90-digit solutions. Time in ns per case, with ivLam's first derivatives:

| Set | `excali_solve_jacobian` | `excali_batch_jacobian`, 1,000 | ivLam with derivatives |
|---|---:|---:|---:|
| no full revolution, before 90 degrees of `v` | 198 | 125 | 293 |
| no full revolution, after 90 degrees of `v` | 200 | 126 | 309 |
| multiple revolutions | 244 | 152 | 379 |

## Native Linux

Batches of 1,000 cases, `-O3`, ns per case, for the version of 2026-12-29.

| Processor | GCC | after 90 degrees | before 90, with hyperbolas | multiple revolutions |
|---|---|---:|---:|---:|
| AMD EPYC 7763 | 13.4 | 82 | 90 | 121 |
| AMD EPYC 7763, AVX2 | 13.4 | 52 | 55 | 84 |
| Intel Xeon 6975P-C | 13.4 | 58 | 62 | 85 |
| Intel Xeon 6975P-C, AVX2 | 13.4 | 42 | 44 | 67 |
| Neoverse N2 | 13.3 | 99 | 108 | 138 |
| Neoverse V3 | 13.3 | 71 | 76 | 98 |

A current comparison with ivLam on native Linux has not been made.

## Limits

- **Near a minimum time** of a multi-revolution transfer the problem itself is ill-conditioned. In the worst cases checked, the error is up to 3.2 times the change of the exact answer when every input moves by one unit in the last place.
- **Endpoints 180 degrees apart** need a transfer plane (`plane_normal`). Very close to 180 degrees, the velocities are as uncertain as the plane that the two positions define.
- **Endpoints in the same direction** have no unique transfer plane and are not solved.
- **Derivatives** are infinite at a minimum time and large near it.
- **Compiler:** only GNU Fortran is tested.

## Checks

`ctest` covers analytic and quad-precision truth for every conic, extreme units, 180-degree transfers, derivatives against 100-digit references, one against several threads (identical bits) and the C interface. `python -m pytest tests` covers Python. CI runs `ctest` on Linux x86-64, Linux ARM64 and macOS, with and without OpenMP. EXCALI v0 and v1 are tested with `-DEXCALI_BUILD_PREVIOUS=ON`.
