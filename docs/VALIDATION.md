# Validation

Accuracy, speed and limits of the current solver. [HISTORY.md](HISTORY.md) has the dated record behind each number. Unless noted: Apple M1 Pro, GNU Fortran 16.2, one thread.

## Against ivLam

Three sets of one million random cases from [Lamberts-Comparison](https://github.com/Ossama-Abdelkhalik-Lab/Lamberts-Comparison), run on 2026-12-30. Both solvers are built with the same flags (`-O3 -fno-fast-math`) and return velocities only. A case passes if both velocity errors are at most `1e-10 + 1e-10*|v|`.

| Set | Cases | ExCALI passed | ivLam passed | ExCALI max error | ivLam max error |
|---|---|---:|---:|---:|---:|
| easy | ellipses, no full revolution | 1,000,000 | 999,999 | 3.5e-11 | 2.8e-10 |
| hard | half ellipses with up to 20 revolutions, half hyperbolas | 1,000,000 | 999,717 | 1.8e-12 | 1.0 |
| widest | 50% ellipses with up to 100 revolutions, 30% hyperbolas, 20% parabolas, and 9 special cases | 1,000,004 of 1,000,009 | 999,734 | 1.5e-9 | 0.97 |

The 5 cases ExCALI fails are all among the 9 special ones: two have no unique transfer plane, and three lie next to such a geometry, where the double-precision inputs and truth limit the comparison.

Time per case, in ns:

| Set | ExCALI single | ivLam single | ExCALI batch | ExCALI batch, 6 threads | ivLam, 6 threads |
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

Against ivLam on 20 GitHub machines (2027-01-01), in ns per case. Both solvers use the same flags (`-O3 -fno-fast-math`), on the same random cases: ellipses, hyperbolas, fast hyperbolas and 1 to 10 revolutions, in equal parts. Batches have 1,000 cases, on one thread. ivLam has no vectorized batch: its batch routines loop over the single solve.

| Processor | GCC | ExCALI single | ivLam single | ExCALI batch | ExCALI batch, AVX2 |
|---|---|---:|---:|---:|---:|
| AMD EPYC 7763 | 13.3 | 200 | 291 | 102 | 68 |
| AMD EPYC 9V74 | 13.3 | 165 | 248 | 86 | 56 |
| AMD EPYC 9V74 | 14.4 | 197 | 284 | 99 | 67 |
| AMD EPYC 9V45 | 14.2 | 122 | 194 | 66 | 44 |
| AMD EPYC 9V45 | 16.2 | 132 | 204 | 69 | 47 |
| Intel Xeon 6975P-C | 14.4 | 130 | 206 | 73 | 57 |
| Intel Xeon 8573C | 16.2 | 175 | 274 | 95 | 76 |
| Intel Xeon 8370C | 16.2 | 180 | 270 | 103 | 77 |
| Neoverse N2 (ARM) | 13.3 | 155 | 226 | 120 | - |
| Neoverse N2 (ARM) | 14.2 | 150 | 229 | 124 | - |
| Neoverse N2 (ARM) | 16.2 | 142 | 225 | 120 | - |

ExCALI's time divided by ivLam's, lowest to highest over all machines and kinds of transfer:

| | x86-64 | x86-64, AVX2 for both | ARM |
|---|---:|---:|---:|
| single solves | 0.60-0.72 | 0.58-0.69 | 0.60-0.76 |
| batches of 10 | 0.35-0.53 | 0.27-0.47 | 0.55-0.63 |
| batches of 1,000 | 0.30-0.38 | 0.18-0.30 | 0.50-0.55 |
| 100,000 cases on both processors of the machine | 0.37-0.46 | 0.22-0.35 | 0.48-0.54 |
| single solves with derivatives | 0.69-0.76 | 0.68-0.79 | 0.69-0.72 |
| batches of 1,000 with derivatives | 0.45-0.50 | 0.38-0.48 | 0.59-0.60 |

### Intel's ifx

ifx 2026.3 and GNU Fortran 15.2 on the same GitHub machines (2027-01-01), in ns per case on the same mix of transfers, with the same instruction set for both:

| Processor | Instructions | Compiler | ExCALI single | ivLam single | ExCALI batch |
|---|---|---|---:|---:|---:|
| AMD EPYC 7763 | x86-64 | GNU | 201 | 280 | 105 |
| | | ifx | 190 | 285 | 93 |
| | AVX2 | GNU | 190 | 283 | 73 |
| | | ifx | 184 | 268 | 64 |
| AMD EPYC 9V45 | x86-64 | GNU | 116 | 175 | 62 |
| | | ifx | 115 | 176 | 53 |
| | AVX2 | GNU | 112 | 180 | 42 |
| | | ifx | 109 | 169 | 36 |

With ifx, ExCALI's single solves take 0.61 to 0.73 of ivLam's time, and batches 0.19 to 0.33. With either compiler, ExCALI solves all 160,000 test cases within the tolerance.

## Limits

- **Near a minimum time** of a multi-revolution transfer the problem itself is ill-conditioned. In the worst cases checked, the error is up to 3.2 times the change of the exact answer when every input moves by one unit in the last place.
- **Endpoints 180 degrees apart** need a transfer plane (`plane_normal`). Very close to 180 degrees, the velocities are as uncertain as the plane that the two positions define.
- **Without fused multiply-add** (ifx as built here, and GNU Fortran for plain x86-64), digits are lost near 180 degrees. Within 0.01 rad, the relative error is 9e-14 (median) and 6e-11 (worst of 20,000), instead of 3e-16 and 2e-15. ivLam's worst there is 1e-9. Elsewhere the median changes by less than 10%.
- **Endpoints in the same direction** have no unique transfer plane and are not solved.
- **Derivatives** are infinite at a minimum time and large near it.
- **Compilers:** GNU Fortran, and Intel's ifx on Linux, are tested.

## Checks

`ctest` covers analytic and quad-precision truth for every conic, extreme units, 180-degree transfers, derivatives against 100-digit references, one against several threads (identical bits), the C interface, and the tables against their generator (needs Python with NumPy and mpmath, otherwise skipped). `python -m pytest tests` covers Python. CI runs `ctest` on Linux x86-64, Linux ARM64 and macOS with GNU Fortran, and on Linux x86-64 with ifx, with and without OpenMP. ExCALI v0 and v1.1 are tested with `-DEXCALI_BUILD_PREVIOUS=ON`.
