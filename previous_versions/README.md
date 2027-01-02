# Previous versions of ExCALI

You don't need this folder to use ExCALI. It keeps the earlier solvers so that the current one can be compared with them. They solve elliptic transfers with less than one revolution; the current ExCALI also covers hyperbolas and multiple revolutions.

| Version | Where | How it finds the root | Typical accuracy |
|---|---|---|---|
| v0 | `v0/excali_v0.F90` | integrals over two half circles in the complex plane, the second around the result of the first, then one Newton step; no table | usually near rounding, but 1% of cases have an error above 1.4e-5 |
| v1 | submodule `v1/ExCALI-V1/` | a guess from a 64 x 32 table, one thin contour rectangle around it, then one Newton step | 99.9% of cases below 3.6e-13; rare large errors |
| v1.1 | submodule `v1/ExCALI-V1/` | as v1, with a 256 x 128 table and better rectangles near 360 degrees | 99.9% of cases below 7.6e-14 |

v1 and v1.1 have their own repository, [ExCALI-V1](https://github.com/Ossama-Abdelkhalik-Lab/ExCALI-V1), with instructions and a benchmark. Change them there.

## Build and call them

```sh
git submodule update --init
cmake -B build -S . -DEXCALI_BUILD_PREVIOUS=ON
cmake --build build && ctest --test-dir build
```

This builds two libraries, `excali_v0` and `excali_v1`. The second contains v1.1, in a serial and a vectorized build. Each has an adapter, so that both are called like the current solver, with `mu = 1`:

| Library | Call once first | One case | Many cases |
|---|---|---|---|
| `excali_v1` | `excali_v1_initialize()` | `excali_v1_one` | `excali_v1_batch` |
| `excali_v0` | `excali_v0_initialize()` | `excali_v0_one` | `excali_v0_batch` |

- The first argument of the v1 routines picks the build: `.true.` for vectorized, `.false.` for serial.
- Make the first call before starting threads: it fills the tables.
- Status -6 means more than zero revolutions, -4 that the solver found no answer (for example a hyperbola), and 0 that it returned one. The adapters don't check how accurate an answer is.

The solver files are kept as received. The adapters and tests beside them were written for this repository.

## Authors

- **v0:** Ossama Abdelkhalik and Aimar Negrete.
- **v1 and v1.1:** Laila Yahya, David Tuck Forbes, Matthew Staber and Ossama Abdelkhalik.

All are free software under the GNU General Public License, version 3 or later, like ExCALI.
