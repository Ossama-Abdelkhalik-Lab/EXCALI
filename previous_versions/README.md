# Previous versions of ExCALI

ExCALI v0 and v1, kept to compare the current solver with. You don't need this folder to use ExCALI. Both solve zero-revolution ellipses only.

| Folder | Solver |
|---|---|
| `v0/` | two fixed half-circle contours in the complex plane (17 and 9 points) and one complex-step Newton step; accurate to about 1e-5 (1% of cases have an error above 1.4e-5) |
| `v1/` | starter from a lookup table, one thin contour rectangle (4 points, or 10 near `z = 0` and `4*pi^2`), one Newton step; serial and vectorized builds of one source |

In each folder, `excali_vN.F90` is the solver as supplied and is not edited. `excali_vN_adapter.f90` and `test_excali_vN.f90` were written here. `v1/README.md` and `v1/CHANGES.txt` came with v1: they describe its own benchmark, whose programs are not included, and call v0 `exact_v1.F90`. Their results were not reproduced here.

Build them with `-DEXCALI_BUILD_PREVIOUS=ON` in the main build. The libraries are `excali_v0` and `excali_v1`. For v1 the build writes two copies that differ from the source only in the module name, so that both fit in one program.

**Calling them.** The adapters check inputs, map the direction convention and return -6 for multiple revolutions. They do not repair inaccurate finite answers.

- **v1:** call `excali_v1_initialize()` once, serially, then `excali_v1_one` or `excali_v1_batch`. The first argument selects the vectorized build.
- **v0:** call `excali_v0_initialize()` once, serially, then `excali_v0_one` or `excali_v0_batch`. Without it v0 fills its cache on the first solve, which races between threads. Where v0 returns NaN (hyperbolic times, degenerate planes), the adapter returns status -4.

**Source of the files.** v1 is from `Exact_v2.2` (`excali.F90`); the version used from 2026-11-28 to 2026-12-31, with 10 points on every rectangle, is in commit `0488cef`. Two files from 2026-10-22 came before it. The supplied files came without a license declaration, and ExCALI's license does not cover them.
