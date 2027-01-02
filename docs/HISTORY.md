# History

Dated record of every change to ExCALI, with the accuracy and timing measured at the time. Older entries describe code that has since changed; [VALIDATION.md](VALIDATION.md) has the current results. Entries use the file names of their date. On 2027-01-01 `original/` and `adapters/` became `previous_versions/`, and this file was called `VALIDATION.md`. Paths under `research/` in Lamberts-Comparison are in that repository's history, up to commit `334b4ff`.

This file records local evidence from Lamberts-Comparison on macOS with GNU Fortran 16.2 and MATLAB R2026b. It is not a claim of global superiority to ivLam or a reproduction of the supplied five-million-case benchmark.

## Completed checks (2026-10-22)

- Full native comparison suite: **24/24 CTests passed**.
- Independent standalone repository: **3/3 tests passed**, with OpenMP enabled and disabled.
- MATLAB R2026b: `build_solvers`, `run_tests`, `test_excali_comparison` and `test_comparison` all completed successfully, including report/plot export and replay. MATLAB required execution outside the filesystem sandbox to initialize its Qt runtime reliably.
- ExCALI v1 files (then Exact v2.2) were also compared directly against the supplied directory, byte-for-byte. Russell's existing vendor-hash checks passed.

## Numerical coverage

- ExCALI v1, serial and vectorized: 517 independently known circular transfers in arbitrary 3D planes, both transfer directions, scalar/batch paths, and explicit unsupported multi-revolution/hyperbolic rejection. The import hash test checks all preserved files.
- Extended ExCALI: independent circular solutions through 10 revolutions, analytic parabolic/hyperbolic states, exact antipodal solutions with explicit transfer planes, invalid input and missing-plane statuses, and length/mu scales spanning `1e-150/1e-300` to `1e150/1e300`.
- 50,000 deterministic mixed requests compared against confluentcontour: elliptic, short/long hyperbolic, near-parabolic and both multi-revolution branches. This is cross-solver agreement, separate from independent truth checks.
- Near-antipodal and near-coincident/full-period cases checked by independent two-body propagation, including angular gaps down to approximately `1e-12` radians. Near-antipodal cases include both branches through 10 revolutions and extreme unit scaling.
- 32,400 multi-revolution feasibility decisions against a separately minimized time function, for 1–200 revolutions and relative distances `1e-1` through `1e-6` above/below the minimum. Feasible cases must return a success/merged status; failures cannot pass merely by avoiding status 5.
- MATLAB MEX integration: source/vendor hashes, MATLAB/native contour parity, dimensional scaling, initialization, input validation, reports, imported scalar and rotated-batch paths, and exact one/four-thread repeatability.

The MATLAB hard mixed fixture (`seed=173`) contains 3,000 generated cases plus nine appended stress cases. ExCALI passes all 3,000 generated cases and four stress cases: **3,004/3,009**, matching confluentcontour's pass count and failing case IDs. The same five stress cases remain visible: three exceed the endpoint velocity tolerance and two are singular without a transfer plane. Russell passes 3,003/3,009. Each v1 build passes 788/3,009; unsupported cases remain in the denominator. These totals do not establish the relative accuracy of the solvers within v1's supported domain.

The comparison gate requires both endpoint velocities within `1e-10 + 1e-10*norm(truthVelocity)`. The near-antipodal propagation tests use a tighter normalized terminal-state tolerance of `1e-11`. The mixed cross-solver test uses regime-specific thresholds, including `2e-9` for strongly conditioned long-way hyperbolas.

## Timing interpretation

Timings of ExCALI v1 and of the current solver must be reported separately. The v1 batch adapters include input validation, rotation into individual local transfer planes and rotation of output velocities back to the input frame. Serial and vector variants retain their supplied kernel-specific compiler flags. The common build uses `-O3 -fno-fast-math`; no `-march=native` speed claim is made. Initialization is outside timed regions. Thread counts are matched, and the parallel build is also checked at one thread.

The supplied `original/README.txt` contains historical timing and percentile claims from a different dataset and build. Those claims are retained as provenance, not adopted as results of this validation. No five-million-case corpus was supplied in the imported folder.

On the 22,000-case mixed benchmark (2,000 per class) the two v1 builds each failed five high-eccentricity cases, with a worst finite relative endpoint error of 0.4079, and rejected the unsupported hyperbolic and multi-revolution requests and about half the near-parabolic class. Their worst long-way elliptic error (`1.05e-11`) exceeded ivLam's (`3.44e-13`), so "more accurate than ivLam" is not supported as a general claim. Timings of the first finite-rectangle ExCALI, before the zero-height update below, are superseded and no longer recorded here.

## Reproduction

Standalone build/test commands are in the main README. Full comparison tests are in Lamberts-Comparison:

```sh
cmake -S . -B build/excali-validation -DCMAKE_BUILD_TYPE=Release
cmake --build build/excali-validation -j
ctest --test-dir build/excali-validation --output-on-failure
```

```matlab
build_solvers;
addpath('tests');
run_tests;
test_excali_comparison;
test_comparison;
```

Native `benchmark_mixed` retains independent quad-precision orbital truth and per-regime failure counts for confluentcontour, Russell, both v1 builds and ExCALI (comparison IDs 0–4 since 2026-10-24). `benchmark_native_solvers` exercises complete scalar/batch gateway paths on circular truth. Rejected/failed rows do not justify speed claims.

## Zero-height rectangle update — 2026-10-22

The root step now uses the zero-height limit of the thin rectangle in a fixed one- or two-stage pipeline; see the README's Method section. Bracketed Newton/bisection remains only as a fallback for rare starter misses.

- Lamberts-Comparison native CTests: **24/24 passed** (including near-antipodal and near-coincident propagation, 32,400 minimum-time feasibility decisions, and the 50,000-case cross-solver agreement test).
- Standalone repository: **3/3 passed**, with OpenMP on and off.

`benchmark_mixed`, 2,000 cases per class, five repetitions, one thread, Apple silicon, GNU Fortran 16.2, `-O3`. Errors are maximum relative endpoint velocity errors against quad-precision Kepler truth. All solvers had zero failures.

| Class | ivLam ns | ExCALI ns | ExCALI / ivLam | ivLam max error | ExCALI max error |
|---|---:|---:|---:|---:|---:|
| circular_short | 200 | 257 | 1.28 | 3.6e-15 | 1.6e-15 |
| elliptic_short | 199 | 279 | 1.40 | 1.1e-13 | 4.4e-14 |
| elliptic_long | 192 | 248 | 1.29 | 3.4e-13 | 2.7e-14 |
| high_ecc | 188 | 320 | 1.70 | 1.6e-12 | 1.0e-14 |
| hyperbolic | 198 | 268 | 1.35 | 2.2e-14 | 6.4e-15 |
| near_parabolic | 178 | 258 | 1.45 | 1.5e-15 | 2.0e-15 |
| multirev_1 | 256 | 447 | 1.75 | 8.4e-13 | 1.2e-13 |
| multirev_2_3 | 258 | 425 | 1.64 | 4.9e-13 | 1.4e-13 |
| multirev_long | 257 | 419 | 1.63 | 1.1e-12 | 4.4e-13 |
| infeasible_m | 52 | 183 | 3.52 | — | — |
| hyperbolic_fast | 203 | 241 | 1.19 | 2.9e-15 | 8.2e-15 |

The previous ExCALI implementation took 4.5–5.3 times ivLam's time on the same benchmark (7.0 for infeasible requests).

On the Lamberts-Comparison 1,000,000-case elliptic dataset, the update was checked on 95,748 selected cases: 50,000 random cases, every transfer within 10° of 0° or 360°, and every transfer within 1° of 180°. The maximum endpoint error matched the previous implementation in every group: 3.1e-13 for the random cases, 1.6e-14 near 360°, 1.2e-12 below 10°, and 6.9e-11 near 180°. Near 180°, 21 cases exceed 1e-12 (20 before); this is the input-conditioning floor that all solvers share there. Fallbacks to the bracketed iteration occurred in 0–2% of cases per group.

## Speed update — 2026-10-23

The root extraction is unchanged: closed-form starter, one 8-node zero-height rectangle, and a 3-node rectangle only when the first stage's own error estimate is above rounding. The speed-up comes from the surrounding work:

- **Infeasible multi-revolution times** are rejected by the bound `T > m*2*pi*(s/2)^1.5` (from `a >= s/2`) before `T` is evaluated. This bound lies within 31% of the true minimum time.
- **Minimum-time search:** the large-`m` starter now uses `y(pi)=y0+2b` for `b>0` (it previously used the `b<0` value), which cuts its error from up to 0.31 to about `0.15/m`. Halley stops once its measured error bounds (`12*step^3` in `v`, `300*step^4` relative in `tmin`) decide feasibility. Half-angle functions come from `cos v` and then by angle addition, so the search makes no trig calls. Within 1% of the minimum time, the branch starter inverts the local cubic Taylor model.
- **Short-way elliptic starters** had the same `y(pi)` error in the pole asymptote. Fixing it reduces first-pass rectangle misses on short arcs from 37% to about 12%.
- **Rectangle kernel:** one fused loop per coordinate over compile-time tables of mirror nodes, constant multiplies instead of divisions, two partial sums, and one reciprocal for the ratio and error estimate. An 8-node stage now costs about 35 ns (66 before) in the half-anomaly coordinate and 45 ns (120 before) in the parabolic series coordinate.
- **Library calls:** starters use a bit-pattern cube root with one Halley correction (relative error 2e-5; the contour sets the accuracy). Branch-point distances use a fast logarithm. Powers of two and exponents come from bit patterns (gfortran otherwise calls `__powidf2` and `frexp`). The complex `**2` in the X-plane distance is replaced by real arithmetic. `sinh(wb)` uses an identity, and the centre's half-angle functions are carried between stages and into the velocities.

All 24 Lamberts-Comparison CTests pass. The standalone repository passes 3/3 with OpenMP on and off, and also with `EXCALI_PGO=USE`.

`benchmark_mixed`, 2,000 cases per class, minimum of five block timings in each of five interleaved runs, one thread, Apple M1 Pro, GNU Fortran 16.2, `-O3 -fno-fast-math` (no PGO). All solvers had zero failures. "Before" is ExCALI at commit 50b9585.

| Class | ivLam ns | ExCALI before | ExCALI now | now / ivLam | ivLam max error | ExCALI max error |
|---|---:|---:|---:|---:|---:|---:|
| circular_short | 198 | 253 | 158 | 0.80 | 3.6e-15 | 2.2e-15 |
| elliptic_short | 197 | 278 | 164 | 0.83 | 1.1e-13 | 4.4e-14 |
| elliptic_long | 186 | 242 | 169 | 0.91 | 3.4e-13 | 2.7e-14 |
| high_ecc | 185 | 318 | 185 | 1.00 | 1.6e-12 | 1.0e-14 |
| hyperbolic | 197 | 267 | 178 | 0.90 | 2.2e-14 | 6.4e-15 |
| near_parabolic | 176 | 253 | 158 | 0.90 | 1.5e-15 | 2.0e-15 |
| multirev_1 | 253 | 441 | 279 | 1.10 | 8.4e-13 | 5.8e-13 |
| multirev_2_3 | 253 | 424 | 248 | 0.98 | 4.9e-13 | 2.2e-13 |
| multirev_long | 254 | 411 | 247 | 0.97 | 1.1e-12 | 3.9e-13 |
| infeasible_m | 51 | 180 | 21 | 0.40 | — | — |
| hyperbolic_fast | 202 | 236 | 154 | 0.76 | 2.9e-15 | 6.8e-15 |
| **overall** | | | | **0.91** (1.53 before) | | |

Average work per solve, from instrumented builds:

| Class | 8-node stages | 3-node stage | Fallback |
|---|---:|---:|---:|
| circular_short | 1.13 | 2.2% | 0.20% |
| elliptic_short | 1.10 | 14% | 0.10% |
| elliptic_long | 1.02 | 14% | 0.25% |
| high_ecc | 1.16 | 17% | 0.70% |
| hyperbolic | 1.11 | 14% | 0.40% |
| near_parabolic | 1.00 | 0.5% | 0 |
| multirev_1 | 1.06 | 11% | 0.40% |
| multirev_2_3 | 1.04 | 6% | 0.15% |
| multirev_long | 1.05 | 5% | 0.10% |
| hyperbolic_fast | 1.00 | 0.2% | 0 |

**Accuracy:**
- **95,748 selected cases** from the 1,000,000-case elliptic dataset: every case is within 4× of the previous implementation's error (or below 1e-14). The group maxima are unchanged: 3.1e-13 for the random cases, 1.6e-14 near 360°, 1.2e-12 below 10° and 6.9e-11 near 180°.
- **Multi-revolution, 20,000 cases per class** under three seeds, compared case by case: p99.9 errors match the previous implementation within ±30%. Cases that got worse and cases that got better occur in similar numbers. All of them lie within about 1e-5 of the minimum time, where the root is poorly conditioned, and the two versions agree to about 1e-13. Per-seed worst cases moved both ways: 1.3e-9 → 1.0e-9 and 1.5e-10 → 1.6e-11 on two seeds, and 3.3e-12 → 1.6e-11 on the third.

**Profile-guided build:** `EXCALI_PGO=USE` makes ExCALI a further 3–5% faster in every class. The table above does not use it, because the comparison builds every solver with the same flags.

**Measured on this machine and not adopted.** These are platform-dependent trade-offs. The adopted code has no platform-specific paths, so none of these choices is built into it:
- **Mixed precision:** a single-precision stage 1 saved 4–11 ns per 8-node stage. It then needs a double-precision stage 2 on every solve, instead of on about 10% of solves, so here it was a net loss. With wider single-precision vectors (for example AVX-512) the balance could change.
- **Derivative-based (Turán-type) quadrature:** per node, the kernel costs about 2 ns here (5 nodes against 10 differ by about 10 ns). Using `T''` to drop three nodes would save under 6 ns, before its extra work.
- **Inline polynomial sin/cos:** accurate to 1.4 ulp, but no faster than the library call in the real solve. The library pair is kept everywhere. A platform-specific entry such as Apple's `__sincos_stret` gained about 1% and was rejected as nonportable.
- **`-mcpu=native`, `-funroll-loops`, `-fno-math-errno`:** no measurable effect here.
- **Batching problems in lockstep:** not attempted. On this machine's two-double vectors, the remaining time is a dependency chain within each solve rather than arithmetic throughput. Wider x86 vectors could make it worthwhile.

### Portability

The solver uses only standard Fortran 2008 and the C99 functions `cbrt` and `log1p`. The fast cube root, logarithm, powers of two and exponents read the IEEE-754 binary64 bit pattern. A compile-time check (`ieee64`) switches them to the standard intrinsics on any other real format. A build with that switch forced off passed the same accuracy checks.

Also checked in Docker (`gcc:14` image, GNU Fortran 14.4, glibc):

- **Linux aarch64 and Linux x86-64:** the standalone tests pass, 3/3 with OpenMP on and 3/3 with it off. The x86-64 run is emulated, so it gives no timing information.
- **95,748 selected cases on Linux aarch64:** the errors are identical to macOS.
- **95,748 selected cases on Linux x86-64:** no case is worse than 4× the previous ExCALI on that platform, and every group maximum is unchanged from it. In the near-180° group, both versions differ from their macOS results in 47 cases, with a maximum of 1.0e-10 against 6.9e-11. That group sits at the input-conditioning floor, where x86-64's different rounding (no fused multiply-add by default) and different libm show.

Every timing above is from one Apple M1 Pro.

### Native Linux x86-64 (GitHub Actions)

The comparison repository's `native` workflow runs `benchmark_mixed` (2,000 cases per class, five repetitions) on an `ubuntu-latest` runner: x86-64, GNU Fortran 13.3, the same `-O3 -fno-fast-math` flags. All solvers had zero failures. Shared runners are noisy, so the ratios matter more than the absolute times.

| Class | ivLam ns | ExCALI ns | ExCALI / ivLam | ivLam max error | ExCALI max error |
|---|---:|---:|---:|---:|---:|
| circular_short | 264 | 287 | 1.09 | 3.5e-15 | 1.8e-15 |
| elliptic_short | 264 | 321 | 1.22 | 1.5e-13 | 4.3e-14 |
| elliptic_long | 255 | 295 | 1.16 | 2.9e-13 | 4.1e-14 |
| high_ecc | 259 | 346 | 1.34 | 2.1e-12 | 1.9e-14 |
| hyperbolic | 271 | 379 | 1.40 | 3.1e-14 | 7.8e-15 |
| near_parabolic | 236 | 328 | 1.39 | 1.6e-15 | 4.9e-15 |
| multirev_1 | 331 | 434 | 1.31 | 8.1e-13 | 6.7e-14 |
| multirev_2_3 | 330 | 391 | 1.19 | 5.0e-13 | 2.0e-13 |
| multirev_long | 332 | 391 | 1.18 | 5.4e-13 | 4.1e-13 |
| infeasible_m | 93 | 57 | 0.61 | — | — |
| hyperbolic_fast | 280 | 301 | 1.07 | 4.7e-15 | 1.0e-14 |

A follow-up profile on one x86-64 runner compared the previous and current ExCALI in the same job. Computing sinh/cosh from one `exp` (or a Taylor series), and removing redundant divisions and square roots, changed the ratio to ivLam as follows:
- hyperbolic: 1.41 → 1.31;
- hyperbolic_fast: 1.07 → 1.00;
- near_parabolic: 1.39 → 1.35;
- all classes combined: 1.21 → 1.18.

The baseline x86-64 target used by plain `-O3` has no fused multiply-add, which ExCALI's polynomial evaluations rely on more than ivLam does.

So ExCALI's speed relative to ivLam depends on the platform. It is 0.76–1.10× on Apple silicon with macOS's libm, and 1.07–1.40× on this x86-64 runner. Its accuracy advantage holds on both. The same pattern appeared on Linux aarch64 in Docker on the M1: glibc's `sinh`/`cosh`, `cbrt` and `asinh` took about twice Apple's time, and the rectangle kernel ran more slowly. Those Docker timings ran inside a VM, though, so they are only indicative.

## Contour-only safeguards — 2026-10-24

The two derivative-based iterations left in the root solve were replaced with zero-height rectangles:

- **Starter misses** used to fall back to bracketed Newton/bisection, whose first step was a finite complex rectangle. They now continue as a *bracketed contour*. Every estimate is a zero-height rectangle ratio centred on the current point. `T` is monotone on the branch, so two pieces of information shrink the starter's bracket: the sign of `T - t` at the centre, and the rectangle's own sign test (a sign change confines the root to the rectangle; none moves the bracket edge past it). An estimate outside the bracket is replaced by its midpoint. A rectangle that leaves the domain (for example past the hyperbolic branch point) returns a non-finite ratio and only halves `L`.
- **Very short hyperbolas** (`t < 0.1 t_p`) solved `T(Y) = t` in `Y = sqrt(y)` by Newton with a complex-step derivative. They now use the same bracketed contour in `Y`, with the closed-form `dT/dY = 3Y^2 F + a - 2Y^4 F'(w)/(b sinh w)`. The anomaly coordinate `w` cannot replace `Y` there: in a stress test of 20,000 hyperbolas with `e` from 30 to 10,000, 72% of the cases failed in `w` because the root sits within rounding of the branch point.

The finite complex rectangle and the complex time function are gone. ExCALI no longer uses complex arithmetic anywhere. The only derivative-based iteration left is the Halley search for the multi-revolution minimum time (one or two steps).

Removing the safeguard altogether is not possible without failures. With it disabled, 0.02–0.77% of each class of `benchmark_mixed` return status `-4` (20,000 cases per class, eight seeds). In most of these the starter is far from the root and the reach-limited interval never contains it (for example a long-way hyperbola whose `T - t` stays near +0.31 across the whole interval), or the root sits beside a pole of `T`.

**Checks:**

- `benchmark_mixed` with 20,000 cases per class under eight seeds (1.76 million solves): zero failures. Each class maximum matches the previous Newton fallback; the rescued cases take 3–6 rectangles each.
- Short-hyperbola stress set, five seeds of 20,000 (75,000 cases on the `Y` path): zero failures, maxima equal to the Newton version (2.4e-14 to 3.2e-14).
- The full 1,000,000-case elliptic dataset, case by case against the previous build: 999,930 results are bit-identical, no case differs by more than 4×, there are no failures, and the maxima are unchanged (1.2e-13 for 10°–179°, 3.4e-13 below 10°, 8.8e-11 above 179°).
- Lamberts-Comparison CTests: 24/24 passed. Standalone repository: 3/3 with OpenMP on and off. MATLAB `run_tests` and `test_excali_comparison`: passed; the hard mixed fixture remains 3,004/3,009.
- `benchmark_mixed` speed is unchanged within noise (0.87 times ivLam overall on the M1 Pro).

**Rounding sensitivity (found by the Linux x86-64 CI).** Plain `-O3` on x86-64 does not fuse multiply-adds, and a Mac build with `-ffp-contract=off` reproduces its rounding. Under that rounding the first version of the bracketed contour failed 653 near-parabolic and one near-minimum multi-revolution case. Three rules fix it:
- near the parabola its rectangles use the series coordinate `X = ±x²`, as the main stages do, because the closed form in `x` cancels;
- a rectangle without a sign change moves the bracket only when its own ratio also puts the root outside, since near the root both signals are rounding noise;
- rectangles stay inside the bracket as it was before each step, so they never reach the other branch beyond `t_min`.

With these, both roundings match the previous Newton fallback in every `benchmark_mixed` class over eight seeds (same failures and maxima; the one no-FMA `multirev_2_3` case at 1.2e-10 is shared with the old code), and 999,937 of the 1,000,000 dataset results are bit-identical. The same runs show that without FMA the main stages miss far more often: 308–3,472 of 160,000 cases per class instead of 0–1,133. More solves therefore reach the bracketed contour on x86-64, which is a likely contributor to its slower timings.

## Starter tables, one-rectangle path and batch entry — 2026-10-27

Compiled-in starter tables (`src/excali_tables.inc`, generated by `tools/gen_tables.py`) now give the root for zero-revolution ellipses and hyperbolas, and for multiple revolutions the branch root, the minimum time and its location. A second-order series reversion covers the near-parabolic band outside the tables. From these starters one 8-node rectangle, with half-width at most 1/16 of a cheap lower bound on the singularity distance, is final; any rectangle it does not certify (sign change, estimate inside, error estimate at rounding) continues on the previous general path. Multi-revolution feasibility comes from the table's `t_min` outside a 1e-6 margin; inside it, the Halley search runs as before. `excali_batch` runs the common path stage by stage over blocks of 32 cases. Other changes: an inline half-angle sine/cosine (the `sin`/`cos` pair compiled to a `cexp` call), and a cheaper polynomial logarithm for branch-point distances. Tried and not kept: putting the node formulas over common denominators (one division per node instead of three; slower), and `-ffast-math` (5% faster, but two high-eccentricity failures and two crashing tests).

**Checks:**
- Standalone repository: 3/3 with OpenMP on and off, and with `EXCALI_PGO=USE`.
- Lamberts-Comparison: 9/9 CTests; MATLAB `build_solvers`, `test_excali_comparison` (3,004/3,009 on the hard mixed fixture, unchanged, including 1/4-thread parity of the batch path), `test_plots` and `run_tests`.
- 400,000 extreme random requests (radius ratios to 1e3, transfer angles within 1e-8 of 0, pi and 2 pi, times from 1e-6 to 1e6 times the transfer scale, up to 20 revolutions on both branches) against the previous implementation: identical statuses for every case (394,232 solved, 5,755 infeasible, 13 unsolved by both), scalar and batch. All solutions agree within 1e-11 except one at 2.6e-10, a radius ratio of 1e-3 with a 4e-7 rad transfer angle, where independent propagation puts both solutions within 3.4e-11 of the target.
- 1,000,009-case hard mixed dataset (seed 4242): identical pass counts and statuses to the previous implementation in every category.
- Fast-path coverage (20,000 cases per class): the one-rectangle path finishes 99.4–100% of the cases the starters cover; 94.5% of the `hyperbolic` class is covered (the rest are very short hyperbolas, `t < 0.1 t_p`, which keep the bracketed contour in `sqrt(y)`), and 99.8% of multi-revolution cases.

`benchmark_mixed`, 2,000 cases per class, minimum of seven block timings, one thread, Apple M1 Pro, GNU Fortran 16.2, `-O3 -fno-fast-math`. The machine was under background load; ratios within a run are reliable, absolute times to about ±5%. "Before" is ExCALI at commit 4f759c8 in a run with ivLam at 198 ns overall.

| Class | ivLam ns | confluentcontour ns | ExCALI v1 serial ns | ExCALI before | ExCALI now | now / ivLam |
|---|---:|---:|---:|---:|---:|---:|
| circular_short | 199 | 187 | 213 | 160 | 150 | 0.75 |
| elliptic_short | 198 | 198 | 220 | 169 | 152 | 0.77 |
| elliptic_long | 187 | 184 | 219 | 173 | 153 | 0.82 |
| high_ecc | 188 | 194 | 227 (5 fail) | 183 | 151 | 0.80 |
| hyperbolic | 198 | 217 | rejects | 177 | 164 | 0.83 |
| near_parabolic | 176 | 138 | 200 (1025 fail) | 159 | 135 | 0.76 |
| multirev_1 | 256 | 203 | rejects | 281 | 167 | 0.65 |
| multirev_2_3 | 257 | 200 | rejects | 252 | 167 | 0.65 |
| multirev_long | 257 | 234 | rejects | 253 | 180 | 0.70 |
| infeasible_m | 51 | 46 | 16 | 26 | 24 | 0.47 |
| hyperbolic_fast | 201 | 184 | rejects | 152 | 157 | 0.78 |
| **overall** | 197 | 180 | | 181 (0.91) | **146** | **0.74** |

The batch entry, same classes and cases (native harness, interleaved with the single-solve loop of the previous implementation, ns per case): circular_short 90, elliptic_short 94, elliptic_long 101, high_ecc 105, hyperbolic 117, near_parabolic 105, multirev_1 116, multirev_2_3 117, multirev_long 137, infeasible_m 23, hyperbolic_fast 110; 101 overall against 182.

On the 1,000,000-case zero-revolution elliptic dataset of the MATLAB comparison (native batch routines, one thread, interleaved): ExCALI `excali_batch` 118 ns per case, ExCALI v1 serial batch 133, ExCALI v1 vector batch 120. ExCALI fails none; each ExCALI v1 build fails 3 at the MATLAB tolerance. On the hard mixed dataset ExCALI v1's batches are faster per case only because they reject the 74% of cases outside their domain.

Accuracy on 20,000 cases per class against quad-precision truth (relative endpoint velocity error):

| Class | ExCALI p99 | confluentcontour p99 | ivLam p99 | ExCALI p99.9 | confluentcontour p99.9 | ivLam p99.9 |
|---|---:|---:|---:|---:|---:|---:|
| circular_short | 1.2e-15 | 1.0e-15 | 2.0e-15 | 1.6e-15 | 1.4e-15 | 3.1e-15 |
| elliptic_short | 2.2e-15 | 2.4e-15 | 8.1e-15 | 8.0e-15 | 8.2e-15 | 6.0e-14 |
| elliptic_long | 1.8e-15 | 2.2e-15 | 5.1e-14 | 5.0e-15 | 5.5e-15 | 2.6e-13 |
| high_ecc | 4.7e-15 | 5.1e-15 | 7.5e-14 | 9.2e-15 | 9.8e-15 | 6.8e-13 |
| hyperbolic | 1.4e-15 | 1.6e-15 | 4.5e-15 | 4.6e-15 | 3.8e-15 | 2.1e-14 |
| near_parabolic | 1.2e-15 | 1.2e-15 | 7.9e-16 | 1.9e-15 | 2.0e-15 | 1.1e-15 |
| multirev_1 | 2.0e-14 | 2.0e-14 | 7.2e-14 | 1.8e-13 | 1.6e-13 | 3.5e-13 |
| multirev_2_3 | 1.9e-14 | 2.1e-14 | 6.8e-14 | 1.7e-13 | 2.2e-13 | 3.5e-13 |
| multirev_long | 1.9e-14 | 2.0e-14 | 7.2e-14 | 1.8e-13 | 1.9e-13 | 3.1e-13 |
| hyperbolic_fast | 4.0e-15 | 4.7e-15 | 1.2e-15 | 5.6e-15 | 7.5e-15 | 1.9e-15 |

ivLam fails 4 of the 60,000 multi-revolution cases; ExCALI and confluentcontour fail none. ExCALI's worst multi-revolution case (1.75e-11, unchanged from the previous implementation) lies 7.7e-11 above the minimum time, where the two branch roots are about 7e-6 apart; confluentcontour reaches 8e-13 there and ivLam fails.

**Hard stress cases.** Of the nine appended stress cases, `circular`, `high_eccentricity`, `near_parabolic` and `near_half_short` pass. The exact solution of the rounded double inputs, computed in quad precision, already misses the generating orbit by 1.6e-9 for `near_collinear` and 3e-10 for `near_half_long` (transfer angle within 1e-7 of 0 or pi: the orbit plane is known only to about 1e-9 from `r1 x r2`); `near_full_orbit` is similarly conditioned. `singular_half` and `singular_coincident` have no defined transfer plane. These five cannot meet the 1e-10 velocity tolerance from double inputs.

**Remaining iteration and fallbacks.** Very short hyperbolas (`t < 0.1 t_p`, 40% of the hard dataset's hyperbolas) still use the bracketed contour in `sqrt(y)` (1.2 rectangles per solve on average); multi-revolution times within 1e-6 of `t_min` still use the Halley search; and the general path still handles the 0–0.6% of covered cases whose single rectangle is rejected. Single solves of strong hyperbolas (`hyperbolic_fast`) are about 5% slower than before, because the table lookup costs more than the closed-form starter that already served them well; the batch entry is 27% faster there.

## Accuracy at the rounding floor, one code path — 2026-10-27 (later)

- **Velocities:** near the parabola and near the short-way branch point (both with cos(theta/2) > 0.3), Lagrange f,g on the exact inputs in double-double arithmetic (FMA products, compensated sums), correctly rounded for the computed `y`. On short-way hyperbolas near the branch point, `y` comes from the time equation, `sqrt(y) = t/(y*F + a)`, which damps the cancellation in `y0 - 2b*sinh(w/2)**2` (only where `a` dominates `y*F`; near 180 degrees it does not), and the half-angle functions follow from `y`. When the radii are within a factor 2, `|r1|-|r2|` comes from `(r1-r2).(r1+r2)/(|r1|+|r2|)`.
- **One code path:** `excali_one` is one case of the batch stages (`solve_chunk`), so geometry, table starters, the one-rectangle path and velocities each exist once; the general path is `general_root`. The zero-revolution elliptic table is accurate enough for a 3-node rectangle (half-width 1/256 of the bound).

Accuracy on 20,000 cases per class against quad-precision truth (relative endpoint velocity error, p99 / p99.9 / max):

| Class | ExCALI | confluentcontour | ivLam |
|---|---|---|---|
| circular_short | 1.2e-15 / 1.7e-15 / 2.4e-15 | 1.0e-15 / 1.4e-15 / 1.9e-15 | 2.0e-15 / 3.1e-15 / 4.2e-15 |
| elliptic_short | 2.1e-15 / 7.0e-15 / 4.8e-14 | 2.4e-15 / 8.2e-15 / 4.8e-14 | 8.1e-15 / 6.0e-14 / 4.5e-13 |
| elliptic_long | 1.8e-15 / 4.7e-15 / 3.1e-14 | 2.2e-15 / 5.5e-15 / 3.1e-14 | 5.1e-14 / 2.6e-13 / 1.4e-12 |
| high_ecc | 4.8e-15 / 8.4e-15 / 2.9e-14 | 5.1e-15 / 9.8e-15 / 2.9e-14 | 7.5e-14 / 6.8e-13 / 2.8e-12 |
| hyperbolic | 1.2e-15 / 5.0e-15 / 3.9e-14 | 1.6e-15 / 3.8e-15 / 4.4e-14 | 4.5e-15 / 2.1e-14 / 1.0e-13 |
| near_parabolic | 6.8e-16 / 9.8e-16 / 1.5e-15 | 1.2e-15 / 2.0e-15 / 2.9e-15 | 7.9e-16 / 1.1e-15 / 1.6e-15 |
| multirev_1 | 1.9e-14 / 1.8e-13 / 1.8e-12 | 2.0e-14 / 1.6e-13 / 3.1e-12 | 7.2e-14 / 3.5e-13 / 2.6e-12 (1 fail) |
| multirev_2_3 | 2.0e-14 / 1.7e-13 / 1.6e-12 | 2.1e-14 / 2.2e-13 / 1.2e-12 | 6.8e-14 / 3.5e-13 / 3.7e-12 (1 fail) |
| multirev_long | 1.9e-14 / 1.6e-13 / 1.8e-11 | 2.0e-14 / 1.9e-13 / 2.2e-12 | 7.2e-14 / 3.1e-13 / 1.3e-12 (2 fail) |
| hyperbolic_fast | 1.0e-15 / 1.7e-15 / 2.8e-15 | 4.7e-15 / 7.5e-15 / 1.4e-14 | 1.2e-15 / 1.9e-15 / 3.0e-15 |

ExCALI is below ivLam at p99 and p99.9 in every class and at the maximum in every class except multirev_long (one case 7.7e-11 above the minimum time, where ivLam fails two cases). Medians are at the rounding floor for all three (2-5e-16; ivLam's is lower by up to 1.3e-16 in five classes). The quad-precision exact solution of the rounded inputs, rounded to double, sets the floor at about 6e-16 (p99) for near_parabolic and 9e-16 for hyperbolic_fast.

**Speed (batch routines, one thread, interleaved, Apple M1 Pro under background load):** on the 1,000,000-case zero-revolution elliptic dataset ExCALI 114 ns per case, ExCALI v1 vector 120, serial 133 (ExCALI 0 failures, ExCALI v1 3). On the zero-revolution ellipses of the hard mixed dataset (the cases ExCALI v1 attempts, 66,667): ExCALI 115 ns, ExCALI v1 vector 116, serial 131 (failures 2 versus 34). Over the whole hard dataset ExCALI v1's batches average 143-165 ns against ExCALI's 195 only because they reject 737,000 of the 1,000,009 cases; ExCALI solves all but 7. Single solves through `excali_one` cost about 8% more than before the code paths were merged (the price of one code path); they remain 0.88 times ivLam's time overall in `benchmark_mixed` (0.73-0.92 per class, except 1.02 for hyperbolic and 1.07 for hyperbolic_fast, where the double-double velocities add their cost).

**Stress:** 400,000 extreme random requests give identical statuses to the implementation at the start of the day (commit 36228ca). The 1,172 solutions that differ by more than 1e-11 are all within 1e-4 rad of a 180-degree transfer, where independent propagation shows neither version consistently closer (both miss by about 1e-9).

**Very short hyperbolas (same day, later).** A rectangle in `xi = wb - w`, the distance from the short-way branch point, with `y = 2b*sinh(wb - xi/2)*sinh(xi/2)` (full relative precision as `y -> 0`) and a table of `xi/(wb*u**2)` for `u = t/tp < 0.1`, replaces the bracketed `sqrt(y)` contour for about 90% of those cases. The hyperbolic tables moved to a grid uniform in `sqrt|tau|` (worst error 0.4% of the singularity bound, against 0.9%), which extends them to `|tau| = 4e-4`, transfers within about 0.1 degree of 180 degrees. Exact parabolas no longer take the double-double velocity path. On the 1,000,009-case hard mixed dataset the batch now takes about 152 ns per case (195 before these two changes); ExCALI v1's vector batch takes about 145 ns and its serial batch 166 ns while rejecting 74% of the cases (its vector kernel runs the whole pipeline on every case, so a rejected case costs about as much as a solved one). On the 1,000,000-case zero-revolution elliptic dataset ExCALI takes 115-117 ns per case against ExCALI v1's 121-124 (vector) and 134-137 (serial).

Maximum error over the cases both solvers solve (20,000 per class; ivLam fails 4 multi-revolution cases that ExCALI solves): ExCALI / ivLam circular_short 2.4e-15 / 4.2e-15, elliptic_short 4.8e-14 / 4.5e-13, elliptic_long 3.1e-14 / 1.4e-12, high_ecc 2.9e-14 / 2.8e-12, hyperbolic 3.9e-14 / 1.0e-13, near_parabolic 1.5e-15 / 1.6e-15, multirev_1 1.8e-12 / 2.6e-12, multirev_2_3 1.6e-12 / 3.7e-12, multirev_long 9.5e-13 / 1.3e-12, hyperbolic_fast 2.8e-15 / 3.0e-15. All checks pass: standalone 3/3 (OpenMP on and off), Lamberts-Comparison 9/9, MATLAB suites (hard mixed fixture 3,004/3,009), identical statuses to commit 36228ca on 400,000 extreme requests and on the 1M hard mixed dataset.

**Floors set by the double-precision inputs.** Solving a case exactly (quad precision) from its rounded inputs gives the smallest error any double-precision solver can guarantee against the generating orbit. For the multirev_long case that sets ExCALI's maximum (m = 4, 7.7e-11 above the minimum time, which ivLam fails), that floor is 4.0e-12; ExCALI gives 1.75e-11 and confluentcontour 8e-13 (below the floor, by cancellation of rounding errors). ivLam's 1.28e-12 maximum in that class is over the cases it solves, so no solver can beat it there except by chance. For the stress cases near_collinear and near_half_long the floor is 1.6e-9 and 3e-10, above the 1e-10 velocity tolerance; singular_half and singular_coincident have no defined transfer plane. Medians are at the rounding floor for all solvers (exact-solution floors 1.2-1.4e-16; ivLam 2.0-2.7e-16; ExCALI 2.0-4.5e-16); ExCALI's double-double f,g velocities reach about 2.0-2.4e-16 in every class but cost about 13 ns per case if used everywhere, so they are used only near the parabola and the short-way branch point.

## Smaller starter tables — 2026-10-27 (later)

The zero-height rectangle needs a starter only within a few percent of the singularity distance, so the starter grids were made coarser: 32 points per axis for the zero-revolution tables (64 before) and 16 × 16 for the multi-revolution branch roots (32 × 32). `src/excali_tables.inc` shrinks from 9,035 to 2,735 lines. The solver code is unchanged.

The multi-revolution minimum-time table is not a starter: it decides feasibility outside a 1e-6 margin. Measured against bisection truth for m = 1–40 and sampled m up to 1000, the previous 256-point table's worst relative error was 4.4e-7, at m = 5 (interpolated between the m = 4 and m = 6 slices), not "below 1e-7" as recorded earlier; it held below 1e-7 only on the slices. That was still inside the margin. The table now has an m = 5 slice and 128 points, with a worst error of 1.04e-7. With 64 points it exceeds the margin (1.2e-6), and with 16 it gave 108 wrong infeasible statuses on the mixed set.

Coarser options measured (single-thread A/B against the previous tables on the same cases, Apple M1 Pro; an identical build measures 0.999–1.022, so differences under about 2% are noise):

| Tables (zero-rev / branch roots / t_min) | Lines | Mixed set, single / batch | Hard 1M set, single | Statuses |
|---|---:|---|---|---|
| 32 / 16 / 128 + m = 5 slice (shipped) | 2,735 | 1.00 / 1.00 | 1.03 | identical |
| 16 / 16 / 128 | 1,641 | 1.00–1.03 / 1.04 | 1.08–1.12 (hyperbolas 1.19–1.26) | identical |
| 8 / 8 / 16 | 359 | 1.19 / 1.31 | — | 108 wrong |

8-node rectangles of half-width 1/8 of the bound everywhere, so that a coarser starter still finishes in one rectangle, were not faster. With the shipped tables the one-rectangle path finishes 99.4–100% of each mixed class (20,000 cases each), as before; about 1% of zero-revolution elliptic cases with `v >= 0.3` now miss the 3-node window and take the general path.

**Checks:** identical statuses to the previous tables on the 220,000-case mixed set and the 1,000,009-case hard mixed dataset (scalar and batch), with solutions within 8e-13 of each other; the same 12 hard-set cases fail with both.

## No Halley search: fixed-node multi-revolution formulas (2026-11-03)

The Halley search for the multi-revolution minimum time was removed. Where the tables do not decide (within the 1e-6 margin of `t_min`, outside their `tau` range, or a rejected rectangle), two fixed 32-node zero-height ratios run instead: one for the minimum location `v*`, as the zero of `T'(v) sin^4 v`, and one for the branch, in `rho = sign(v-v*) sqrt(1-(t_min/T)^(1/3))`. Both use `[0, pi]`, or a scale-aware interval around an asymptotic estimate when `|b/(y0+b)| > 0.95`. The method and the experiments behind it are in Lamberts-Comparison `research/closed-form/`.

- **Path counts.** On the 119,531 truth cases of Lamberts-Comparison `research/negrete-reports/data` (zero_rev, adversarial, multirev, infeasible, harness_mixed and dev) (all multi-revolution, near-`t_min`, high-`n`, infeasible and adversarial sets), the Halley code is never reached once the asymptotic interval is used. On a 24,000-case stress set (transfer angles down to 1e-12 from 0 and 2 pi, radius ratios to 0.01, m = 1 to 1000, times from 1e-12 above `t_min` to 100 times it, plus infeasible times), the certificate never failed. The 780 adversarial near-`t_min` cases are now solved with no bracketed contour; it took 400 of them before.
- **Accuracy.** Near-`t_min` adversarial cases: 172 above 1e-10 (195 before), worst 1.1e-8 (2.6e-8 before); these are at the conditioning floor. All other categories are unchanged. On the stress set, the previous version failed 12 cases (status -4) and the new one none. Where velocities differed by more than 1e-8 (578 cases), quad-precision Kepler propagation put the new answer 10x closer to `r2` in 155 cases and the old one in 17; the worst arrival errors are 2.9e-9 and 8.4e-9.
- **Tests.** Lamberts-Comparison CTest 9/9 (Release and Debug, including the 32,400 feasibility decisions), standalone 3/3.
- **benchmark_mixed** (2,000 cases per class, M1 Pro, two interleaved runs): zero failures in every class. Overall 0.87-0.88 of ivLam before and after. Multi-revolution classes take 1-2% longer, within run-to-run noise. Maximum errors are equal in 8 classes, lower in `multirev_1` (5.1e-13 vs 5.8e-13) and `multirev_long` (8.2e-13 vs 9.0e-13), and higher in `multirev_2_3` (2.0e-13 vs 1.0e-13).
- **Cost.** The adversarial near-`t_min` class takes 864 ns per solve against 365 ns with Halley: 32 time evaluations for `v*` cost more than one or two Halley steps. Without the multi-revolution tables, every multi-revolution solve would take this path (1,159 ns against 204 ns on random cases), so the tables stay.
- **Still not iteration-free.** Zero-revolution starter misses at `b/(y0+b) -> 1` (near-parabolic orbits, very small transfer angles) and very short hyperbolas still use the bracketed contour. One stress case of multi-revolution branches far from `t_min` at `|b/(y0+b)| > 0.95` reached it too.
- **Size.** `src/excali_solver.f90` grew from 1,773 to 1,939 lines.

## General path replaced by fixed formulas (2026-11-04)

The general path is replaced by fixed formulas. These are deleted:
- the closed-form zero-revolution starters;
- the 5-pass stage control (`rect_root`, `canonical`, `reach`, `contour_root`, `pole_coordinate`);
- both bracketed contours (`converge` in the anomaly, `converge_y` in `sqrt(y)`) with `ytime` and `xof`;
- the multi-revolution branch starter (`branch_start`) and the helpers only they used (`hermite`, `rasinh`, `rasin`, `qlog`).

Every case the tables do not settle now goes to one fixed 32-point zero-height ratio chosen by region (README, General path). `src/excali_solver.f90` went from 1,773 lines (before 2026-11-03) and 1,939 (after the Halley removal) to 1,573.

- **Fallback population.** The 720 zero-revolution cases of the truth sets that previously reached a bracketed contour are all solved by the fixed formulas:
  - 715 short-way: near-parabolic orbits, `b/(y0+b) -> 1`, near-collinear, very short hyperbolas, in `Y = sqrt(y)`;
  - 5 long-way at `b/(y0+b) ~ -0.99997`, in `zeta`.
- **Truth sets** (119,531 cases, Lamberts-Comparison `research/negrete-reports/data`): no hard failures. Every category has the same or fewer failures above 1e-10 than the previous version:

  | Category | Previous (fails above 1e-10 / max error) | Fixed formulas |
  |---|---|---|
  | near-parabolic orbits | 6 / 1.0e-8 | 5 / 6.1e-10 |
  | adversarial `lambda -> +1` | 3 / 1.8e-9 | 0 / 5.8e-11 |
  | adversarial near-collinear | 243 / 5.4e-4 | 240 / 1.3e-6 |
  | adversarial near-`t_min` | 195 / 2.6e-8 | 172 / 1.1e-8 |

  The other categories are equal within rounding; the largest change is 6.1e-14 against 2.8e-14 in one dev class.
- **Zero-revolution stress set** (40,000 cases: transfer angles within 1e-12 of 0, pi and 2 pi, radius ratios to 0.01, both directions, `t/t_p` from 1e-6 to 1e9):
  - 0 failures (the previous version: 1).
  - Where velocities differ by more than 1e-10 (527 cases), quad-precision Kepler propagation puts the new answer 10x closer to `r2` in all 527.
  - At `t/t_p > 1e5` both versions have the same, input-limited, arrival error.
- **Multi-revolution stress set** (24,000 cases): 0 failures (the previous version: 12).
- **Tests.** Lamberts-Comparison CTest 9/9 (Release and Debug), standalone 3/3.
- **benchmark_mixed** (2,000 per class, two interleaved runs): zero failures. Overall 0.86-0.88 of ivLam against 0.86 before, within run-to-run noise. Maximum errors are equal in 8 classes and lower in `multirev_1` and `multirev_long`; `multirev_2_3` is 2.0e-13 against 1.0e-13.
- **Cost.** A case on the general path now evaluates `T` at 32 nodes, plus at most 6 more for the region choice and the `zeta` piece selection.
  - Random truth classes (where the tables decide almost everything): 3-5% slower.
  - Hard categories, which mostly take the general path:

    | Category | Before | After |
    |---|---:|---:|
    | near-parabolic orbits | 262 ns | 540 ns |
    | `lambda -> +1` | 361 ns | 755 ns |
    | `lambda -> -1` | 211 ns | 1,192 ns |
    | near-collinear | 578 ns | 883 ns |
    | near-`t_min` | 390 ns | 868 ns |

    These are single runs, M1 Pro under load.

## Single path for zero-revolution ellipses (2026-11-04)

Zero-revolution ellipses take one path: geometry → starter → one fixed Gauss–Legendre rectangle → `Q1/Q0` → velocities. The rectangle's result is final: it has no certificate, retry or fallback. Ellipses outside the tables (`|tau| > 0.9`) go directly to their region formula.

- **Normalized elliptic table.** The table now stores `(pi-v)/(s*ck)` and `v^2*T0'/(t-t_p)`, the root divided by its pole and parabola asymptotes. Its error relative to the singularity bound `min(v, pi-v)` falls from 10% to 3.9% (worst case up to `|tau| = 0.9`), and to 0.11% for `|tau| < 0.75`. The table size is unchanged (32×32×2), and the hyperbolic and multi-revolution tables are byte-identical.
- **Node count, fixed before evaluation.** 3 nodes at half-width bound/256 for `|tau| < 0.75`; 8 nodes at bound/8 for `|tau| >= 0.75` and the near-parabolic series. The near-parabolic window widens from 3% to 3.1% of `t_p`, so it meets the table at `s = 0.99`.
- **Measured starter errors** (66,114 ellipses of the truth sets, relative to `min(v, pi-v)`):

  | Starter | Median | p99 | Max |
  |---|---:|---:|---:|
  | Previous table | 3e-5 | 4.2e-2 | 1.0e-1 |
  | Near-parabolic series | — | — | 7.8e-2 |
  | Closed-form Hermite | — | — | 6.1 |

  The closed-form Hermite starter of earlier versions fails near `|b/(y0+b)| -> 1`.
- **Alternatives tried:**
  - Without the normalized table, one 8-node rectangle at bound/8 misses roots (34 failures in 40,000). At bound/4 it solves everything but loses accuracy (worst 3.5e-12 against 1.2e-13).
  - A 3-node rule everywhere needs a starter within 0.16%.
  - Tabulating the two scale factors in `tau` was too inaccurate: `t_p/T0'` spans five orders of magnitude and interpolates to 21% error.
  - The kept form computes the one factor its side of the table needs.
- **Truth sets** (119,531 cases): failure counts and maximum errors identical to the previous version in every category.
- **Stress sets:** 40,000 zero-revolution and 24,000 multi-revolution cases, 0 failures (the previous version: 1 and 12).
- **Tests.** Lamberts-Comparison CTest 9/9 (Release, Debug), standalone 3/3.
- **benchmark_mixed** (3 interleaved runs, against ExCALI before 2026-11-03): zero failures. Elliptic classes take 0.99–1.035 of the previous version's time, within this machine's run-to-run spread. A controlled circular-transfer timing gives 153 ns for both.
- **Code generation.** Adding the 8-node branch inside `fast_coordinate` cost 14 ns on circular transfers that never take it, so `solve_chunk` widens the rectangle after the call instead.
- **24-point region formulas.** The per-region formulas (`ratio_root`) use 24 Gauss–Legendre points instead of 32.
  - Accuracy is identical in every truth category; 16 points lose accuracy (up to 4.9e-12).
  - The multi-revolution minimum keeps 32 points.
  - `excali_batch` on the 70,000 elliptic truth cases (zero_rev categories 1, 3, 4; one thread):

    | Version | Time per case |
    |---|---:|
    | Previous ExCALI | 140 ns |
    | Previous version | 207 ns |
    | Single path, 32 points | 200 ns |
    | Single path, 24 points | 186 ns |

    The gap to the previous version comes from the degenerate ellipses of category 3 (chord under 1% of the semiperimeter, `|tau| > 0.9`). They use the region formulas, where the previous version used starters, rectangles and the bracketed contour.
- **Single-solve profile** of a circular transfer: geometry and table coordinates 37 ns; table lookup, coordinate and centre trig 50 ns; rectangle 42 ns; acceptance 15 ns; velocities 10 ns.
- **Measured and not kept** (circular-transfer timing, 153 ns):

  | Change | Saving |
  |---|---|
  | Skipping the second moment and error estimate for ellipses | 1 ns or less |
  | A three-term shift series in `rotate` | 0.5 ns |
  | A specialized, unrolled 3-node elliptic rectangle | 2 ns, for about 30 more lines |
  | Tabulated table scales | made the table up to 21% wrong |
- **Short-way table toward `tau -> 1` (`tabp`).** A second 32×32×2 table covers short-way ellipses for `tau` in `[0.75, 1-1e-6]`, on a grid uniform in `1-sqrt(1-tau)`. It splits at `v = pi/2` (`T_half = T(pi/2)`, closed form). On the pole side it stores `(pi-v)/(s1*(K/T_half)^(1/3))`; `(K/T_half)^(1/3)` stays finite as `tau -> 1`. On the parabola side it stores `v^2/(s2*(s2+2*e0))`, `s2 = (t-t_p)/(T_half-t_p)`, `e0 = t_p/(T_half-t_p)`. As `lam -> 1`, `v^2` is proportional to `s2*(s2+2*e0)`, which absorbs the branch point's boundary layer.
  - Starter error: at most 3.1e-5 of `min(v, pi-v)` over the whole range, so these ellipses use 3 nodes.
  - Truth sets: identical or better in every category. Stress sets: 0 failures.
  - `excali_batch` on the 70,000 hard elliptic truth cases: 187 → 147 ns per case (the previous ExCALI: 140 ns). The short-way degenerate ellipses that used the 24-point Y formula now take the single path.
- **Long-way closed-form starter (`tau < -0.9`).** As `tau -> -1`, `T/|b|^1.5` has a plateau at `pi/4` between a body, where `d = pi - v` depends only on `th = t/|b|^1.5`, and a pole layer of width `eta = sqrt(2*y_end/|b|)`. `long_d` uses three forms:
  - the pole layer `(pi/4)((1+eta^2/d^2)^1.5-1) = th - pi/4`, solved exactly when it gives `d < 2*eta`;
  - the transition cubic `d^3/2 + (th-pi/4) d^2 = 3*pi*eta^2/8`, in the scaled form `x^3/2 + chi x^2 = 3*pi/8` (`d = eta^(2/3) x`), solved through `1/x` for `chi > 0` and directly otherwise by trigonometric or hyperbolic formulas (cancellation-free), when it gives `d < 0.1`;
  - otherwise the body limit from a 64-point table (`tabb`).

  Results:
  - Starter error at most 6.4% of `min(v, pi-v)` for `tau` from -0.9 to -0.999999; these cases use 8 nodes at bound/4.
  - Short-way `tau > 1-1e-6` clamps `tabp` at its edge, also 8 nodes at bound/4.
  - No zero-revolution ellipse in the truth sets or the 40,000-case stress set reaches the region formulas, so their elliptic dispatch was removed.
  - Truth sets equal or better in every category, both stress sets 0 failures, all tests pass.
  - `excali_batch` on the hard elliptic set: 145 ns per case (previous ExCALI 140 ns).
  - Earlier attempts that failed: the `v = pi/2` split on the long way (errors to 1e6), and a matched composite with a correction table (Cardano cancellation deep in the layer).
- **benchmark_mixed** (final, 3 interleaved runs): zero failures; maximum errors equal or lower in every elliptic class. Overall time is 1.02 of the previous version (174 against 171 ns); elliptic classes 1.02–1.07. The controlled circular-transfer timing is equal (153 ns), so part of this is code layout between separately built binaries.
- **Size.** `src/excali_solver.f90` is 1,687 lines, against 1,573 before. The additions are the two table lookups (`table_vp`, `long_d` with `depressed_max`), the 24-point constants, the per-side table scale and the node widening. The removals are the elliptic region dispatch, now unreachable.

## Single path for zero-revolution hyperbolas (2026-11-04)

Every zero-revolution case, elliptic or hyperbolic, now takes the same path: starter, one rectangle, `Q1/Q0`, velocities, with no certificate. The zero-revolution region formulas (`fixed_root`, the `Y`, `X` and `w` kinds) are removed; `general_root` serves multiple revolutions only.

- **Where hyperbolas left the table path before** (logging build, `e290b01`):

  | Set | Hyperbolas to region formulas | Cause |
  |---|---:|---|
  | zero_rev (100,000) | 2,091 | 2,010 short-way `tau > 0.9` (off `tabh`); 25 `abs(tau) < 4e-4`; 56 certificate rejections near the parabola (error estimate 4–60 ulp of a tiny `X`) |
  | adversarial (4,771) | 887 | off the table at `abs(tau) > 0.9` (559) or `abs(tau) < 4e-4` (151), certificate rejections (177) |

  The old `xi` table (`u < 0.1`) was also wrong by up to 4.7 times the singularity distance for short-way transfers within about 0.3 degree of 180 degrees; the certificate caught those.
- **New hyperbolic table** (`tabh`, 32×32×2, replaces the 32×32×3 one): `u = t/t_p` in `[0.1, 1]`, `sqrt|tau|` in `[0, sqrt(1-1e-6)]`, clamped beyond. Short way `w^2/((1-u) wn^2)` with `wn^2 = L^2 (1 - exp(-wb^2/L^2))`, `L = 1 - log u`; long way `w^2/((1-u) L^2)`. Starter error at most 6.3e-4 of the singularity bound for `tau` from 1e-16 to 1 - 1e-9 (the rational blend `wb^2 L^2/(wb^2 + L^2)` reaches 1.3% near `tau = 4e-5`, because `wb ~ log(1/tau)`). These hyperbolas use 3 nodes at bound/256.
- **Closed form for `u < 0.1`.** `T = sqrt2 c sqrt(y)/E`, `E = e^w`, `c = y0 + b`, `y = c - bE/2` (the large-`w` estimate the region formula used to centre its interval). Measured starter error, relative to the singularity bound:

  | Branch | Coordinate | Worst error |
  |---|---|---:|
  | long way | `w = log E` | 1.1e-2 (at `u = 0.1`; 2.3e-4 at `u = 0.01`) |
  | short way, `y >= y0/2` | `w = log E` | 1.1e-2 |
  | short way, `y < y0/2` | `xi` from `y = (tE/(sqrt2 c))^2` via `cosh w = (c-y)/b` | 1.1e-2 |

  These use 8 nodes at bound/8.
- **Bugs found on the way:**
  - The short-way bound `min(2w, wb-w)` had no cap. At large `w`, `T ~ exp(-w)` has near-copies of the root at `w ± 2 pi i`, and the half-width could exceed 1, past the node tables (`kr < 0`). The bound is now `min(2w, wb-w, pi)`, matching the long way's `min(w, pi)`.
  - `xi ~ t^2` reaches half-widths below `2^-62` (the node tables' range) at `t/t_p ~ 1e-9`; `rect_ratio` now uses `cos = cosh = 1`, `sin = sinh = L u/2` there, exact to rounding.
- **Rejected:** the `Y = sqrt(y)` coordinate for the short-way closed form. It is accurate (no other zero within 0.98 of `sqrt(y(pi)) - Y`, checked by the argument principle for `tau` from 1e-8 to 1), but needs an `asinh` per node: the fast-hyperbola category took 598 ns against 234. `xi` for every short-way closed form fails where `xi` is large: `sinh w` by angle addition cancels from about `1e20` (errors up to 179 in the stress set).
- **Truth sets** (119,531 cases): failure counts equal or lower in every category, maximum errors equal within rounding (largest change 1.74e-12 → 1.90e-12 in zero_rev category 2); per case, none more than 4 times worse above 1e-13, two better.
- **Stress sets** (quad-precision Kepler judge): the 40,000-case zero-revolution set and a new 100,000-case hyperbolic set (`t/t_p` from 1e-9 to 1, `r2/r1` from 1e-3 to 1, transfer angles clustered within 1e-12 of 0, 180 and 360 degrees): 0 failures, no velocity differing from the previous version by more than 1e-10.
- **Tests.** Lamberts-Comparison CTest 9/9 (Release, Debug), standalone 3/3.
- **Speed** (one thread):

  | Measure | Previous | Now |
  |---|---:|---:|
  | `excali_batch`, adversarial set | 404–414 ns | 259–262 ns |
  | `excali_batch`, zero_rev set | 152–155 ns | 140–143 ns |
  | `excali_batch`, multirev / harness_mixed | 170 / 123–125 ns | 170 / 124–128 ns |
  | single solves, adversarial hyperbolic categories 11–14, 18 | 356–483 ns | 182–225 ns |
  | single solves, fastest hyperbolas (category 15) | 234 ns | 265 ns |
  | benchmark_mixed, every class | — | within run-to-run spread of the previous version |

- **Size.** `src/excali_solver.f90` is 1,608 lines (1,687 before): `fixed_root`, `xlow`, three `zeval` kinds, `table_xi`, `tabh_at` and the `yy` velocity path are gone; the closed form adds 22 lines.

## One region selector for zero revolutions (2026-11-04)

`zero_rev_start` replaces `table_coordinates`, `table_root` and the node-widening rules in `solve_chunk`. It returns the coordinate, the starter and an accuracy class (0: 3 nodes at bound/256; 1: 8 nodes at bound/8; 2: 8 nodes at bound/4), and `fast_coordinate` alone turns the class into the rectangle. Every zero-revolution region, its starter and its rectangle are listed in one comment table (and in the README).

- **Results identical** in 119,526 of 119,531 truth cases (bit for bit). The other 5 (adversarial categories 11 and 14) are near-parabolic hyperbolas with `w` just above 0.3. They now get the 8-node rectangle the series starter is meant to have; before, they fell through to 3 nodes at bound/256. Both versions are at rounding (2e-15 to 2e-14).
- **Stress sets** (40,000 zero-revolution, 100,000 hyperbolic): 0 failures, no velocity differing from the previous version by more than 1e-10. Tests: CTest 9/9 (Release, Debug), standalone 3/3.
- **Code generation.** Calling the selector inside the geometry loop cost 8–13 ns per solve. A separate loop costs nothing measurable. Splitting the hyperbolic closed form into its own routine, a module-level selector, or arithmetic widths instead of `select case` changed nothing.
- **Speed** (best of 3–15 interleaved runs, against the previous commit):
  - `excali_batch`: equal or faster on every set (zero_rev 139 → 137 ns, adversarial 256 → 248, multirev 169 → 168).
  - Single solves: equal or 1–8% faster in every truth category.
  - Circular-transfer microbenchmark: best 152 → 157 ns, mean 158 → 162, within this machine's run-to-run spread (the same binary measured 152–166).
  - benchmark_mixed: every class within 1 ns of the previous version, same maximum errors.
- **Size.** `src/excali_solver.f90`: 1,601 lines (1,608).

## Multiple revolutions on a single path inside the tables (2026-11-04)

The multi-revolution table rectangle no longer carries a certificate, and the certificate code is gone (`rect_ratio` computes `Q0` and `Q1` only; `fast_accept` only moves the root). `general_root` now serves multiple revolutions off the tables only (`abs(tau) > 0.9`): 28 cases of the truth sets, against 639 before.

- **Normalized table.** The old `mr_v` (16×16 per slice, `v` itself) was off by up to 8 times `abs(v - v*)` near the fold and 20% of `min(v*, pi - v*)` elsewhere; the certificate hid that. The new `mr_q(32,16,2,11)` stores `q = (v - v*)/(sigma (P - v*))`, `P` the pole on the branch's side, on one half-grid in `abs(sigma)` per branch.
  - **Normalizations tried** (worst starter error relative to the rectangle's bound, 1,500 random cases including `m` between slices up to 1,000):

    | Table | Near the fold (`1e-3 <= abs(sigma) < 1e-2`) | `abs(sigma) > 0.9` |
    |---|---:|---:|
    | `v`, 16×16 (old) | 800% | 0.5% |
    | `(v - v*)/sigma`, 32×32 | 2.2% | 15% (interpolated `v*` error at the pole) |
    | `q`, one grid across `sigma = 0` | 1,500% (`q` jumps at `sigma = 0`) | 0.15% |
    | `q`, half-grids, 16 `tau` | 7% | 0.3% |
    | `q`, half-grids, 32 `tau` (kept) | 2.5% | 0.17% |

  - End-to-end in Python (3,000 cases, `abs(sigma) >= 1e-2`): one 8-node rectangle at bound/8 gives every root to the truth's precision (3e-13); the starter is at most 0.49 of the half-width from the root.
- **Near the fold** (`abs(sigma) < 1e-2`, or `t` within the 1e-6 margin of the table's `t_min`): `mrev_fold`.
  - One 8-node ratio of `D = T' sin^4 v` at `min(v*, pi - v*)/8` about the table's `v*` (within 6e-5 of that bound) gives `v*`, and `t_min = T(v*)` decides feasibility exactly.
  - The starter is the fold series `v* + k s (1 - T''' k s/(6 T''))`; in Python it is within 0.6% of `abs(v - v*)` for `abs(s) < 3e-2`.
  - It replaces the 32 + 24-node `mrev_global`/`branch_fixed` pair for these cases.
- **Rejected:**
  - A table-free starter, a cubic Hermite inverse of `rho(v)` from the pole and fold slopes. It fails for `abs(tau) > 0.7`, where the `sqrt(y)` branch points crowd an end.
  - The two-root rectangle (`research/closed-form/two-root` in Lamberts-Comparison), which only contains both roots for `abs(sigma) < 1e-2`.
- **Truth sets:**
  - multirev: identical summary (0 failures, maximum 3.66e-12); per case 9 better and 3 worse by more than 4 times (worst 8e-13).
  - Near-minimum adversarial category 10: failures above 1e-10 drop from 172 to 161; the maximum goes from 1.1e-8 to 1.6e-8; per case 83 better, 76 worse. These are the cases within a few ulp of `t_min`, where `abs(v - v*)` is about `sqrt(eps)` and both methods are limited by the rounding of `t_min` itself.
  - Every zero-revolution result is bit-identical to the previous commit except one (one rounding, from computing `Q1/Q0` directly).
- **Stress sets:**
  - Multi-revolution, 24,000 cases including 6,000 infeasible: 0 failures, 0 feasibility disagreements. Where velocities differ by more than 1e-8 (483 cases, all near the fold), the new version is 10 times closer to `r2` in 44 and the previous one in 29; worst arrival error 2.6e-9 against 2.9e-9.
  - Zero-revolution (40,000) and hyperbolic (100,000): unchanged, 0 failures.
- **Tests:** CTest 9/9 (Release, Debug), standalone 3/3. benchmark_mixed maximum errors: multirev_1 5.1e-13 → 7.9e-14, multirev_long 8.2e-13 → 2.8e-13, multirev_2_3 2.0e-13 → 2.3e-13.
- **Speed** (best of 3, one thread):

  | Measure | Before | Now |
  |---|---:|---:|
  | Single solves, near-minimum category 10 | 899 ns | 456 ns |
  | Single solves, multirev set | 214 ns | 215 ns |
  | `excali_batch`, multirev set | 169 ns | 163 ns |
  | `excali_batch`, adversarial set | 257 ns | 165 ns |
  | Circular-transfer microbenchmark, mean of 15 (best) | 162 ns (157) | 163 ns (162) |

  Making `mrev_fold` a module procedure instead of an internal one was slower (166 ns).
- **Size:** `src/excali_tables.inc` grows by about 1,860 lines (the 11,264-value `mr_q` against 2,816 for `mr_v`).

## Near-parabolic series final at the rounding floor (2026-11-05)

Lamberts-Comparison CI (Linux x86-64) failed `test_excali`: 4 of 10,011 cases within 1e-12 of the parabolic time returned status -4. With `X` around 1e-13, `T - t` at the rectangle's nodes is a few hundred ulps, and on x86-64 one node rounded to exactly 0, so `Q1/Q0` was NaN. The region formula used to catch these; since the single path there was no recovery.

- **Fix.** `near_parabola_x` also returns the relative size `rc` of its second-order term. When `|rc| < 1e-8` the dropped third-order term is about `rc^2`, so the series is the root to rounding and no rectangle is evaluated (accuracy class -1).
- **First attempt rejected:** an absolute threshold `|X| < 1e-6` raised zero_rev category 3 (degenerate ellipses) from 5 to 115 cases above 1e-10, because there `T''/T'` is large and the series is not converged at that `X`.
- **Near-parabolic stress set** (60,000 cases, `t/t_p - 1 = ±1e-16..1e-2`, every geometry of the zero-revolution stress set):
  - previous version: 0 failures on macOS, 1,551 on Linux x86-64 (gcc 14, Docker amd64);
  - this version: 0 on both.
  - Maximum arrival error 1.8e-12 on macOS (3.5e-12 before) and 1.7e-12 on x86-64 (4.3e-12).
- **test_excali on x86-64:** parabolic worst 3.6e-14, 0 bad. Truth sets unchanged in every category.

## Multi-revolution robustness and the dead whole-interval path (2026-11-05)

A larger multi-revolution stress run (120,000 cases), plus a run with times up to 1e48 `t_min`, found three faults:

1. **Region-formula failures.** 5 cases failed (status -4) in both this version and the previous one. All were right-branch roots at transfer angles within 1e-3 of 0 or 360 degrees. `branch_fixed`'s one 24-node ratio over the whole `d` interval (length about 3) ended about 1e-9 short of its own test, with the root near the end close to the `v = 0` pole. The `d` and `v` intervals are now cut into pieces of length at most 1/2, as `zeta` already was; error estimates fall to 3e-15 or less and the failures to 0.
2. **Huge times.** At `t` up to 1e48 `t_min`, 3,116 of 18,000 cases fell back to `general_root`. The starter `v* + |sigma| (P - v*) q` rounded onto the pole. The table now stores `g = (q - 1)/(1 - |sigma|)`, which is finite at the pole, and the starter is formed as the pole distance `(1 - s)(1 - s g)|P - v*|` with `1 - s = r/(1 + s)`. That is exact as `t -> infinity`, and the starter comes back in the rectangle's own coordinate. Storing `q - 1` alone still left a 1e-9 offset at the pole (from the grid's `1 - 1e-9` end sample).
3. **The fold boundary.** At `t = t_min (1 - 16 eps)` the infeasibility test and the fold test rounded in opposite directions, and `sqrt(1 - t_min/t)` was NaN. Both tests now use the single quantity `t_min/t`.

**Dead code.** `general_root` is reached only off the multi-revolution tables (`abs(tau) > 0.9`). There `abs(b/(y0 + b)) >= 0.999985` over 4 million sampled geometries, so the whole-interval branch of `mrev_global` (`abs(b/(y0+b)) <= 0.95`) and its node tables are gone.

**Results:**
- Huge times: 0 fallbacks from `t_min` to 1e48 `t_min`.
- Multi-revolution stress: 0 failures in 120,000 cases (the previous version: 5) and 0 in 24,000.
- Zero-revolution, hyperbolic and near-parabolic stress sets: unchanged, 0 failures.
- Truth sets: unchanged in every category.
- `test_excali` on Linux x86-64 (Docker): 0 bad.
- CTest: 9/9 and 3/3 (Release, Debug).
- Batch timings: equal to the previous version.

## Confidence flag on the final rectangle (2026-11-05)

Every final rectangle again computes its second moment. `de = |Q2/Q0 - (Q1/Q0)^2|` vanishes for a single pole. When `de/L > 1e-8 R` (`L` the half-width, `R` the singularity bound), the case returns status 2, "solved, low confidence". The velocities are returned and nothing is re-solved. It costs about 1.5 ns per single solve (circular microbenchmark, best of 15) and 3-5 ns per case in batch.

- **Where it appears.** It never appears in the zero-revolution truth sets (largest `de/(R L)` = 4.8e-11), harness_mixed, dev, multirev (1.4e-9), the 40,000 zero-revolution, 100,000 hyperbolic or 60,000 near-parabolic stress sets, or in CTest.
  - It appears only within about 3e-9 of a multi-revolution minimum time: 309 cases of adversarial category 10, which places `t` a few ulps from `t_min`, and stress cases with `t/t_min - 1` from 1e-12 to 2.6e-9.
  - There the root is `sqrt(t - t_min)`-conditioned. The flagged cases' worst error is 1.6e-8, against 2.7e-11 for the unflagged ones in the same category, so the flag marks exactly the inherently inaccurate results.
- **Tests.** Status 2 counts as a failure in every test outside that zone:
  - `test_excali_standalone` and the Lamberts-Comparison tests accept only status 0 or 1;
  - `test_excali_minimum` checks `t/t_min - 1` from 1e-6 to 1e-1;
  - the stress harnesses count any other status as a failure.

  A future starter or width regression therefore shows up as a test failure, not as a wrong velocity. MATLAB's accuracy tables count status 2 as a valid solution and measure its error as usual.

## Single path for multiple revolutions off the tables (2026-11-05)

`mrev_edge` replaces `general_root` (`mrev_global`, `branch_fixed`, `ratio_root`, `zeval`) and the 24- and 32-point rules. Multiple revolutions off the tables (`abs(tau) > 0.9`) now take the same three steps as everything else, and every case in ExCALI takes one path.

- **Coordinate.** `zeta` about the crowded pole, `sin(x/2) = s0 sinh(zeta)`, `x = v` (short way) or `pi - v` (long way). There `y = y_c cosh^2(zeta)` exactly, and `T = A coth^3(zeta)/cos^3(x/2) + sqrt(y_c) cosh(zeta) (±y_c cosh^2(zeta) G(x) + a)`. Each term is evaluated directly, with `zeta`-derivatives to third order by Taylor arithmetic (`jmul`, `jcomp`). In `v`, `T'` near `v*` cancels about 30 digits once `1 - abs(tau)` falls below about `1e-10`, so a double-precision formula in `v` cannot locate the minimum there.
- **Minimum time.** One 8-node ratio of `1/T'` over half-width 2 about the large-`m` estimate puts `v*` within 3.7e-5 of its bound in `zeta` (1.8e-9 in `x`). A second 8-node ratio at bound/16 then reproduces a 32-node ratio's `v*` to rounding (3.7e-16 relative). Feasibility decided by `t_min = T(v*)` matched 50-digit minima within 2e-15 to 4e-15 in 40 random cases. That is inside the 16-ulp `t = t_min` tolerance.
- **Starter** (`Delta = (t - t_min)/abs(t_min - A)`, `A = n pi abs(b)^1.5/4`):
  - Near the fold: the fold series in `zeta`.
  - Crowded side, short way: the layer cubic `2w^3 - D w^2 + 1 = 0` fitted at `zeta*`. Below `zeta = 2.5` it uses `alpha coth^3(zeta) + beta cosh(zeta)` fitted exactly at `zeta*`, with `cosh` taken at the layer-only root. The plain `atanh((A/t)^(1/3))` reached 0.24 of the bound at `abs(tau) = 0.91`; the fit cuts that to 0.04.
  - Crowded side, long way: `atanh`, the fold model, the plateau cubic or the anchored body.
  - Far side: the body limits simplify to `4 theta cos^3(x/2) = n pi + (x + sin x)` (short way) and `n pi - (x + sin x)` (long way).
    - Short way: three fixed Newton steps in log form invert it (6e-6; replaced by a table on 2026-11-06, see below). Within `8 v*` of the far pole the inverse is final; otherwise its secant slope from `v*` sets the fold cubic. The cubic alone overshoots by about `v*/2` as the root nears the pole: 0.34 to 3.5 of the bound for `(pi - v)/v* < 2`, where the body inverse is within 1e-3.
    - Long way: the body minimum takes two Newton steps (5e-8). Each branch takes two steps in `sqrt(log Tb - log Tb_min)`, which is regular through that minimum (1e-6). (Replaced 2026-11-06, see below.)
  - The four-term fold model takes three steps in `x` or `1/x` (1e-4). (Replaced by Ferrari's formula 2026-11-06.)
  - All cubics are solved in closed form; `cubic_pos` also replaces `long_d`'s inline cubic.
- **Rectangle.** 8 nodes at bound/4. It is in `zeta` when the starter has `x < 1`, otherwise in `x`, or in `pi - x` above `3 pi/4`. In `x` near `pi`, `pi - x` keeps only absolute precision: the far-branch velocities were up to 30 times less accurate than the old path's until this was added.

Validation:

- **New stress set, `abs(tau) > 0.9`.** 10,000 geometries × 4 time bands:
  - transfer angle `10^-7` to `0.4` rad from 0 or 360 degrees, `1 - r2/r1` from `1e-9` to `0.1` or 0;
  - both directions (an earlier run used direction +1 only, which never reaches the long way);
  - `m` from 1 to 30,000;
  - `t/t_min - 1` in `[1e-12, 1e-8]`, `[1e-8, 1e-4]` and `[1e-4, 1e4]`, plus infeasible times.

  | | old path | `mrev_edge` |
  |---|---|---|
  | status -4 | 5,890 of 40,000 | 0 |
  | status 2 | 0 | 6,936, all with `t/t_min - 1 <= 2.7e-9` |
  | worst arrival error, `t/t_min - 1` in `[1e-12, 1e-8]` | 5.4e-12 | 5.6e-12 |
  | worst arrival error, `[1e-8, 1e-4]` | 5.2e-9 | 6.1e-12 |
  | worst arrival error, `[1e-4, 1e4]` | 3.4e-4 | 3.4e-4 (same case) |
  | 10 times worse than the other, where both solve | 205 | 38 |

  Arrival errors are by quad-precision Kepler propagation. In all 38 cases where `mrev_edge` was 10 times worse, the two velocity vectors differ by at most 4.7e-15. Arrival errors at large `m` and long `t` sit at the rounding floor: in the worst case, one ulp in `v1` moves the arrival error from 1.0e-4 to 2.75e-4. Feasibility disagreed in 693 cases. All were below `t_min`, where the old path failed with -4 and `mrev_edge` returned 5. In 29 sampled cases, 50-digit minima put `t` below `t_min` by 5e-9 to 1e-5.
- **Extreme set.** 5,000 geometries with transfer angles down to `1e-12` rad and `1 - r2/r1` down to `1e-15`. The old path failed in 10,498 of 20,000 cases, `mrev_edge` in none. Its worst arrival error, 1.5e-4 at `m = 30,000` and `t/t_min ~ 1e4`, is again at the one-ulp floor.
- **Everything else.**
  - Truth-set summaries are identical to the previous version.
  - Stress sets show 0 failures: 40,000 zero-revolution, 100,000 hyperbolic and 60,000 near-parabolic.
  - Multi-revolution 24,000 and 120,000: results unchanged, with status 2 only within 2.6e-9 of `t_min`.
  - Huge times: all 18,000 solved.
  - CTest passes 3/3 here and 9/9 in Lamberts-Comparison. On Linux x86-64 (Docker `gcc:14`, amd64), `test_excali` passes and a 10,000-case `abs(tau) > 0.9` stress run matches macOS.
  - No case with `abs(tau) <= 0.9` reaches `mrev_edge` in the 120,000-case set.
  - Rerun with both directions: the earlier 120,000-case multi-revolution and huge-time sets used direction +1 only, so the table path's long way had not been stress-tested. Results: 0 failures, status 2 only within 2.5e-9 of `t_min`, worst arrival error 1.9e-9 (2.8e-9 for the reference version); all 18,000 huge-time cases solved.
- **Speed.** `abs(tau) > 0.9` single solves take 2.22 µs, against 2.23 µs for the old path, which fails on 7% of them. A 32-node first ratio cost 2.93 µs: `libm` calls dominate each node, about 55 ns. Batch timing on the truth sets is unchanged: multirev 216.5 against 217.7 ns, zero_rev 182 to 183 ns.
- **Size.** `src/excali_solver.f90` is 1,675 lines (1,658 before).

## Single-precision tables; no iterated step in any starter (2026-11-06)

- **Tables in single precision.** Starters need about 0.1%; float32 rounding is 6e-8. Each value is written as the shortest decimal that rounds back to the same float32. The table source went from 606 KB to 231 KB, and the compiled tables from 163 KB to 81 KB. `mr_c` keeps its 1e-6 feasibility margin (interpolation 1.0e-7 plus rounding 6e-8). Truth and stress sets are unchanged. The only differences are status-2 flips at `t/t_min - 1 = 1e-9` and `1e-10`, the flag's threshold: 3 more of 780 adversarial near-minimum cases, flipping in both directions.
- **Body limits by table.** With `mu = 1/M` (short way) or `-1/M` (long way), the body limit is `Q(x) = (1 + mu (x + sin x))/cos^3(x/2) = 4 theta/M`. One family covers both ways.
  - Long-way minimum: `x_b = (8a/3)(1 + a^2 poly(a^2))`, `a = 1/M`, degree 4, within 2e-8. `Q(x_b) - 1` is evaluated directly, without cancellation; at a stationary point the error in `x_b` enters only to second order. Deriving it from `Tb_min = 1/(3 sin(x_b/2))` instead is first-order in that error, and at `m = 20000` it swamped the plateau depth (`mu^2` = 2.5e-10).
  - Inverse tables (8 `mu` points by 16), normalized so each value tends to a finite limit at both ends:
    - `x/xq` (short way) and `(x - x_b)/(xq - x_b)` (long way) up to `pi/2`, with `xq` the quadratic root about the origin or the minimum;
    - `cos(x/2) Q^(1/3)` beyond `pi/2`, shared by both ways in signed `mu`.

    Within 1.3e-4 (short way) and 2.7e-4 (long way) of `min(x - x_b, pi - x)`; 384 values.
  - Anchored body (long way, crowded side): the quadratic through `(0, A)` and the minimum, `x = x_b w/(1 + sqrt(1 - w))`. Within 1.3% of `x` (worst at `m = 1`). Its slope to the plateau is then explicit, so no inverse is needed.
  - Kappa-body (long way, far side): the layer term `cc/d^2` is bracketed by two independent inverses, without the layer and with it at `d*`. One linear interpolation of the residual gives the root within 0.037 of the bound. The previous version took three sequential inverses (0.007); two sequential inverses give 0.051, one gives 0.42.
- **Fold model by Ferrari.** `g(x) = (x-1)^2 (a2 + 2c/x + c/x^2)` exactly, so in `w = 1/x` the quartic `c w^4 + (a2 - 3c - dh) w^2 + 2(c - a2) w + a2 = 0` is already depressed. Ferrari's resolvent cubic (`depressed_max`) puts both roots on `w^2 - s w + k = 0`: the left root is `1/w+`, the right root `w+/k`. This matched bisection to 1e-10 (left) and 6e-6 (right) in 20,000 cases.
- **Starter error per kind** (Python mirror, 3,000 cases, error relative to the bound): unchanged except the kappa-body (0.007 to 0.037). Body 0.049, g-model 0.002, short-way fold cubic 0.124, all as before.
- **Results.**
  - Truth sets identical to the single-precision-table version.
  - zs2, hs, ps, ms (24k) and ms4d (120k): identical.
  - `abs(tau) > 0.9` stress, 40,000 cases, and the extreme variant: 0 failures. 37 and 6 cases are 10 times worse than the old path, against 38 and 7 before.
  - `mrev_edge` timing 2.35 to 2.16 us per solve, because the lookups are cheaper than the Newton steps.
  - Solver 1,669 lines (1,675 before).
- **Smaller multi-revolution root table.** `mr_q` moved from a uniform 32 `tau` × 16 `abs(sigma)` grid to 16 × 12: `tau = 0.9 sin(1.45 x)/sin(1.45)` with `x` uniform (one `asin` per lookup), and points uniform in `sqrt(abs(sigma))`. That is 4,224 values instead of 11,264, and more accurate. In 4,000 random cases (`m` from 1 to 1,000, `abs(sigma)` from `1e-2` to 1) the worst starter error relative to the bound is 1.4%, against 2.8% for the old grid; on another seed 0.97% against 1.1%. Both worst cases sit near `tau = -0.89`, `m = 2`. Uniform 16 × 16 reaches 5.4%, and uniform 16 × 8 7.4%.
  - Results: truth sets unchanged (adversarial category 17 maximum 2.3e-14 to 5.4e-14). 7,887 of the 10,000 multi-revolution truth cases change in the last bits, at most 2.4e-11 relative, with every summary the same. zs2, hs, ps, ms, ms4d and both `abs(tau) > 0.9` stress sets are identical. Timing unchanged.
- **Table totals.** 20,352 values (606 KB source, 163 KB compiled) became 13,696 values (155 KB source, 55 KB compiled).
- **Linux x86-64** (Docker gcc:14, amd64): CTest 3/3; the comparison repository's ExCALI test agrees with the contour solver in all five classes (0 bad); the `abs(tau) > 0.9` stress set (10,000 cases) and the extreme variant have no `-4`.

## One elliptic table (2026-11-06)

The zero-revolution elliptic starters `tab` (`abs(tau) <= 0.9`, split at `s = 1/2`) and `tabp` (`tau >= 0.75`, split at `v = pi/2`) became one table, `tabe`. It uses `tabp`'s layout for every `tau` in `[-0.9, 1-1e-6]`, on a grid uniform in `sign(tau)(1 - sqrt(1 - abs(tau)))`, so it is fine toward both ends. The pole side stores `(pi-v)/(s1 (K/T_half)^(1/3))`, `s1 = (T_half/t)^(1/3)`; the parabola side stores `v^2/(s2 (s2 + 2 e0))`, `s2 = (t-t_p)/(T_half-t_p)`. With the old one-sided grid (`1 - sqrt(1 - tau)`) the same layout reached 27% at `tau = -0.7`; the symmetric grid fixes that.

- **Size.** 40 `tau` points by 32: 2,560 values instead of 4,096. Ellipse starter formulas 8 to 6 (series, the table's two sides, `long_d`'s three pieces). Table totals 13,696 to 12,160 values.
- **Starter error** (Python mirror, 40,000 cases, relative to `min(v, pi-v)`):

  | `tau` | max error | rectangle |
  |---|---|---|
  | `[-0.9, -0.8)` | 5.9% | 8 nodes, bound/4 |
  | `[-0.8, -0.6)` | 1.5% | 8 nodes, bound/8 |
  | `[-0.6, 0.4)` | 0.14% | 3 nodes, bound/256 |
  | `[0.4, 1)` | 3.2e-5 | 3 nodes, bound/256 |

  The old `tab` was within 0.11% for `abs(tau) < 0.75` and 3.9% to 0.9, with 8 nodes at bound/8 from `-0.75`. `-0.75 <= tau < -0.6` now takes 8 nodes, and `-0.9 <= tau < -0.8` bound/4.
- **Results.** Truth sets: zero_rev, harness_mixed, multirev and infeasible identical; adversarial category 16 maximum 6.8e-16 to 9.3e-16, dev category 1 7.22e-15 to 7.24e-15. zs2 (40k), hs (100k), ps (60k): 0 failures, no velocity differs from the previous build by more than 1e-10. ms, ms4d, `abs(tau) > 0.9` stress and the extreme variant: identical.
- **Timing** (20,000 random zero-revolution ellipses, interleaved, machine under load): single 178-184 ns before, 177-179 after; batch 110-115 before, 111-117 after. Unchanged within noise.
- **Linux x86-64** (Docker gcc:14, amd64): the comparison repository's ExCALI test, 0 bad in all five classes; the `abs(tau) > 0.9` stress set and the extreme variant have no `-4`.
- **Alternatives studied** (Python mirror of the rectangle, same error measure):
  - Two rectangles with a 12×12×2 table (288 values) reach rounding level, but a second rectangle costs 41% single and 55% batch.
  - A fixed-node rectangle over all of `[0, pi]` in `X = v^2`, then a local rectangle, reaches rounding level for `abs(tau) <= 0.9` with no table, but fails toward `abs(tau) = 1`, where a singularity approaches the interval's end.
  - Izzo's starter and the bare pole and parabola asymptotes miss by about 100% of the bound near the ends, even with three rectangles.
  - No table reaches `tau < -0.9`: the long-way layer of width `eta^(2/3)` needs `long_d`.

## One rectangle size; polynomial body fit (2026-11-07)

- **One rectangle.** Every rectangle now has 8 nodes. Zero-revolution rectangles are all at half-width bound/4 (every starter is within 6.4% of the bound); multi-revolution rectangles stay at bound/8, because the other branch's root can be as close as twice the bound and `t_min`'s rounding noise is largest there. The 3-node rule, its compile-time trigonometry tables and the per-region accuracy classes are deleted; `zero_rev_start` only marks a near-parabolic series that is already the root.
  - Cost of 3 to 8 nodes, measured alone: 6 ns (3% single, 5% batch) on random ellipses.
  - A first version also widened multi-revolution rectangles to bound/4. It returned adversarial case 738 (category 10, m = 20, t/t_min - 1 = 1e-14) as status 0 with error 4.7e-9, where the previous build flags it status 2 (error 1.4e-9). Keeping bound/8 there restores the flag.
- **Body fit.** `tabb` (64×2 values) became a degree-5 least-squares polynomial on each half of `u` (`bb`, 12 coefficients, in `4u-1` and `4u-3`): within 1.4e-5 of `min(v, d)` against a 40-digit reference. The generator's `P_body` is now cancellation-free near the parabola end (the old double-precision form lost all digits below `v = 1e-2`; the table's first point was clipped there). This follows the existing fitted polynomial `bt_db`.
- **Dead code.** The cube root `(t_p/t)^(1/3)` in `zero_rev_start` fed only the deleted `tab`.
- **Results.** Truth sets: infeasible and multirev identical; every other change is at rounding level (largest: zero_rev category 4 maximum 2.4e-13 to 4.3e-13; adversarial category 11 1.1e-14 to 2.7e-14). hs, ps, zs2, ms, ms6, ms7 identical. ms4d: 0 failures other than status 2; status-2 flags 19,542 to 19,765 (all within 2.5e-9 of `t_min`).
- **Timing** (interleaved): random ellipses single 177 to 184 ns, batch 111 to 113; zero_rev + multirev batch, one thread, 156 to 158 ns.
- **Size.** Solver 1,634 to 1,591 lines; table values 12,160 to 12,032 plus 12 coefficients.

## Single-case path; where single-call speed went (2026-11-07)

Every merged version was timed on the same cases (zero_rev.csv 100,000 and multirev.csv 10,000, shuffled, one thread, best of 7, two interleaved passes; machine under load, ns per case):

| Version | Zero-rev single | Zero-rev batch | Multi-rev single | Multi-rev batch |
|---|---|---|---|---|
| 10-27 tables, batch entry (0c81d2c) | 183 | 167 | 197 | 158 |
| 10-27 one code path (6affa43) | 216 | 163 | 213 | 168 |
| 11-04 #6 region formulas | 266 | 214 | 222 | 178 |
| 11-04 #7 single path for ellipses | 204 | 147 | 220 | 170 |
| 11-06 #9, #10 | 206 | 151 | 223 | 172 |
| 11-06 #11 compact tables | 205 | 153 | 229 | 182 |
| 11-06 #12, 11-07 #13 | 207-216 | 154-162 | 230 | 181 |
| this change | 190 | 157 | 221-229 | 182 |

- **Single calls.** The largest single-call cost was "one code path" (`excali_one` as a block of one in `solve_chunk`, +33 ns): the block's arrays and stage loops only pay when several cases overlap. `excali_one` is a straight-line routine again. The stages live in `src/excali_stages.inc`, included in the `contains` part of both `solve_chunk` and `excali_one`, so the formulas exist once and each host inlines its own copy. Zero-revolution single solves 211 to 190 ns; batch unchanged.
- **Agreement.** No status differs between `excali_one` and `excali_batch` on any dataset. Velocities agree to rounding (at most 8e-15 relative on zero_rev, dev, harness_mixed, sweep_zero); where the problem amplifies rounding they differ up to 1.6e-12 (multi-revolution near `t_min`) and 2.3e-10 (adversarial ill-conditioned cases). The cause is different multiply-add fusion in the two inlined copies; neither is more accurate.
- **Multiple revolutions** crept up about 15% over #6, #9-#11 and #13 with no single cause; the `asin` in the `mr_q` index (#11) costs 1-2 ns.
- **Results.** Every validation summary (truth sets, zs2, hs, ps, ms, ms4d, ms6, ms7) is identical to the previous build. CTest 3/3. Linux x86-64 (Docker): comparison ExCALI test 0 bad in all five classes; the multi-revolution stress sets have no `-4`.

## Plain-double f,g velocities; no OpenMP region for small batches (2026-11-08)

**f,g velocities.** Near the parabola and the short-way branch point the Lagrange f,g velocities were evaluated in double-double. They are now plain double, `v1 = (r2-r1 + (y/|r1|) r1)/g`, `v2 = (r2-r1 - (y/|r2|) r2)/g`. On the 1,000,009-case hard mixed dataset (Apple M1 Pro, `excali_one`, against the dataset's reference velocities):

| Class (cases) | | p50 | p99 | p99.9 | max |
|---|---|---|---|---|---|
| hyperbolic (333,333) | double-double | 3.95e-16 | 2.80e-15 | 2.76e-14 | 2.40e-12 |
| | plain | 4.06e-16 | 2.81e-15 | 2.75e-14 | 2.40e-12 |
| parabolic (333,333) | double-double | 2.75e-16 | 2.94e-15 | 2.69e-14 | 7.67e-11 |
| | plain | 2.75e-16 | 2.94e-15 | 2.69e-14 | 7.67e-11 |

The two evaluations differ by at most 4.3 ulp on the hyperbolic cases (p99.9 2.0) and 21 ulp on the parabolic ones (radius ratio near 150, where `1 - y/|r2|` cancels; double-double is closer to the reference in about half the changed cases, since `y` carries its own rounding). The truth suites show no new failures and max errors within a few percent of before. Time per case, hyperbolic class, against ivLam through the same harness: 218 -> 199 ns (ivLam 200); short-way cases near the branch point (`xi`) 233 -> 203 (ivLam 183); short-way table cases 218 -> 205 (ivLam 206); long-way cases unchanged at 127-156 (ivLam 193-200).

**Small batches.** `excali_batch` no longer enters an OpenMP region for batches of at most 8 blocks: entering one costs 200-300 ns per call even when its `if` clause keeps it on one thread. N = 1 in an OpenMP build: 409 -> 230 ns (serial build about 200 ns). A batch of one case now runs `excali_one` itself (no block arrays): about 200 -> 157 ns per call in either build.

## Parameter audit: each path-choosing constant measured (2026-11-09)

Every constant that picks a path was checked against measurements. References are exact: for each double-precision input, the quad-precision root by bisection and quad-precision Lagrange velocities (cases in random 3-D orientation, unless noted).

**Series switch (was `x < 0.3`, now `x < 0.75`, 18 terms, window `|X| <= 1.1`).** Below the switch, roots are refined in `X = ±x^2` with the parabolic series (`tools/pser.py` gives the exact coefficients); above it, the closed form. The closed form cancels: `F` loses `1.5/x^2` ulps and `F'` about `1e3` ulps at `x = 0.3` (190 at 0.5, 10 at 1). With 10 terms the series held only to about `x = 0.45`. Velocity error p99/max in eps, by root:

| root `v` or `w` | 0.30–0.38 | 0.38–0.45 | 0.45–0.53 | 0.60–0.67 | 0.75–0.82 |
|---|---|---|---|---|---|
| before (0.3, 10 terms) | 84 / 120 | 55 / 106 | 42 / 74 | 31 / 68 | 19 / 43 |
| after (0.75, 18 terms) | 7.7 / 14 | 7.0 / 12 | 7.2 / 11 | 7.9 / 16 | 19 / 43 |

Past 0.75 the closed form's excess is at most 2× the floor; 20 terms (to 0.9) cost 2 ns more. A wider series window exposed a too-wide ellipse rectangle: `min(2|X|, ...)` ignored the `sqrt(y)` branch point at `X ~ -2 y0/b`, which approaches 0 for short, nearly equal-radius transfers (1267 eps). The bound now includes `X + 2 y0/(b + y0/2)`; this also halves the old maximum just below 0.3 (43 → 21 eps). Cost: +2.5 ns per case on the 1M mixed dataset (154.7 → 157.5 single, 140.7 → 143.2 batch).

**Near-parabolic window `|t/tp - 1| <= 0.031`.** Accuracy is identical for windows 0.001, 0.01, 0.031 and 0.1, because the rectangle is final; speed is the same within 1 ns. The window must cover `u > 0.99`, where `tabh` ends; extending `tabh` to `u = 1` also works. The series starter is within 0.3% of the bound at 0.031 and 2.9% at 0.1, and leaves the 6.4% budget near 0.2. The window is also the Lagrange f,g flag.

**Velocity switches.** With the exact root, the radial/transverse form is the more accurate (p99 2–3 eps, against f,g at 6–40). On the dataset's own cases, f,g is needed where the endpoints nearly coincide (`cos(theta/2) ~ 1`, `r1 ~ r2`). There `p*cs - c` and `s - ss^2` cancel: the radial form lost up to 1164 eps on parabolic cases at `|t/tp-1| ~ 1e-13`, and doubled the error on the short-way hyperbolas near the branch point, where f,g gave about 1 eps. Removing f,g everywhere was rejected. An axis-aligned harness had wrongly favoured that removal, because there the unit vectors are exact. f,g divides by `g ~ cos(theta/2)`: its error is 14 eps at `cs` 0.3–0.4 and 40 at 0.1–0.2, crossing the radial form's between 0.2 and 0.4, hence `cs > 0.3`. Branch-point `y` from `t` (`y < y0/4`): without it, 38 eps p99 at `1 - w/wb ~ 1e-2`; y0/2 and y0/4 are identical (3.5 eps); y0/8 doubles the error near `1 - w/wb ~ 0.05`.

**OpenMP cutoff (was 8 blocks, now 4), block size 32, dynamic schedule.** Measured over 200k mixed cases, solved in calls of N:

| | serial | parallel beats serial from | region cost per call |
|---|---|---|---|
| macOS (Apple M, 6P+2E) | 143–150 ns/case | about 300 (2 threads) to 550 (8) | 7 µs (2 threads) to 50 µs (8) |
| Linux arm64 (Docker, 8 vCPU) | 182–190 ns/case | about 40 (2–6 threads), 200 (8) | 1.3–2.4 µs, 11 µs at 8 |

No fixed cutoff suits both. Worst-case slowdown against the better of serial and parallel, over N and 2–8 threads: 128 gives 2.4× (macOS) and 2.7× (Linux); 256 gives 1.25× and 3.0×; 64 gives 4.2× and 2.0×. 128 has the smallest worst case. Block sizes 8–64 change serial time by under 2%; at large N, 32 is within 5% of the best on both platforms. Static scheduling is up to 1.5× slower with 6–8 threads on macOS (performance and efficiency cores, and case costs that differ 10×), and equal on Linux.

**Checked and kept, with their reasons in the code or README:**
- The `tabe`/`long_d` hand-off at `tau = -0.9`: `long_d` is 16% off at -0.89 and 46% at -0.86, and `tabe` ends there. tabe's worst band is 6.8% (documented as 5.9% before).
- `mrev_edge` boundaries, each moved to about 0.5× and 2× on the 120k + 2×40k `|tau| > 0.9` stress sets: the 2.5 layer limit, the 1.5·x* acceptance, the `x0 < 1` coordinate, the `ve < 0.2` v* coordinate and the 8·x* body test give identical results. The fold-series limit `Delta < 0.003/0.03` and the g-model's `mc >= 0.3` were near one edge of their working ranges; see the next section.

**Changed:**
- The `t = t_min` band is now 32 ulps (was 16): `mrev_edge`'s `t_min` is within 4e-15 (18 ulps) of mpmath.
- The multi-revolution table starter reaches 8% of its bound (`m = 1`, `tau` near -0.9, toward the pole), not the 1.4% documented before.

**Extending the multi-revolution tables past `|tau| = 0.9`:**
- `mr_c` and `mr_s` on the existing `asin` clustering meet their budgets (1e-7, 6e-5) at 128 points out to 0.97, and at 256 points to 0.99.
- `mr_q` extends on the short way (within 2.2% to 0.97), but on the long way its error toward the pole grows to 54–308% at `m = 1`.
- So only a short-way extension, to `tau = 0.97`, is viable. It would cover about 54% of the dataset's off-table multi-revolution cases (the short-way ones). Not done.

Removed: dead branches in `f_derivs` and `time_derivs` (only `v` is ever passed), the redundant `c >= 0.3` test in `rect_ratio`, and the outdated `docs/method` write-up.

Validation: truth suites equal or better than before on macOS and on Linux x86-64 (gcc:14, emulated), with the same failure counts in the known stress categories. ms4d: 120k multi-revolution stress cases, no feasibility disagreements, velocities within 4e-13 of the previous version. ctest 3/3 on macOS and Linux arm64.

## Boundary centring in mrev_edge (2026-11-09)

The audit above found two `mrev_edge` boundaries near one edge of their working ranges. Each part was swept separately on ms4d (120k) and ms6/ms7 (40k each, `|tau| > 0.9`). The table lists the max arrival error (base: 6.2e-12, 5.5e-12, 3.4e-4 by band) and the status-2 count:

| boundary | was | breaks at | works over | now |
|---|---|---|---|---|
| fold-series `Delta`, short way | 0.003 | none found (0.0005–0.1) | ≥ 2 decades | 0.003 (kept) |
| fold-series `Delta`, long way | 0.03 | ≤ 0.015 (4e-8 to 4e-5) | 0.02–0.5 | 0.1 |
| g-model `mc`, crowded side | 0.3 | 0.45 (2.5e-13 on ms7) | 0.05–0.4 | 0.15 |
| g-model `mc`, far side | 0.3 | 0.35 (2.4e-9), 0.4 (7.9e-5) | 0.05–0.25 | 0.1 |

The earlier half-value failure of `Delta` was its long-way part. The short-way value stays: raising it adds status-2 flags (ms7: 6613 at 0.003, 6690 at 0.1), and lowering it raises the max error slightly (7.4e-12). New values sit at the log-middle of their ranges.

Combined: the same max errors in every band, no ms4d feasibility disagreements, velocities within 4e-12 of the previous version, ms6 status-2 count unchanged and ms7 +12 of 40k. Truth suites identical; ctest 3/3.

## Multi-revolution table near tau = -0.9: odds-ratio storage (2026-11-26)

**The fault.** An external review of the solver suggested that the multi-revolution table starter could put the root outside the rectangle. Measured against a quad-precision root of the time equation in the solver's own coordinate:
- **Where:** `m = 1-3`, branch +1, `tau` between -0.898 and -0.845. On the long way that needs `r1 ~ r2`; with r2/r1 = 0.6 or 0.25, `tau` never gets there.
- **Starter error:** up to 23% of the bound (the 2026-11-09 audit found 8%; the code comment said 2.5%).
- **Effect:** with the half-width floored into (R/16, R/8], the root fell up to 1.79 half-widths outside the rectangle. Root errors reached 3e-8, and 34 of 41 such cases in one sweep returned status 0. Status 2 caught only 6.
- **Frequency:** 1 in 94k random long-way cases with `tau` in [-0.9, -0.6]. No truth set reached it.

**The cause.** On the pole side near `tau = -0.9` the root sits in a thin layer at pi: `pi - v` falls to 6e-4 while `|sigma|` is only 0.2-0.95. The table stored `g = (q - 1)/(1 - |sigma|)`, and the pole distance `(1 - |sigma|)(1 - |sigma| g)|P - v*|` cancels there (`|sigma| g` up to 0.92). That amplified the interpolation error of `g` about 12 times. A second contributor: the `sigma` transition into the layer, near 0.1-0.2, fell between grid points.

**The change.** `mr_q` now stores the odds ratio `w = ((1-f)/f)·(|sigma|/(1-|sigma|))`, `f = (v - v*)/(P - v*)`, on 16 points in `sqrt|sigma|` (was 12).
- The pole distance is `r w/(r w + |sigma|(1+|sigma|))·|P - v*|`, with no cancellation and one division.
- A relative error in `w` is at most the same relative error in both `v - v*` and the pole distance.

**Alternatives measured offline** (8,000 random cases per slice, half in `tau < -0.8`; worst error relative to `min(|v - v*|, pole distance)`, `m = 1, 2, 3, 8`, both branches):

| stored | 16 × 12 | 16 × 16 | 20 × 16 | 24 × 16 |
|---|---|---|---|---|
| `g` (before) | 18.8% | 9.3% | | |
| `log w` | 10.8% | 2.2% | 2.1% | 2.1% |
| `w` | | 4.1% | | |
| `1/w` | | 5.6% | | |

**Why `w` rather than `log w`.** `log w` is the most accurate, but its `exp` cost 19 ns per multi-revolution single solve. A polynomial `exp` from the exponent bits still cost 18 ns: the dependent chain is the cost, not the libm call. `w` stays within the budget: L ≥ R/16 keeps the root inside the rectangle while the error is below 6.25%.

**Results.**

| | before | after |
|---|---|---|
| Worst starter error, 720k-case map (`tau` in [-0.9, 0.9]; r2/r1 = 1, 0.6, 0.25; `m = 1-3`; both branches; `t/t0` up to 1e3) | 23.3% of the bound | 3.6% |
| Roots outside the rectangle, same map | 124 | 0 |
| Cases above 10× the double-precision floor, same map | 121 | 0 |
| Largest alpha on the stress sets (sweep at `theta = 359.22 deg`; random band; 200k random long-way) | 1.79 | 0.31 |
| Worst error on the stress sets | 3e-8 | within 5.2× the floor |

- **Truth sets** (zero_rev, multirev, adversarial, sweeps, harness_mixed, infeasible, dev): identical statuses and paths; errors equal or slightly lower. Zero-revolution results are bit-identical.
- **Size:** `mr_q` grows from 4,224 to 5,632 values (+5.6 KB).
- **Timing** (interleaved, best of 9, Apple M1): multi-revolution single 219 → 222 ns, batch 178 → 179; zero-revolution unchanged.
- **ctest:** 4/4.
- **Linux x86-64** (Docker gcc:14, emulated):
  - ctest 4/4.
  - multirev and adversarial: statuses identical to the previous build.
  - The `theta = 359.22 deg` sweep: 41 roots outside before, none after; max 5.0× the floor.
  - Two adversarial cases (752, 778; category 10, near `t_min`) return -4 on x86-64 in both builds, and status 2 on macOS. They are exact node hits: without FMA contraction `T - t` rounds to 0 at node 2 and node 1 of the final rectangle. A non-finite-node guard solves both (errors 2.3e-9 and 1.5e-9, about twice the floor). Separate change.

## Exact node hits without FMA (2026-11-26)

**The fault.** When `T - t` rounds to exactly 0 at a node or end of a rectangle, `f` is infinite, the ratio is NaN and the rectangle is rejected. On arm64, gfortran fuses `q*g - t` into one FMA, so the difference is never exactly 0. Two checks:
- 6,000 consecutive doubles of `t` across a fixed node: no failure.
- 40,000 doubles around each node crossing through `excali_one`: no failure.

Without contraction (`-ffp-contract=off`, as in a baseline x86-64 build), one double of `t` per crossing fails. Near `t_min`, `T - t` is tiny across the whole rectangle, so this is not rare there. On Linux x86-64 (Docker gcc:14, emulated), 13 of 780 adversarial near-minimum cases (category 10) hit a node:
- 2 returned -4 (752, 778): for m > 0 a rejected rectangle falls through to `mrev_edge`, which failed there.
- 11 returned `mrev_edge`'s result with status 2.

**The change.** In `rect_ratio` and `global_ratio`, only when the ratio is non-finite, the node or end where `f` is infinite is returned as the root, with error estimate 0: `T = t` to rounding there. There is no work on the normal path.

**Results.**

| | macOS (arm64) | Linux x86-64 |
|---|---|---|
| Truth sets (zero_rev, multirev, adversarial, sweeps, harness_mixed, infeasible, dev) | bit-identical | identical, except the 13 node hits |
| The 13 node hits | — | status 0, root errors 0.1–3.8× the double-precision floor (was 2 × -4 and 11 × status 2) |
| ctest | 4/4 | 4/4 |
| Timing | unchanged within noise | (emulated, not timed) |

Status now differs by platform for these cases (status 2 on macOS through the rectangle's error estimate), as it already did for other near-`t_min` cases.

## Multi-revolution table: harmonic anchor and sqrt index (2026-11-27)

**Change.** Two parts, both proposed in an external roadmap (Gemini, "HarmRat p=2" and the `sqrt(1-|tau|)` index):
- **Storage:** `mr_q` now stores the pole distance divided by a harmonic anchor, `d_ref = r/(1+|sigma|)*span/(1 - |sigma| + sigma**2*beta)`, with `beta = span*c_m*(1+tau**2)/(2*C_PI*(1+br*tau)**2)` and `C_PI = (pi/sqrt2)**(1/3)`. It replaces the odds ratio from #21.
- **Index:** the table's tau index is uniform in `sign(tau)*(1-sqrt(1-|tau|))`, which replaces the `asin` clustering.

The anchor follows the root from the fold into the thin layer at pi, so the stored ratio is smooth and needs no `exp`. The roadmap's printed `C_PI` (1.3048032993452589) is wrong in the 7th digit; the exact value comes from the table generator.

**Measured** against the quad-precision harness (root in the solver's coordinate):

| | odds ratio, asin (main) | odds ratio, sqrt index | harmonic, asin | harmonic, sqrt index (this) |
|---|---|---|---|---|
| Worst starter error, 720k-case map | 3.6% | 3.3% | 2.4% | **2.1%** |
| Largest alpha, mcliff / mband / mstress2 | 0.26 / 0.31 / 0.20 | 0.32 / 0.33 / 0.18 | 0.24 / 0.18 / 0.08 | 0.25 / 0.23 / 0.07 |
| Largest alpha, multirev truth set | 0.033 | 0.161 | 0.036 | 0.025 |

The sqrt index alone makes the odds ratio worse on the truth set; it helps only with the anchor.

- **Statuses and paths:** identical on every set, including adversarial and infeasible; zero-revolution results are untouched.
- **Accuracy:** errors at most 5.0× the floor on the stress sets.
- **Timing:**

  | | M1, interleaved best of 9 | x86-64 (GitHub runner, EPYC 7763) |
  |---|---|---|
  | Multi-revolution single | 219 → 212 ns (truth set), 186 → 178 ns (generated cases) | −4.9 ns |
  | Multi-revolution batch | unchanged | −2.4 ns |

  The saving is the `asin`.
- **ctest:** 4/4.

## Shorter dependency chains outside rect_ratio (2026-11-27)

An external roadmap (Gemini) argued that most single-solve time is outside `rect_ratio`.

**The premise.** Measured by calling `rect_ratio` 1, 2 and 3 times per case: one rectangle costs 40 ns of a 178 ns zero-revolution solve on M1 (23%) and 70 of 272 ns on x86-64 (26%). So about three quarters of the time is elsewhere, roughly as claimed (80–88%).

**Changes kept (this branch):**
- Estrin trees for `sincos_half`, `shch` and `rotate`: shorter dependent chains, the same terms.
- In `rect_ratio` case(0) (near-parabolic, X in [-1.1, 1.1]):
  - a minimax [5/5] rational for F(X), replacing the 18-term series: 2.9e-17 in F and 1.1e-16 in F' over the window, against 1.9e-15 and 1.1e-13;
  - a degree-7 polynomial for (1-cos v)/X in Estrin form, replacing the 9-term series.
  
  Coefficients from the roadmap, checked against exact series.
- **Timing:**

  | | M1 | x86-64 |
  |---|---|---|
  | Zero-rev, truth set, single | 239 → 230 ns | −2 ns |
  | Multi-rev, truth set, single | 219 → 214 ns | −5 ns |
  | Batch | ±2 ns | ±2 ns |

- **Accuracy:** the truth sets are unchanged.
  - One adversarial near-`t_min` case flips status 2 → 0, with a smaller error (1.5e-11 vs 4.0e-11).
  - Cases above 10× the double-precision floor: 29 vs 28.

**Tried and not kept:**

| Change | M1 | x86-64 | Notes |
|---|---|---|---|
| Division-free `rcbrt` (magic constant, order-4 corrections) | multi-rev +13 ns single | −3 ns | 1.7e-5 / 2.7e-16, more accurate than the current fine step |
| Removing `sqrt(1)` and `1/1` in `geometry` and `velocities` | within noise | within noise | |
| Minimax with the parabolic window raised to 0.9 / 0.95 | within noise | within noise | 22–23 cases above 10× the floor vs 28 |
| Montgomery batch inversion of 1/sin v | +10 to +23 ns | +9 to +22 ns | |
| Kind-bucketed SoA `rect_ratio` in `solve_chunk` (vectorized across cases) | batch +6 to +9 ns | batch +8 ns | also +9 with `-march=native` (AVX2) |
| GLL-10 | +2 ns | +3 ns | no accuracy gain |
| GLL-8 | −2 to −5 ns | −5 to −9 ns | loses 2 digits on hyperbolas at R/4; roots leave the rectangle at R/8 |

On x86-64, `-march=native` made `main` itself 6 ns slower.

ctest 4/4.

## All revolutions in one call: excali_solve_all (2026-11-27)

**API.** `excali_solve_all(r1, r2, tof, direction, mcap, ns, nmax, nrev, branch, v1, v2, status, half[, plane_normal])`, in normalized units like `excali_one`. It returns m = 0, then both branches of each m = 1..N_max, in that order.

**How N_max is found.** Every ellipse through both points has a ≥ s/2, so T_min(m) > m·P, where P = π s^1.5/√2 is the period of the minimum-energy ellipse; the minimum-energy transfer itself takes less than one more period. So N_max is n_up = ⌊t/P⌋ or n_up − 1, and the solve at n_up decides.

**Shared work.** The geometry is computed once. `excali_one`'s body after the geometry moved, unchanged, into `src/excali_one_body.inc`, which both routines include, so `excali_one` compiles as before: timing within noise on M1 and x86-64.

**Tests:**
- 20,000 random 3-D cases (546,068 solutions): every entry identical to `excali_one` for the same (m, branch).
- N_max agrees with the quad-precision t_min in every case.
- 3,000 geometries at t = t_min(N)·(1 ± 1e-6, 1e-10, 1e-12): N_max exact.
- New CTest `excali_solve_all` (3,000 cases, the same checks without quad precision); 5/5.

**Speed** (per solution, against an `excali_one` loop over the same list):

| N_max | 1 | 2 | 5 | 10 | 50 |
|---|---|---|---|---|---|
| M1 | 0.65× | 0.73× | 1.02× | 1.14× | 1.19× |
| x86-64 | 0.87× | 0.97× | 1.07× | 1.12× | 1.18× |

It is a convenience for all-N searches, not a speed-up below about five revolutions. The external roadmap projected 1.26–1.50×.

## C and Python interfaces (2026-11-26)

`src/excali_c.f90` adds `bind(C)` entry points:
- `excali_solve` and `excali_solve_plane` (dimensional, one case);
- `excali_batch` (mu = 1);
- `excali_batch_mu` (one mu for the batch);
- `excali_c_data_address`, a diagnostic.

They build into the shared library `excali_c`, declared in `include/excali.h`. The header started from `gfortran -fc-prototypes` and was edited by hand (`intptr_t`, `double (*)[3]`, comments). `python/excali.py` wraps the library with ctypes and NumPy.

**Bit-identity.** `tests/test_excali_c.c` (CTest `excali_c_api`) calls each C entry point and the same routine directly from Fortran (`tests/excali_c_ref.f90`), on 600 deterministic cases:
- zero-revolution and multi-revolution (m = 1–5, both branches, some infeasible);
- extreme units (positions 1e±150, mu × 1e±100);
- antipodal endpoints with and without a plane;
- invalid inputs: tof ≤ 0, NaN, mu ≤ 0, direction 0, nrev < 0, branch 0, zero radius, same ray.

Results:
- Statuses: 531 × 0, 43 × 5, 24 × -1, 2 × -2.
- Single cases and batches of 0, 1, 32 and 600 are identical: statuses, `half` and every velocity bit.
- `excali_batch_mu` reproduces the scaled mu = 1 batch bit for bit, and agrees with per-case `excali_solve` to 9.9e-15 relative, with identical statuses.
- Invalid mu gives -1 and NaN for every case.
- Passes with `EXCALI_OPENMP` ON and OFF. The ON library links libgomp.

**No copy.**
- `excali_c_data_address` returns the caller's address for an element of `R1`.
- The batch entries pass assumed-size arrays straight to `excali_batch`'s explicit-shape dummies (sequence association), so no temporaries exist.
- In Python, the test checks that the address Fortran receives equals `array.ctypes.data`, that `out=` arrays are filled in place, and that float64/int32 C-contiguous inputs are not converted.

**Python tests** (`python/test_excali.py`, 6 tests, pass against both builds):
- bit-identical to the C library called directly;
- batch vs per-case `solve` within 1e-12 relative, on 1,000 random 3-D cases including multi-revolution;
- mu = 1 vs mu = 398600 scaling;
- scalar broadcasting, invalid inputs and shape errors;
- four threads calling 20,000-case batches concurrently: identical results.

**MATLAB.** MATLAB R2026b, `build_solvers` then `test_excali_comparison` in the comparison repository, headless (`matlab -batch`): pass. That covers ExCALI's MEX routes, mixed truth 3004/3009 with 2 invalid, and 1- and 4-thread parity. MATLAB reaches ExCALI through that gateway; no separate ExCALI MEX was added.

**Overhead** (Apple M1 Pro, gfortran 16, serial library, 100k zero-revolution cases with mu = 1, best of 7; machine shared with other jobs, so provisional):

| | single (ns/case) | batch n=1 | n=32 | n=1,000 | n=100,000 |
|---|---|---|---|---|---|
| Fortran direct | 264 | 243 | 144 | 144 | 144 |
| C entry | 265 | 244–254 | 144 | 144 | 144 |
| Python (ctypes) | 5,600 | 19,000 | 755 | 156 | 145–190 |

The C layer adds nothing measurable. Python's cost is per call, not per case: NumPy's address lookup alone is about 850 ns per array, and a batch call passes ten arrays. The `ndpointer` argument types were replaced by raw addresses with explicit checks, which took the per-call cost from 9.5 µs to 5.6 µs (single) and from 27 µs to 19 µs (batch of 1).

Not done: a compiled extension module (nanobind or the C API) for lower per-call cost, and a separate ExCALI-only MEX gateway.

## Removals and a moved folder (2026-11-27)

- **Hash check removed:** the `original_hashes` CTest, `cmake/verify_original.cmake` and `original/SHA256.json`. The v0 and v1 files stay byte-for-byte as imported; git history records any change.
- **`docs/validated_sources.json` removed:** stale hashes of old sources, read by nothing.
- **Profile-guided build removed:** the `EXCALI_PGO` option and `examples/pgo_train.f90`. Measured on the current solver (M1, interleaved, best of 3):

  | | Single solves | Batches |
  |---|---|---|
  | PGO vs normal build | −5% to +6% (zero-rev truth set 230 → 218 ns, multi-rev 205 → 218 ns) | 4–14% slower (multi-rev 178 → 202 ns) |

  The 4% gain recorded earlier no longer holds.
- **`excali_solve_all` removed (#25):** an `excali_one` loop over m returns the same results and is faster below about 5 revolutions; it was only 1.19× faster at N_max = 50. `excali_one`'s body is back inline, identical to its text before #25, so `excali_one_body.inc` is gone.
- **Adapters moved:** the ExCALI v0/v1 adapters moved from `src/` to `adapters/`; `src/` now holds only the solver and the C shim.
- **README claims re-measured:**
  - `benchmark_mixed` on M1: 0.80× ivLam overall, 0.69–0.98× per class, 0.48× infeasible.
  - Maximum error lower than ivLam in every class except `hyperbolic_fast` (3.1e-15 vs 2.9e-15).

  It previously said 0.88× and lower error in every class.

## Cheaper rectangle when the starter is accurate (2026-11-30)

**Change.** Each case's cost now follows its difficulty:
- **Easy cases:** where the starter is known to be within 0.3% of the singularity bound R (near-parabolic series; the hyperbola table `tabh`; the ellipse table `tabe` for tau >= -0.6), `zero_rev_start` marks the case easy.
- **The easy rectangle:** a 4-point Gauss-Lobatto rule (nodes ±1/sqrt5, weights 5/6; ends weight 1/6, end derivatives used) on a half-width of R/64 (floored to a power of two, so R/128 to R/64). It replaces 8 Gauss-Legendre nodes at R/4. The starter error then puts the root at most about 0.4 half-widths from the centre.
- **Everything else** (long-way ellipses tau < -0.6, the large-w hyperbola closed form, multiple revolutions) is unchanged.

**Accuracy** (quad-precision harness; truth sets zero_rev, multirev, adversarial, sweeps, harness_mixed, infeasible, dev; stress sets mstress2 and mcliff_l):
- Statuses: identical on every set.
- Worst error/floor: unchanged except dev (4.8 → 8.9).
- Cases above 10× the floor: zero_rev 27 → 29.
- Velocity percentiles: unchanged.

**Timing** (M1, OpenMP off, best of 3; the 60,266 zero-rev ellipses ExCALI v1 solves; ns per case):

| | Single | Batch |
|---|---|---|
| ExCALI before | 159 | 138 |
| ExCALI after | 147 | 125 |
| ExCALI v1 serial kernel | 147–149 | 107 |
| ExCALI v1 vector kernel | 151–153 | 91 |

The rectangle stage alone went from 41 to 26 ns.

**Tried and not kept:**

| Change | Result |
|---|---|
| Bilinear `tabe` lookup for easy ellipses | Starter −8.5 ns, but too coarse for the R/64 rectangle: alpha up to 2.1, errors up to 1,500× the floor |
| Unit vectors by one reciprocal | Geometry −2 ns; flips 7 adversarial statuses and doubles the worst adversarial velocity error |
| One reciprocal per node for 1/sin v, 1/(qg-t) and 1/q | Rectangle 27 → 31 ns (slower, as in October) |
| Division-free cube root in the starter | No change |

## Vectorized batch path for common ellipses (2026-11-30)

**Change.** `excali_batch` sends the common case to a new routine, `lean_chunk`: zero-revolution ellipses off the near-parabolic window with `tau >= -0.6` (the cases the easy 4-point rule already covers). `solve_chunk` handles every other case, unchanged.
- **Same formulas:** `lean_chunk` evaluates the stages' formulas (`geometry`, `zero_rev_start`, `fast_coordinate`, `rect_ratio` kinds 0/1/2, `fast_accept`, `velocities`) as structure-of-arrays loops over the 32-case block.
- **Data layout:** there is no frame type and one short loop per stage. After the starter, the eligible cases are packed into contiguous arrays (trig-node cases first, X-series cases after).
- **Vectorization under the default IEEE flags:** gfortran won't if-convert a branch that contains a division or square root while trapping math is on, and it sinks a `merge` arm computed only for that `merge` into such a branch. So every `merge` selects values already stored in arrays (candidates are computed in one loop and selected in the next). There is no `.or.` or nested `merge` in a vector loop, and no `max`/`min` (their NaN handling branches).
- **Scalar loops:** only the input packing, the table reads (`tabe`), the case packing and the result scatter.

**Why it is faster.** The general stages ran one case at a time through long dependent chains: geometry, starter, a rectangle with a reciprocal and a square root per node, then velocities. Vectorizing them halved the work per case. The eligible cases went from 128 to 64 ns. Only the starter's table reads and the packing remain scalar.

**Timing** (M1 Pro, OpenMP off, best of 3; ns per case):

60,266 zero-revolution ellipses ExCALI v1 solves (from the zero_rev truth set):

| | Single | Batch |
|---|---|---|
| ExCALI before | 147 | 125 |
| ExCALI after | 147 | 81 |
| ExCALI v1 serial kernel | 149–153 | 108–111 |
| ExCALI v1 vector kernel | 152–157 | 92–94 |

Truth sets, batch (interleaved, best of 9 × 3):

| Set | Before | After |
|---|---|---|
| zero_rev | 142 | 130 |
| sweep_zero | 137 | 122 |
| harness_mixed | 110 | 113 |
| multirev | 179 | 180 |
| adversarial | 187 | 199 |

- **Mixed sets:** the two that get slower pay for the lean front end on cases that then fall back (hyperbolas; ellipses with tau < -0.6, which are common in adversarial).
- **Multiple revolutions:** those cases skip `lean_chunk` entirely.
- **Single solves:** unchanged (`excali_one`).

**Accuracy.**
- **Statuses and half flags:** identical between batch and `excali_one` on every set (zero_rev, adversarial, harness_mixed, sweep_zero, dev, infeasible, multirev, sweep_multi, tiny, kinds, fold, mstress2; about 370,000 cases).
- **New reference:** a quad-precision velocity reference (geometry, root of `T(v) = t` and Lagrange f,g in real128 from the exact double inputs) for zero-revolution ellipses. Errors before → after, in eps:
  - zero_rev: p50 1.7 → 1.7, p90 9.1 → 9.2, p99 841 → 838.
  - Mean error: 124.6 → 117.6.
  - The differences go both ways (1,349 cases worse by over 2×, 1,272 better), so they are rounding differences.
  - The heavy tail is the problems' own conditioning and is the same for both.
- **Velocity formulas kept:** unit vectors by division, `q = (1 - rs)/(1 + sqrt(rs))` beyond a factor 2 in radius, radial/transverse velocities.
- **Linux x86-64** (Docker gcc:14, emulated; correctness only): statuses and half flags identical; velocities within rounding of the general stages.
- **CTest:** 4/4 with and without OpenMP; OpenMP output bit-identical to serial.

**Tried and not kept:**

| Change | Result |
|---|---|
| One long loop per block (no stage split) | 110–120 ns on the eligible cases (out-of-order overlap limited, nothing vectorized) |
| Stage loops with indirect indexing (no packing) | Nothing vectorizes; 105 ns on the eligible cases |
| Unit vectors and ratios by reciprocal | −6 ns, but up to 5× the error near transfer angles of 0 and 180 degrees (cs, ss cancel) |
| Both tabe sides' cube roots without a branch | No gain (81–82 ns) |

**Flag finding.** `-fno-trapping-math` vectorizes the same code without the rewrite, with identical results. Passed through `CMAKE_Fortran_FLAGS` it had no effect, because the target options add `-fno-fast-math` after it, which turns trapping math back on (that is why the October test of the flag found no gain). The library keeps the shared `-O3 -fno-fast-math`.

### Follow-up: all ellipses off the near window, vectorized starter (2026-11-30)

**Changes.**
- **tau < -0.6:** these ellipses now take `lean_chunk` too, with the general path's starters (`tabe`; `long_d` below -0.9, which returns d = pi-v directly, so the starter now outputs the rectangle coordinate and the pi-v flag itself) and its 8-node Gauss-Legendre rule at R/4. Cases are packed into four lists: trig or X series, each with the easy or the 8-node rule.
- **Starter arithmetic in vector loops:** `table_ve`'s arithmetic (the tau grid coordinate, both cubic Lagrange weight sets, both sides' cube roots, the final transform) now runs in vector loops; only the 16 table reads are scalar. The cube roots' bit estimate divides the bit pattern by 3 in double, since NEON has no 64-bit integer divide. This changes the estimate's last bits only; one Halley step follows, as before.

**Timing**, M1 Pro. Comparison repository gateway (`lb_run`, as MATLAB calls it), one thread, best of 5 interleaved rounds × 2, ns per case. Baseline: comparison `main` with the 2026-11-28 ExCALI v1 (ExCALI #29), without #28.

| Set (cases) | ExCALI batch before → after | ivLam | v1 serial | v1 vector |
|---|---|---|---|---|
| zero_rev cases v1 solves (60,266) | 142.6 → 69.7 | 206 | 110–113 | 97 |
| zero_rev (100,000) | 149.8 → 113.6 | 198–202 | 114–117 | 97–99 |
| harness_mixed (3,000) | 121.4 → 115.7 | 187 | 115 | 96–97 |
| adversarial (4,771) | 166.1 → 160.4 | 138 | 107–108 | 92 |
| multirev (10,000) | 183.6 → 186.8 | 268 | — | — |

- **Solved cases:** v1 solves 60% of zero_rev, 55% of harness_mixed, 29% of adversarial and no multirev cases, at a maximum error of 0.69. ivLam solves 97% of zero_rev and 63% of adversarial. ExCALI solves all of them.
- **Multirev:** the change is noise. The scalar column, which runs the unchanged `excali_one`, moved by the same 5%.

Harness's shuffled timing (`tdrv`, best of 9 × 4; ns per case, batch). Columns: the current path (`solve_chunk` only), the first `lean_chunk` (tau >= -0.6), + tau < -0.6, + vectorized starter.

| Set | solve_chunk | first lean | + tau < -0.6 | + vector starter |
|---|---|---|---|---|
| zero_rev | 142.4 | 131.4 | 128.5 | 127.7 |
| adversarial | 187.6 | 200.4 | 195.8 | 198.7 |
| harness_mixed | 111.3 | 114.0 | 116.0 | 116.7 |

- **Cases v1 solves:** the vectorized starter alone takes them from 81–83 to 69–71 ns, in file order and shuffled.
- **Mixed sets:** in this harness, adversarial (+11) and harness_mixed (+5) are still slower than `solve_chunk` alone.
- **Why:** their remaining fallbacks are hyperbolas (42% of adversarial's zero-revolution cases, 56% of harness_mixed's) and the near window (about 10%). These run the lean front end before `solve_chunk`.
- **In the gateway** the same two sets come out 5–6 ns faster: unshuffled and unchunked, so the measurements disagree; the order and blocking of cases matter here.

**Accuracy.**
- **Statuses and half flags:** identical to `excali_one` on every set (12 sets, about 370,000 cases).
- **Quad velocity reference:** zero_rev p50/p90/p99 1.7/9.3/843 eps (`solve_chunk`: 1.7/9.1/841). Mean 117.8 eps (124.6). Differences go both ways (1,628 cases worse by over 2×, 1,521 better).
- **Linux x86-64** (Docker gcc:14, emulated; outputs scored against the same quad reference): `lean_chunk` and `solve_chunk` agree in every percentile and in the mean (zero_rev mean 111.33/111.34 eps).
- **CTest:** ExCALI 4/4 with and without OpenMP; OpenMP output bit-identical to serial. Comparison native suite: 9/9.

## Vectorized batch path for hyperbolas and the near-parabolic window (2026-11-30)

**Change.** `lean_chunk` now also takes:
- **Hyperbolas with t/tp >= 0.1:**
  - the `tabh` starter, with the short-way branch point `wb`, in the scalar starter loop;
  - the X series (X = -w**2) or `w` rectangles, as in `fast_coordinate`;
  - acceptance by `shch`'s series (X) or `rotate`'s hyperbolic series (`w`);
  - velocities by the k = -1 radial form, with the short-way branch-point step (`fhyp_d`, per case) and Lagrange f,g (`fg_velocities`, per case) where `velocities` uses them.
- **The near-parabolic window:** `near_parabola_x`'s series in the starter loop; the X lists; Lagrange f,g velocities (the `fine` flag).

**Still in `solve_chunk`:** multiple revolutions, hyperbolas with t/tp < 0.1 (large-w closed form, xi), the parabola itself, a near-window series that is already the root (`fin`), and collinear points. The `w` node loop computes both ways' forms (each with its own division) and selects by the sign of b.

**Timing** (M1, OpenMP off, shuffled, best of 9 × 3; ns per case, batch):

| Set | solve_chunk only | before (main) | after |
|---|---|---|---|
| zero_rev (37% hyperbolas) | 140.9 | 125.4 | 113.7 |
| sweep_zero | 136.2 | 118.6 | 108.0 |
| harness_mixed (1/3 hyperbolas) | 110.0 | 115.7 | 103.7 |
| dev | 136 | 129 | 118 |
| adversarial | 187.2 | 197.2 | 192.4 |
| multirev | 178.8 | 179.2 | 179.4 |
| zero_rev cases v1 solves (ellipses) | 125 | 69.5 | 73.6 |

- **Ellipse-only batches** are 4 ns slower: the hyperbola widths, selections and flags run for every case.
- **Gating those loops** on a per-block count of hyperbolas recovered nothing on ellipses and cost 3–5 ns on the mixed sets (two versions tried).
- **Single solves:** unchanged.

**Accuracy.**
- **Statuses and half flags:** identical to `excali_one` on every set (11 sets).
- **Quad velocity reference,** extended to hyperbolas (root of T(w) = t in real128, y = y0 - 2b sinh(w/2)**2) and the parabola:
  - zero_rev, all conics: p50 1.5/1.5, p90 6.5/6.6, mean 80.9/76.6 eps (solve_chunk/lean).
  - Hyperbolas alone: p50 1.12/1.12, mean 1.4/1.4; 83 cases worse by over 2×, 75 better.
- **Linux x86-64** (Docker, emulated, scored against the same reference): equal percentiles and means.
- **OpenMP:** output bit-identical to serial. CTest 4/4 with and without OpenMP.

**Tried and not kept:**

| Change | Result |
|---|---|
| Hyperbolas and near window through per-case calls of the included stages (zero_rev_start, fast_coordinate, fast_accept, velocities) | Slower than solve_chunk's staged loops (zero_rev 125 → 131) |
| solve_chunk taking lean_chunk's frames for its fallbacks (skips geometry) | −1 to −2 ns, not worth an optional-frames path |
| Hyperbolic X series only (w to solve_chunk) | w cases pay for `table_w` twice: zero_rev 125 → 142 |
| Per-block gating of the hyperbola loops | No gain on ellipses, +3–5 ns on mixed sets |

**Observation (general path, not changed).** In `velocities`, when the branch-point test passes (b > 0, y < y0/4) but y*F >= a, `s` keeps `fhyp_d`'s derivative and then enters the radial form. Across zero_rev, adversarial, sweep_zero, dev and kinds, all 15,229 branch-point entries took the other branch, so the path has not been reached. `lean_chunk` copies it unchanged.

## One batch path, one scalar path; the parabola and series roots vectorized (2026-12-01)

**Structure.** `excali_batch` runs blocks of 32 cases through `batch_block`. Each block runs `vector_block` (formerly `lean_chunk`), then `staged_block` (formerly `solve_chunk`) on the cases it leaves. `excali_one` is the scalar path.

- **vector_block** takes every zero-revolution case except the fastest hyperbolas (t/tp < 0.1). That now includes:
  - the parabola itself (v = 0);
  - a near-window series that is already the root (fin). Both take no rectangle (dd = de = 0), as in the stages.
- **staged_block** takes multiple revolutions, the fastest hyperbolas, collinear endpoints, invalid input, and any case `vector_block` declines.

**Renames and removals.**
- **Names:** `vector_block`'s arrays have descriptive names (packed lists: `cen`, `hw`, `hsn`/`hcs`, `offs`, `errest`, `root`, …).
- **Removed:**
  - `staged_block`'s unused plane-normal argument;
  - the unused `cser` constant;
  - unused locals.
- **Check:** the renames and removals are verified bit-identical on 15 sets (zero_rev, adversarial, harness_mixed, sweep_zero, dev, infeasible, multirev, sweep_multi, tiny, kinds, fold, mstress2, mcliff_l, mband, map1; about 1.2 million cases).

**Tried and not kept: sending everything vector_block leaves to excali_one.** This would have removed `staged_block`, with `mrev_table` cases inside `vector_block`. It was slower everywhere:

| Set | staged_block | excali_one |
|---|---|---|
| fold | 394 ns | 505 ns |
| adversarial | 193 ns | 210 ns |
| multirev | 180 ns | 184 ns |
| zero_rev | 115 ns | 118 ns |

`staged_block` runs the stages across the block, so the processor overlaps independent cases; one `excali_one` call at a time cannot. The multiple-revolution table cases were no faster vectorized (184 vs 180 ns), because the per-case `mrev_table` dominates.

**Code-generation sensitivity.** Adding the parabola first cost 5–6 ns on every set, including sets with no parabola:
- **Bisection:** the cause was the combination of two harmless-looking edits in the scalar half-width loop (a merge on the half-width exponent and an `.or.` in the list test). Each alone cost at most 1 ns.
- **Fix:** an integer blend for the exponent, and the no-rectangle override applied where the root is formed rather than in the moments loops, brought it back to within 1–2 ns.
- **Earlier:** the same effect defeated the per-block gating of the hyperbola loops.

**Timing** (M1, OpenMP off, shuffled, best of 9 × 3; ns per case, batch):

| Set | staged only | before (main) | after |
|---|---|---|---|
| zero_rev | 142.1 | 115.3 | 116.9 |
| harness_mixed | 110.0 | 103.3 | 102.7 |
| adversarial | 187.0 | 193.5 | 191.2 |
| sweep_zero | 136.8 | 108.4 | 109.2 |
| kinds | 145.9 | 129.7 | 130.3 |
| multirev | 179.4 | 179.5 | 179.2 |
| fold | 396.3 | 395.7 | 396.4 |
| mstress2 | 132.2 | 133.2 | 131.4 |
| zero_rev cases v1 solves | 125 | 74.6 | 75.9 |

**Accuracy.**
- **Statuses and half flags:** batch and single agree on 14 of the 15 sets.
- **The exception:** on the fold stress set, 4 of 19,200 cases report status 2 (low confidence) in the batch and 0 in `excali_one`. The error estimate sits at its threshold there, and the two copies of the stages round differently. This predates this change (`main` before it has the same 4 cases).
- **Velocities:** unchanged except the parabola and series-root cases, which now come from `vector_block`. Against the quad reference, harness_mixed's parabolic class has p50 1.27/1.29 eps and mean 1.4/1.4.
- **Linux x86-64** (Docker): statuses and half flags identical.
- **OpenMP:** output bit-identical to serial. CTest 4/4 with and without OpenMP.

## Shorter source (2026-12-01)

The source is about 95 lines shorter (`excali_solver.f90` 1,903 → 1,832, `excali_stages.inc` 355 → 333). Output is bit-identical on the 15 reference sets, and timing is within noise of the previous `main` (zero_rev 117.3 vs 117.2 ns; zero_rev cases v1 solves 75.2–76.4 vs 75.2–76.1).

**Code.**
- **`taylor_sc`:** one helper for the sin/cos or sinh/cosh Taylor series in q = ±x² (used by `rotate`, `shch` and the vector block), replacing five copies.
- **Moments:** the vector block's two moment blocks are one loop over its five lists, in `rect_ratio`'s summation order.
- **Locals:** unused ones removed.

**Limits.**
- **Inlining:** the vector block is past gfortran's inlining budget, so a helper it does not inline breaks vectorization. A `sincos_half` polynomial helper did this (two loops lost) and was expanded back.
- **Code generation is sensitive:** the Taylor helper alone cost 6 ns on zero_rev (123 vs 117), and the moments merge then brought it back. Each edit was timed against `main`.

**Comments.** They were shortened to what and why; their measurement notes are kept here:
- **velocities:** given the exact root, the radial form is the more accurate (2–3 eps). Near coincident endpoints (theta → 0, r1 ~ r2), p*cs-c and s-ss² cancel, and the radial form lost up to 1e3 eps on the reference dataset (f,g: 2). f,g divides by g ~ cos(theta/2), so its error grows like 1/cs: 14 eps at cs 0.3–0.4 and 40 at 0.1–0.2. It crosses the radial form's error between cs 0.2 and 0.4, hence cs > 0.3.
- **Branch-point step:** without it, 38 eps (p99) at 1-w/wb ~ 1e-2. Thresholds y0/2 and y0/4 give identical results (3.5 eps); y0/8 switches too late (twice the error at 1-w/wb ~ 0.05).
- **fg_velocities:** in plain double, within 5 ulp of the double-double evaluation (20 at radius ratios near 150). Errors against reference velocities are the same at p99, p99.9 and max, at 30 ns less per case.
- **The near-parabolic series window:** its second-order starter is within 0.3% of R at u = 0.99 and 2.9% at 0.1 (past the budget beyond about 0.2). Windows from 0.001 to 0.1 give identical results.
- **mrev_fold:** the table's v* error is 6e-5 of R = min(v*, pi-v*). The fold series is within 0.6% of |v-v*| for |s| < 3e-2.
- **fast_coordinate:** error about (L/2R)**16 <= 8**-16 at L = R/4; el <= 1 keeps the node tables in range. For m > 0, R/8, because the other branch's root can be as close as 2R and t_min's rounding noise is largest there.
- **mrev_table:** v is within 2.1% of min(|v-v*|, pole distance); near the fold, v* is within 6e-5 of min(v*, pi-v*). Slices in mu = 1/m by 4-point Lagrange.
- **OpenMP cutoff:** a parallel region costs 1–2.5 µs per call on Linux (parallel pays from about 40 cases) but 8–50 µs on macOS, where threads are woken per region (from about 300–550 cases). A static schedule measured up to 1.5× slower at large n with 6–8 threads.
- **excali_one vs a block of one:** the straight-line path is about 20% faster for one case.

## Faster fold and adversarial cases, shorter source (2026-12-01)

**Changes.**
- **`mrev_fold`:** node trig by angle addition from the tables (no `sincos_half` per node), the GL-8 moments paired and inline, and `rotate` to the corrected v*.
- **Closed-form 4-point moments** in `rect_ratio` and the vector block.
- **`mrev_start`:** one stage routine for the multiple-revolution starter, shared by `excali_one` and `staged_block`.
- **Vector block:** the X-series 8-node list is dropped (empty on every set); such a case would go to `staged_block`.
- **`velocities`:** the branch-point step's `fhyp_d` derivative goes to its own variable. Before, it overwrote `s` when y*F >= a, a branch never reached in about 15,000 entries.
- **Tables:** `excali_tables.inc` is written at 16 values per line (`tools/gen_tables.py` too), 1,753 → 915 lines, all 13,440 values identical.
- **Size:** `excali_solver.f90` + `excali_stages.inc` go from 2,165 to 2,191 lines (#34 base: 1,832 + 333). With the tables, about 810 lines shorter.

**Timing** (M1, shuffled, best of 5 interleaved, ns per case, batch):

| Set | before | after |
|---|---|---|
| fold | 392.8 | 332.9 |
| adversarial | 189.3 | 181.3 |
| multirev | 178.8 | 177.0 |
| harness_mixed | 103.3 | 103.3 |
| zero_rev | 116.0 | 117.6 |
| zero_rev cases v1 solves | 76.3 | 77.1 |

**Accuracy** against quad-precision references, now including multiple revolutions (harness qv3: qt's v* and branch root with the frame kept in quad):
- **Zero-revolution sets:** unchanged at every percentile.
- **multirev:** p50 1.66/1.66, p99 64.8/64.9 eps.
- **fold:** p50 725/721, p99 21.9M/20.9M eps; differences go both ways (2,367 cases worse by over 2×, 2,478 better).
- **mstress2:** unchanged.
- **Statuses:** only 0 ↔ 2 flips (fold 82/83, adversarial 10/11). Batch and single still differ on the same 4 fold cases.

**Tried and not kept** (from an outside review; each timed against the same base):

| Change | Result |
|---|---|
| Skip the unused GL-8 endpoint derivatives | +10–15 ns on multiple revolutions (code generation) |
| Paired GL-8 moments, sqrt2 folded into t | Within noise |
| First-order jets in mrev_edge's final rectangle | Bit-identical, no measurable gain (path too rare), +40 lines |
| One-sqrt geometry, b = 2*d*p*cs | +2.4 ns zero_rev, slightly worse multi-rev accuracy |
| velocities restructured (dc on the radial branch only) | +3 ns multirev |

## Speed flags for the solver libraries (2026-12-02)

`excali` and `excali_c` now build with `-fno-trapping-math -finline-limit=2000` added after `-fno-fast-math`. ExCALI v1 and v0 keep their flags. The comparison repository builds every solver with its own identical flags, so its numbers are unaffected.

Both flags keep IEEE results and the NaN checks:
- `-fno-trapping-math` only lets the compiler speculate and if-convert around divisions and square roots. Floating-point exception flags may be raised speculatively, so don't run ExCALI with halting on floating-point exceptions enabled.
- `-finline-limit=2000` inlines the stage helpers (`rect_ratio`, `table_ve`, `sincos_half`, `rotate`) into the scalar path.

**Timing** (Apple M1 Pro, gfortran 16, harness `tdrv`, ns per case, best of 5 interleaved rounds, single / batch):

| Set | before | after |
|---|---|---|
| zero_rev cases v1 solves | 145.6 / 76.2 | 145.3 / 74.3 |
| zero_rev | 219.1 / 118.3 | 214.8 / 110.0 |
| harness_mixed | 127.7 / 104.0 | 124.3 / 97.7 |
| multirev | 199.9 / 177.0 | 192.8 / 177.1 |
| adversarial | 204.2 / 183.0 | 194.9 / 172.5 |

**Accuracy and statuses** against the quad-precision references, single and batch outputs on all 15 reference sets:
- No status changes.
- Maximum and 99th-percentile errors are unchanged on every set with quad references.
- Bits differ only on the multiple-revolution stress sets (fold, mstress2, mcliff_l, mband, map1), from changed FMA contraction after inlining.

**Tried and not kept:**

| Flags | Result |
|---|---|
| `-fno-trapping-math` alone | Batch 3–6% faster, but single solves 1–2% slower and multi-rev batch 3% slower |
| `-finline-limit=2000` alone | Single 2–4% faster, batch 1–4% faster; the pair is better on zero-revolution batches |
| `-funroll-loops` | No change |
| `-mcpu=native` | No change on the M1; also not portable |

`-ffast-math` and its parts (`-ffinite-math-only`, `-freciprocal-math`, `-fassociative-math`) are excluded, because they break the solver's NaN checks and change results.

## Fast hyperbolas take the easy rectangle (2026-12-02)

For hyperbolas with t/tp < 0.1, the large-w closed-form starter is within 1.3% of the singularity bound R, which is inside the easy rectangle's half-width R/64 = 1.56%. Over 2,000,000 random cases with t/tp in [0.05, 0.1] (geometry as in the stress test below) the largest offset was 1.29% of R, at t/tp -> 0.1; the earlier "1.1%" understated it. They now take the easy rectangle, as tabh hyperbolas already did: 4 Gauss-Lobatto points at R/64 instead of 8 Gauss-Legendre at R/8. This affects `excali_one` and `staged_block`, which handles these cases in the batch. It's a one-line change.

The case came from a MATLAB run on the hard dataset: one third hyperbolic, e up to 10, anomaly sweeps up to 8. There, 42% of the hyperbolas have t/tp < 0.1, and ExCALI was 1.12–1.34× ivLam's time on them.

**Timing** (M1 Pro, ns per case, best of 3 interleaved, single / batch):

| Set | before | after |
|---|---|---|
| 40,000 dataset hyperbolas, t/tp in [1.5e-3, 0.1] | 190.1 / 158.3 | 161.1 / 128.5 |
| 40,000 dataset hyperbolas, t/tp >= 0.1 (unaffected) | 177.2 / 129.0 | 179.2 / 129.8 |

**Accuracy:**
- **The dataset hyperbolas above,** against their exact velocities: no status changes. Relative error is p50 4.2e-16, p99 2.0e-15 (1.9e-15 before), max 3.4e-13 (unchanged).
- **Differential stress test:** 1,000,000 random rotated 3-D fast hyperbolas, with t/tp log-uniform in [1e-9, 0.1], r2/r1 in [1e-3, 1e3], and transfer angles uniform or within 1e-8 to 1e-2 rad of 0, pi and 2 pi, in both directions. Statuses are identical, and no status 2 is raised. The largest difference from the 8-node solution is 3.2e-15; p99.99 is 1.2e-15.
- **The 15 reference sets,** single and batch: no status changes. Max and p99 errors are unchanged against the quad references. Bits differ only on the fast hyperbolas within them.

### Follow-up: long-way ellipses to tau = -0.75, and multiple revolutions (2026-12-02)

An instrumented copy of `excali_one` recorded, for each case, the starter's offset from the final root as a fraction of the singularity bound R (|dd|/R). It ran over the 15 reference sets, the stress sets and the fast-hyperbola sets above, about 2.3M cases. Two more regions turned out to be well inside the easy rectangle's R/64 = 1.56%.

**Elliptic table (tabe).** Largest offsets of R by tau band:

| tau band | largest offset |
|---|---|
| [-0.65, -0.6) | 0.10% |
| [-0.7, -0.65) | 0.17% |
| [-0.75, -0.7) | 0.56% |
| [-0.8, -0.75) | 1.34% (too close) |

The easy threshold moves from tau >= -0.6 to tau >= -0.75, in both `zero_rev_start` and `vector_block`.

**Multiple revolutions** (table starter, `mrev_start` stat 1). Over 1.08M cases off the fold, the largest offset is 0.58% for |tau| < 0.75, against 2.1% at |tau| in [0.85, 0.9) (all long way, mostly m <= 3).
- Within 0.01 of v* (the fold series), offsets reach 8.8%.
- A first version without a fold guard changed 120 fold-set statuses (0 <-> 2) and worsened the fold set's maximum error from 4.4e-8 to 7.6e-8. The root is ill-conditioned there and the narrower rectangle amplifies rounding.
- So the easy rectangle is used only for |tau| < 0.75 and |v - v*| > 0.1.

**Accuracy** (15 reference sets, single and batch):
- No status changes.
- Max errors are unchanged against the quad references.
- p99 is unchanged except mstress2, at 7.3 -> 7.6 eps.
- The multi-revolution stress maps (map1, mcliff_l, mband, fold, mstress2) were compared differentially against the previous code: no status changes, largest relative difference 5.5e-14 (mband, mstress2), and mcliff_l and fold are identical.

**Timing** (M1 Pro, ns per case, best of 3 interleaved, single / batch):

| Set | before | after |
|---|---|---|
| mstress2 | 157.1 / 126.7 | 148.3 / 116.4 |
| multirev | 193.3 / 177.3 | 188.5 / 169.9 |
| zero_rev | 214.7 / 110.0 | 214.7 / 108.2 |
| harness_mixed | 124.0 / 97.0 | 125.0 / 95.7 |
| adversarial | 193.9 / 170.2 | 193.9 / 170.0 |

## Main method: better starter tables and a two-point rectangle (2026-12-22)

New starter tables (`tools/gen_starters.py`), in one frame for every conic and
revolution count, land within 8e-4 of the distance `R_s` to the next singularity.
The contour then shrinks to a half-width `R_s/512`, still enclosing the root, and
two points (its ends, with `T`, `T'`, `T''`) replace the 4 or 8 Gauss points.
`solve_block` replaces `vector_block` and also takes multiple revolutions;
`solve_case` does the same for one case.

Worst truncation error of the root over `R_s`, 60-digit arithmetic, 40 random
cases per row, starter offset 4e-4 (at the 8e-4 limit every R_s/256 and R_s/512 entry
is smaller):

| Half-width | ellipses past 90 deg | multiple revolutions | low side |
|---|---:|---:|---:|
| R_s/256 | 3.6e-16 | 1.2e-16 | 9.5e-17 |
| **R_s/512** | 5.4e-18 | 3.6e-18 | 1.9e-18 |
| R_s/1024 | 4.7e-20 | 2.1e-20 | 1.6e-20 |

A one-point version (one Householder step, the limit of a vanishing contour) was
also built. With the same tables it was 0-10% faster in batch and as accurate in
measurement, but it encloses nothing and its error bound at the starter tolerance is
only about 1e-14, so it was dropped.

`main` is d11fde4. Apple M1 Pro, gfortran, the comparison's flags (`-O3
-ffree-line-length-none -fno-fast-math`), one thread, interleaved best of 4, all
cases of each set including those left to the fallback. ns per solve, `main` -> new:

| Set | cases | single | batch of 10 | batch of 1,000 | whole set |
|---|---:|---:|---:|---:|---:|
| hard mix (1/3 hyperbolic, 1/3 near-parabolic, 27% multi-rev) | 24,000 | 158 -> 117 | 187 -> 90 | 161 -> 65 | 162 -> 64 |
| ellipses, `v > pi/2` | 30,000 | 154 -> 105 | 75 -> 51 | 70 -> 44 | 69 -> 44 |
| `v < pi/2`, parabolic, hyperbolic | 30,000 | 132 -> 99 | 151 -> 66 | 135 -> 54 | 134 -> 53 |
| multiple revolutions | 30,000 | 206 -> 164 | 179 -> 85 | 179 -> 73 | 176 -> 74 |
| zero_rev | 100,000 | 217 -> 115 | 134 -> 78 | 123 -> 60 | 122 -> 60 |
| multirev | 10,000 | 209 -> 163 | 177 -> 87 | 174 -> 76 | 173 -> 76 |
| mband (short chords, multi-rev) | 100,000 | 196 -> 130 | 131 -> 79 | 128 -> 69 | 127 -> 67 |
| adversarial | 4,771 | 216 -> 178 | 217 -> 162 | 200 -> 135 | 190 -> 137 |
| mcliff_l | 48,000 | 165 -> 167 | 138 -> 147 | 133 -> 131 | 132 -> 131 |
| **slower:** fold | 19,200 | 402 -> 426 | 355 -> 393 | 341 -> 382 | 343 -> 386 |
| **slower:** infeasible | 760 | 176 -> 200 | 188 -> 225 | | 179 -> 208 |

Accuracy against quad references, larger endpoint error in units of `2^-52 |v1|`,
batch, `main` -> new:

| Set | p50 | p99 | max |
|---|---|---|---|
| hard mix | 1.29 -> 0.96 | 18.2 -> 14.5 | 7.1e3 -> 4.1e3 |
| zero_rev | 1.50 -> 0.97 | 504 -> 13.7 | 1.5e6 -> 872 |
| harness_mixed | 1.36 -> 0.91 | 4.85 -> 4.11 | 169 -> 14 |
| multirev | 1.76 -> 1.52 | 64.9 -> 57.4 | 1.5e4 -> 8.2e3 |
| sweep_multi | 1.81 -> 1.60 | 75.1 -> 75.1 | 8.2e3 -> 8.2e3 |
| mstress2 | 1.50 -> 1.08 | 7.62 -> 7.82 | 316 -> 316 |
| mband | 0.82 -> 0.76 | 11.2 -> 10.6 | 846 -> 846 |

Not better everywhere: `mstress2` p99 is 3% higher in batch and its maximum rises
from 316 to 407 in single solves; `mband` p99 rises from 11.2 to 12.9 and
`sweep_multi` p99 from 75 to 77 in single solves. These are cases near a minimum
time, where the rounding of the input time dominates.

Checks:

- Statuses and half flags are identical to `main` on all 16 sets, single and batch.
  4 million random stress cases, each solved single and in batch (angles to 1e-12 rad
  from 0 and 180 degrees, radius ratios to 1e-6, times from 1e-4 to 1e5 parabolic
  times, up to 1,000 revolutions): 2 statuses change, both from 2 (low confidence)
  to 0. Velocity differences times sin(angle), the transfer plane's conditioning,
  stay below 3e-12 (3e-10 for hyperbolas).
- Threaded batches are bit-identical to serial ones. ExCALI's own tests pass with and
  without OpenMP, and on Linux x86-64 (gcc:14, emulated), where 600,000 stress cases and
  five reference sets also match `main`'s statuses (one 2 -> 0).
- Single and batch solves agree within 7e-12 on every set (status-2 exceptions at
  the fold unchanged: 4 of 19,200). New test `single_against_batch`, which would have
  caught two errors made on the way: a 1e-9 logarithm for hyperbolas, and a rectangle
  sized from a cancelled `1-b*C` at chords near 1e-9, which returned wrong velocities
  with status 0.

Table limits and widths (batch ns: multi-rev / multirev): k >= 0.05, sigma >= 0.07,
24x32 table: 91 / 98; k >= 0.01, sigma >= 0.02, 20x28 table (shipped, 45 KB): 73 / 77;
32x48 table: 77 / 80. Block sizes 32, 128 and 256 are up to 10% slower than 64.

Also found:

- gfortran vectorizes a 4-point table lookup with a polynomial in `1/m` only when
  the polynomial is written out; as an inner loop it took 36 instead of 5 ns.
- `y` at the pole must be `k2` itself. `1-(1-k2)` cost up to 50 eps at small chords.
- Passing `y` to the velocities, not `1/sqrt(y)`, removes four common roundings.
- F, F', F'' as polynomials in `G/(2.4-G)` need degrees 15, 14, 11; with `G/(4-G)`,
  F alone needed 20.

Renamed here (earlier entries keep the old names): `excali_stages.inc` is
`excali_rectangle.inc`, `excali_tables.inc` is `excali_rectangle_tables.inc`,
`gen_tables.py` is `gen_rectangle_tables.py`, `staged_block` is `rectangle_block`,
`fast_coordinate` and `fast_accept` are `rect_coordinate` and `rect_accept`.

## Early infeasible status on the main path (2026-12-29)

The main path already forms `s4 = 1-(t_min/t)^(1/3)` from `st_min`. It now returns
status 5 itself when `s4 < -1e-5` (time about 0.003% or more below the tabulated
minimum) instead of passing the case to the fallback. Near-collinear geometry
(`sin(theta) < 1e-13`) still goes to the fallback, which decides its status.

- **Margin.** `st_min` against the minimum of `T` evaluated in quad precision, over
  322 revolution counts from 1 to 2e9, 8,129 values of `k` from 0.01 to 1 and both
  ways: the error in `(t_min/m)^(1/3)` lies in [-2.41e-6, +2.33e-6] (7.2e-6 in time).
  The threshold is 4 times that.
- **Accuracy and statuses:** unchanged on the quad-reference sets and 4.4 million
  random cases, batch and single. 2,000,000 rotated geometries at
  `t_min*(1-10^-k)`, k = 1 to 9: statuses and half flags identical, batch and single.
- **Time** (M1 Pro, ns per case, before -> after): requests 0.1% and 1% below the
  minimum, single 90 -> 35, batch 85 -> 37; multi-revolution batch with half the
  times cut a thousandfold, single 126 -> 110, batch 77 -> 61. Feasible sets are within noise.
  Times within 0.003% of the minimum cost what they did.

## Python call overhead; scaling of excali_batch_mu (2026-12-29)

`python/excali.py` `solve` passes one pointer to a reused `excali_record` (`excali_solve_record`) in place of eleven ctypes arguments; `batch` takes array addresses without `.ctypes.data`. `excali_batch_mu` multiplies the times and solved velocities by sqrt(mu) inside `excali_batch`'s blocks (optional argument `rtmu`) instead of in serial loops around it, and no longer copies `tof` into an allocated array. Results are bit-identical.

Apple silicon, GNU Fortran 16.2, Python 3.14, mu = 398600.4418; before -> after, ns.

| Python (best of 5) | before | after |
|---|---:|---:|
| `solve`, float64 arrays | 4050-4090 | 1055 |
| `solve`, lists of floats | 4470-4560 | 1065-1075 |
| `batch` of 10, per case | 1120 | 745-785 |
| `batch` of 1,000, per case | 95 | 86-94 |
| `batch` of 1,000,000, per case | 12.3 | 10.7 (one run of two: 15.9) |

An empty C function called through ctypes with one pointer takes 112 ns, `excali_solve_record` on a filled record 262 ns, and a Python function that only returns two new (3,) views of a copied array 283 ns. The overhead above the solve fell about 4.4 times (3,900 to 900 ns).

| `excali_batch_mu`, 1,000,000 mixed cases, per case (best of 7, interleaved, three runs) | 1 thread | 2 | 4 | 6 |
|---|---:|---:|---:|---:|
| before | 63.4-65.0 | 34.0-34.6 | 19.0-19.1 | 13.6-13.8 |
| after | 63.2-64.8 | 33.6-34.2 | 17.8-18.1 | 12.3 |

The mu = 1 Fortran paths are unchanged in time (0.94-1.02x over three rounds). Accuracy and statuses against quad-precision references are unchanged.

## Batches on one thread, and single solves (2026-12-29)

`solve_block` (batches), same formulas and tables:

- The velocity stage computed Lagrange and radial/transverse forms in ten loops and merged them. It is now three loops that every case shares: each test is stored as a 0/1 factor, and the factors weight the forms. Products with a stored 0 or 1 are exact, so the chosen form keeps its rounding.
- The case lists are built without branches on the data.
- A bicubic lookup passes its cell's first element to a small routine with fixed offsets, so the compiler loads four whole columns in place of 16 single values.
- The cube-root guess and the split of `cosh w` into exponent and fraction turn integers into reals through the bits of `2**52+i`: x86 before AVX-512 has no vector instruction for that conversion, and it kept those loops scalar there.

Single solves:

- `excali_solve` divided both positions by `norm2` of the larger one. Usual magnitudes (squared radius, `mu` and `tof` within 1e-100 to 1e100) are now scaled by a power of two, which is exact and needs no division; the rest keep the old path.
- `solve_case` picks the velocity formula from the starter in place of the finished root (they differ by less than 0.0008 of the distance to the next singularity), so a wrongly predicted branch no longer waits for the root.
- `excali_batch` with one case and no `mu` calls `excali_one` before anything else (1 to 6 ns less on native Linux).

Interleaved best of 5 against the previous version, two rounds, M1 Pro, GNU Fortran 16.2, one thread; ns per case, before -> after:

| Set | `excali_one` | `excali_solve` | batch of 10 | batch of 1,000 | all cases in one call |
|---|---:|---:|---:|---:|---:|
| zero revolutions, before 90 degrees of v | 99 -> 90 | 136 -> 105 | 67 -> 55 | 54 -> 41 | 54 -> 42 |
| zero revolutions, after 90 degrees of v | 108 -> 99 | 146 -> 116 | 51 -> 46 | 45 -> 38 | 44 -> 39 |
| multiple revolutions | 163 -> 156 | 204 -> 171 | 84 -> 81 | 75 -> 71 | 75 -> 70 |
| mixed (`user24`) | 117 -> 108 | 159 -> 124 | 89 -> 81 | 65 -> 55 | 64 -> 54 |
| `zero_rev` | 113 -> 100 | 163 -> 112 | 76 -> 68 | 59 -> 48 | 59 -> 50 |

**Native Linux** (GitHub runners, one thread, `-O3 -fno-fast-math`, best of 5 to 7 interleaved rounds, 20,000 random cases of each kind rotated in 3-D, 1,000 cases per call; ns per case, previous version -> this one):

| Processor | GCC | after 90 degrees | before 90, with hyperbolas | multiple revolutions |
|---|---|---:|---:|---:|
| AMD EPYC 7763 | 13.4 | 100 -> 82 | 115 -> 90 | 132 -> 121 |
| AMD EPYC 7763 | 13.4, AVX2 | 70 -> 52 | 76 -> 55 | 91 -> 84 |
| AMD EPYC 9V74 | 13.4 | 84 -> 69 | 99 -> 74 | 112 -> 103 |
| AMD EPYC 9V74 | 13.4, AVX2 | 58 -> 43 | 64 -> 45 | 75 -> 68 |
| AMD EPYC 9V74 | 14.3 (AVX2) | 59 -> 43 | 68 -> 44 | 84 -> 69 |
| Intel Xeon 6975P-C | 13.4 | 69 -> 58 | 79 -> 62 | 92 -> 85 |
| Intel Xeon 6975P-C | 13.4, AVX2 | 51 -> 42 | 55 -> 44 | 68 -> 67 |
| Intel Xeon 6975P-C | 14.3 (AVX2) | 50 -> 42 | 55 -> 45 | 68 -> 68 |
| Intel Xeon 8573C | 13.4 | 89 -> 73 | 101 -> 77 | 117 -> 108 |
| Intel Xeon 8573C | 14.3 (AVX2) | 64 -> 55 | 71 -> 58 | 86 -> 88 |
| Neoverse N2 | 13.3 | 114 -> 99 | 128 -> 108 | 152 -> 138 |
| Neoverse N2 | 14.2 | 115 -> 103 | 130 -> 112 | 156 -> 147 |
| Neoverse V3 | 13.3 | 78 -> 71 | 91 -> 76 | 103 -> 98 |
| Neoverse V3 | 14.2 | 77 -> 72 | 90 -> 78 | 105 -> 102 |

- AVX2 is `-march=x86-64-v3`. Ubuntu's GCC 14.3 targets it by default, GCC 13.4 plain x86-64. It makes this version's batches 1.3 to 1.7 times as fast; use `-DEXCALI_EXTRA_FLAGS=-march=x86-64-v3` where the compiler's default is lower.
- `excali_solve` is 2 to 16% faster on these machines. `excali_one` ranges from 8% faster to 3% slower.
- With the library's own flags (`-fno-trapping-math -finline-limit=2000`) `excali_solve` is 3 to 18% faster, and `excali_one` 9% faster to 6% slower. The slower ones are all on ARM: multiple revolutions (164 -> 174 on V3, 179 -> 188 on N2) and after 90 degrees on N2 (130 -> 137).
- `solve_case` is kept out of `excali_one` (`noinline`): inlined, GCC 13 and 14 kept more of its values on the stack, and multi-revolution solves took 195 ns against 182 on N2.

A Linux container on the Apple M1 Pro gives the opposite answer for batches (92-100 -> 107-112 ns after 90 degrees, 2 to 3 times the time on macOS). No native machine shows this and its cause is unknown, so batch timings from such a container should not be used.

Accuracy against quad-precision solutions on 14 sets (633,000 cases) and statuses on 17 sets and 4.4 million random cases, batch and single: every status and half flag identical, medians within 1.5% and 99th percentiles within 5% on the sets of 2,000 cases or more. The largest `zero_rev` batch error went from 872 to 1325 units of 2^-52: the exact answer to that case moves by 3326 units when every input changes by one unit in the last place.

## OpenMP team only where it pays (2026-12-29)

`excali_batch` entered a parallel region for every batch above 128 cases. On macOS a region of the whole team costs 22 to 76 us, so batches of 129 to about 1,500 cases ran slower than on one thread, up to 10 times at 129. A call now estimates the saving as (n - max(n/p, 64)) x 15 ns for p threads. It takes the whole team if that exceeds 25 us or the measured cost of a region, and runs a plain loop otherwise (also inside an outer parallel region). The team size is never changed. The cost is the second smallest of 19 empty regions, measured once per team size and only when a call needs it: the first regions of new threads can take 100 times as long as later ones.

Apple M1 Pro (6P+2E), ns per case, 8 threads, back-to-back calls, best of several bursts. "Before" is the previous version; the current one also has the faster batch code above.

| Cases in the call | one thread | before | now | before, multi-rev | now, multi-rev |
|---:|---:|---:|---:|---:|---:|
| 129 | 45 | 451 | 45 | 398 | 79 |
| 300 | 44 | 215 | 41 | 228 | 74 |
| 1,000 | 45 | 79 | 39 | 84 | 72 |
| 3,000 | 44 | 31 | 33 | 39 | 34 |
| 10,000 | 44 | 15 | 14 | 21 | 23 |
| 100,000 | 44 | 9.1 | 7.2 | 13.9 | 13.0 |

"One thread" is the previous version on `t_high` (zero revolutions, after 90 degrees of v); it takes 74 to 78 ns on `t_multi`, the multi-revolution set.

Over `t_high` and `t_multi`, 129 to 100,000 cases and 2 to 8 threads, the time is at most 1.15 times the better of one thread and the previous version.

Native Linux (GitHub runners with 4 processors, GCC 14, Intel Xeon 8370C and Neoverse V3; 2 and 4 threads, 129 to 100,000 cases): from 200 cases up, the time is 0.81 to 1.01 times the better of one thread and the previous version. At 129 cases the call usually stays on one thread where the team would be faster, by up to 1.6 times (5 us a call).

The first call above 128 cases that needs the measurement takes about 1.3 to 1.7 ms on macOS, against 0.25 ms before. Threaded results are bit-identical to one thread, including changes of team size between calls and calls from an outer parallel region.

Blocks are taken in chunks of up to 8 (n / (1024 p) of them), about 6% faster at 100,000 cases on macOS.

## One method for every case (2026-12-29)

The small contour rectangle now solves every valid case, single and batch. The wide-rectangle fallback, its tables and generators are removed (`src/` goes from 1,390 to 450 lines in `excali_solver.f90`). Near a minimum time and for transfers that end almost where they started, the starter comes from one or two extra rectangles. See [METHOD.md](METHOD.md), sections 4 and 5. "Previous" below is `main` before the speed work of the same date.

**Statuses.** Status 2 (solved, low confidence) is no longer returned: those cases now return 0. That is the only change on 17 reference sets (4,650 cases of `fold`, 310 of `adversarial`). Statuses and half flags are identical on 2 million random cases rotated in 3-D and on 400,000 nearly closed ones.

**Accuracy** against quad precision, single solves, |dv|/|v| in units of 2^-52, this version (previous):

| Set | median | 90% | 99% | 99.9% | max |
|---|---:|---:|---:|---:|---:|
| `zero_rev` (100,000) | 0.95 (0.95) | 2.53 (2.56) | 12.2 (13.0) | 58 (68) | 552 (820) |
| `multirev` (10,000) | 1.47 (1.49) | 6.89 (7.15) | 57.8 (63.3) | 754 (495) | 4,718 (4,103) |
| `user24` (24,000) | 0.95 (0.95) | 2.77 (2.77) | 12.8 (14.1) | 83 (119) | 955 (4,117) |
| `mband` (100,000) | 0.76 (0.76) | 1.62 (1.63) | 13.0 (12.9) | 108 (101) | 9,019 (846) |
| `map1s` (90,000) | 0.75 (0.75) | 1.67 (1.70) | 5.01 (5.01) | 20.3 (20.2) | 321 (207) |
| `adversarial` (4,771) | 0.95 (1.14) | 2.90 (30.2) | 23.9 (4.8e8) | 90 (2.1e9) | 152 (2.9e9) |

**Where it is less accurate.** On the sets of 2,000 cases or more, percentiles up to 99% are lower or within 5%, single and batch, apart from `fold` (times within rounding of the minimum), where the 90% error is 6% and the 99% error 13% larger. The largest errors of `multirev`, `mband`, `map1s` and `fold` grow, in cases near a minimum time. In batches those of `zero_rev` (872 to 1,325, from the batch change of the same date) and `mstress2` (316 to 686) grow too. The 16 cases that grew most, checked in 50-digit arithmetic, have errors of 0.4 to 3.2 times the change of the exact answer when every input moves by one unit in the last place, where the previous version was well below that. For nearly closed zero-revolution transfers the same ratio is 0.4 to 1, and 3.5 in one case (18 units).

**Speed on one thread**, Apple M1 Pro, GCC 16.2, ns per case, this version / previous, best of five interleaved rounds:

| Set | `excali_one` | `excali_solve` | batch of 1,000 |
|---|---:|---:|---:|
| Before 90 degrees, hyperbolas | 90 / 98 | 104 / 136 | 41 / 53 |
| After 90 degrees | 97 / 104 | 112 / 144 | 38 / 44 |
| Multiple revolutions | 142 / 158 | 157 / 201 | 65 / 74 |
| `user24` | 105 / 116 | 119 / 155 | 53 / 64 |
| Near a minimum time (`fold`) | 231 / 416 | 245 / 439 | 257 / 377 |
| No solution | 97 / 197 | 113 / 220 | 108 / 203 |

Nearly closed transfers take 337 ns instead of 1,043.

**Native Linux** (GitHub runners, `-O3`), speed-up over the previous version:

| Processor, compiler | batch of 1,000: after 90, before 90, multi-rev | `excali_one` | `excali_solve` |
|---|---|---|---|
| AMD EPYC 9V45, GCC 14 | 1.27, 1.37, 1.07 | 1.06 to 1.16 | 1.13 to 1.20 |
| AMD EPYC 7763, GCC 13 | 1.20, 1.27, 1.08 | 1.13 to 1.17 | 1.31 to 1.32 |
| the same with AVX2 | 1.32, 1.39, 1.06 | - | - |
| Neoverse N2, GCC 14 | 1.12, 1.16, 1.08 | 1.00 to 1.04 | 1.14 to 1.24 |
| Neoverse V3, GCC 13 | 1.11, 1.20, 1.05 | 1.03 to 1.09 | 1.19 to 1.24 |

Batches of 10 multi-revolution cases are 1 to 4% slower on the EPYC 9V45. With this library's own flags (`-fno-trapping-math -finline-limit=2000`) `excali_one` is 1.09 to 0.94 times as fast as before, slowest for multiple revolutions, and `excali_solve` 1.01 to 1.26 times.

**Tests.** CTest 4/4 with and without OpenMP, the C interface on Linux x86-64 (serial, OpenMP, AVX2) and pytest 10/10 pass.

## Velocity derivatives (2026-12-29)

`excali_solve_jacobian` and `excali_batch_jacobian` return the 6x7 matrix of `(v1, v2)` with respect to `(r1, r2, tof)`, by implicit differentiation at the root of the solve (`src/excali_jacobian.inc`). `solve_case` and `solve_block` hand out `cos v` (`cosh w`), `y` and `sin^2 v`; the solve formulas are unchanged. On 2,888,182 results (20 sets, batch and single) `v1`, `v2`, statuses and half flags of the plain routines are bit-identical to the parent commit, and plain times are within 1.5% of it (`t_low`, `t_high`, `t_multi`, 5 interleaved rounds).

**Against 100-digit references** (`tests/test_excali_jacobian.f90`, 16 cases, one gate each): all pass, single and batch. The largest errors are 2.3e-10 next to the fold (allowed 1.1e-9), 7.6e-11 at 179.9999 degrees (5.5e-10) and at most 2.5e-15 on the other cases, the 180-degree case with a plane normal among them.

**Random cases**, rotated in 3-D, 30 per kind, against central differences of a solution at 90 digits (mpmath). Errors are `|J - J_ref| / |J_ref|` (Frobenius). "1 ulp" is the change of the exact matrix when every input moves by one unit in the last place, for the case with the largest error.

| Kind | single max | single median | batch max | 1 ulp at the single max |
|---|---:|---:|---:|---:|
| ellipse, short way | 6.3e-16 | 3.1e-16 | 6.1e-16 | 1.9e-16 |
| long way | 9.6e-15 | 5.1e-16 | 1.1e-14 | 3.6e-16 |
| hyperbola | 2.7e-14 | 4.2e-16 | 5.1e-15 | 3.7e-16 |
| near the parabola | 2.0e-15 | 3.6e-16 | 3.2e-15 | 2.0e-16 |
| multiple revolutions, branch -1 | 4.4e-15 | 4.4e-16 | 1.8e-15 | 1.5e-15 |
| multiple revolutions, branch +1 | 6.5e-15 | 4.5e-16 | 2.8e-15 | 4.9e-16 |
| 10 to 300 revolutions | 1.4e-14 | 5.0e-16 | 6.1e-15 | 1.8e-15 |
| 1e-9 to 1e-2 above the minimum time | 2.0e-7 | 2.7e-12 | 2.4e-7 | 9.4e-8 |
| nearly closed | 5.2e-15 | 5.4e-16 | 5.2e-15 | 5.3e-10 |
| nearly coincident, short way | 4.4e-16 | 2.0e-16 | 3.7e-16 | 1.7e-14 |
| within 0.1 rad of 180 degrees | 1.8e-9 | 1.4e-12 | 1.8e-9 | 1.3e-9 |
| 180 degrees, plane normal | 1.3e-15 | 6.5e-16 | 1.3e-15 | 2.3e-16 |
| fast, short way | 6.2e-16 | 2.0e-16 | 5.8e-16 | 1.7e-16 |
| long times | 9.6e-16 | 3.8e-16 | 1.1e-15 | 3.1e-16 |
| long way, 1e-6 to 0.1 of the parabolic time | 1.9e-6 | 4.7e-16 | 3.3e-6 | 2.5e-16 |

The last row is the one failure to reach the rounding level. On the fastest long-way hyperbolas (`cosh w` near 1e12) the velocities themselves are only good to about 1e-6 (1.1e-6 on the worst case above), and the derivatives follow them (1.9e-6). This is the plain solve, unchanged here.

**Cancellation.** Differentiating the time equation as written loses figures in proportion to `cosh w` on long-way hyperbolas and about six on nearly closed transfers: these kinds had errors of 6e-4 and 2e-9 before the forms below. `G = y*F + b/sqrt2` is therefore taken as `t/sqrt(y)`, fast hyperbolas have forms of their own for `F_C` and `b*(1/sqrt2-C*F)-C*G_C`, and below 90 degrees the gradient of `y` is split so that `e_i - R*grad ln A` is formed directly.

**Times**, Apple M1 Pro, GNU Fortran, `-O3 -fno-fast-math` for both solvers, ns per case on one thread, shuffled cases that both solve, best of 9 interleaved rounds. ivLam is `ivLam_NtildeWithDerivs` without second derivatives.

| Set | `excali_one` | `excali_solve_jacobian` | `excali_batch`, 1000 | `excali_batch_jacobian`, 1000 | ivLam | ivLam with derivatives |
|---|---:|---:|---:|---:|---:|---:|
| `t_low` | 87 | 198 | 41 | 125 | 183 | 293 |
| `t_high` | 95 | 200 | 38 | 126 | 190 | 309 |
| `t_multi` | 139 | 244 | 64 | 152 | 262 | 379 |

The derivatives are one scalar loop over each block and do not vectorize: they add 84 to 88 ns a case in a batch of 1,000. A single `excali_solve_jacobian` takes 105 to 111 ns more than `excali_one`. The dimensional plain solve, `excali_solve`, is not in the table because this program's figure for it varied between runs (101 to 175 ns; 101 to 154 in the comparison with the parent).

**Agreement with ivLam** on the same cases: median 1e-15, 99th percentile 4e-12 to 3e-11; 2 to 25 cases of 30,000 per set differ by more than 1e-8. On the worst of each set, checked at 90 digits, the error is ivLam's (up to 5.8e-3 at 180.000006 degrees, where ExCALI's is 7e-10).

## Fast long-way hyperbolas (2026-12-29)

On long-way hyperbolas well below the parabolic time, velocities lost figures: about 1e-14 at 1/100 of it, 3e-12 at 1/1,000 and 2e-6 at 1/1,000,000, although these cases are well conditioned. This is as old as the hyperbola code. `G = y*F + b/sqrt2` was formed without cancellation, but `dG/dC = y*F' - b*F` and the second derivative were not: their terms agree to one part in `cosh w`. All three now come from

```
sqrt2*sinh(w)^3*G = H = sinh(w)*(C-b) - w*y,   dH/dC = 2*sinh(w) + b*w,   d2H/dC2 = (2*C+b)/sinh(w),
```

in `solve_case` and `solve_block`, for `C = cosh w > 1.6`. Their double-precision errors stay below 5e-15 from `C = 10` to 1e12 (before: up to 5e-4).

Largest |dv|/|v| over 12 random long-way cases a row, rotated in 3-D, against 60-digit solutions:

| tof / parabolic time | `cosh w` (median) | before | single | batch | one-ulp change of the inputs |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 8.6 | 3.8e-16 | 4.6e-16 | 4.0e-16 | 3.7e-16 |
| 1e-1 | 1.9e2 | 4.6e-16 | 5.0e-16 | 5.0e-16 | 3.4e-16 |
| 1e-2 | 1.6e4 | 1.7e-14 | 4.4e-16 | 4.5e-16 | 3.5e-16 |
| 1e-3 | 3.2e6 | 2.8e-12 | 5.4e-16 | 5.9e-16 | 3.4e-16 |
| 1e-4 | 2.1e8 | 1.9e-10 | 4.8e-16 | 3.5e-16 | 3.4e-16 |
| 1e-5 | 1.5e10 | 1.6e-8 | 4.7e-16 | 4.9e-16 | 3.5e-16 |
| 1e-6 | 1.6e12 | 1.9e-6 | 5.1e-16 | 5.9e-16 | 3.4e-16 |

- **Derivatives** follow the velocities: the row "long way, 1e-6 to 0.1 of the parabolic time" of the entry above goes from 1.9e-6 to 1.0e-15 (single) and from 3.3e-6 to 1.1e-15 (batch), "hyperbola" from 2.7e-14 to 2.1e-15.
- **Other cases:** statuses and half flags are identical on the 17 reference sets and 2 million random cases, and medians move by less than 1%.
- **Time** (M1 Pro, 6 interleaved rounds, against the previous commit): `t_low` single +0.5%, batches 1.3% faster; hyperbolas at 1e-3 to 0.3 of the parabolic time, single +2% (2 ns), batches 1.7% faster.
- **Native Linux** (GitHub runners, GCC 13 and 14): `excali_one` and `excali_solve` are within 3% of the single-method commit on AMD EPYC 9V45 and 7763 and on Neoverse N2. Against `main` before the work of 2026-12-29, batches of 1,000 are 1.07 to 1.37 times as fast with `-O3` and `excali_solve` 1.12 to 1.35 times. `excali_one` ranges from 1.17 times as fast to 6% slower with `-O3`, and to 8% slower with this library's flags; the slowest is Neoverse N2 with GCC 13, a combination not in the entries above.
- **Test:** `fast_long_way` in `tests/test_excali_standalone.f90` compares single and batch with quad-precision solutions up to `cosh w = 1e12`; the previous code fails it.

## Source in three files (2026-12-30)

The solver code is now in one file, `src/excali_solver.f90`, and every table in `src/excali_starters.inc`, written by one generator, `tools/gen_starters.py`. `src/excali_c.f90` is unchanged. Earlier entries name files that no longer exist:

| Before | Now |
|---|---|
| `src/excali_solve_case.inc` | section 2 of `src/excali_solver.f90`, `solve_case` |
| `src/excali_nearly_closed.inc` | section 4, `nearly_closed` |
| `src/excali_solve_block.inc` | section 6, `solve_block` |
| `src/excali_jacobian.inc` | section 7, `case_jacobian` |
| `src/excali_nearly_closed_tables.inc`, `tools/gen_nearly_closed.py` | `src/excali_starters.inc`, `tools/gen_starters.py` |

**Results** are bit-identical to the previous source: every table value, and velocities, statuses, half flags and derivatives of all five public routines on 21 test sets and 2 million random cases, with `-O3` and with this library's flags (34.6 million results, Apple M1 Pro, GNU Fortran 16.2). Smaller sets are identical on Linux with GCC 13 and 14, on x86-64 (also with `-march=x86-64-v3 -ffp-contract=fast`) and ARM64. Accuracy is therefore that of the entries above.

**Formulas written twice.** `solve_case` and `solve_block` repeat about ten formulas. Each was moved into one shared procedure and timed against the moved source on an M1 Pro; those not slower there were also timed on GitHub's Linux runners (AMD EPYC 9V45 and 7763, Intel Xeon 6975P, Neoverse N2 and V3; GCC 13 and 14; `-O3`, this library's flags, and `-march=x86-64-v3` on x86). A formula stays shared only where results are identical and neither single solves nor batches get slower:

| Formula | Shared | Why |
|---|---|---|
| rectangle ratio, `rectangle_root` | yes | |
| 1-cos and sin of small offsets, `small_angle` | yes | |
| cubic interpolation weights, `cubic_weights` | yes | |
| sine and cosine series of `v/2` | no | as one procedure, batches up to 7% slower; as two functions, together with the three above, single solves up to 5% slower with this library's flags (Xeon 6975P, GCC 14); on their own up to 5% faster with `-O3` (EPYC 7763, GCC 14) |
| `F`, `F'`, `F''` through the parabola | no | batches up to 20% slower, single solves up to 13%; as three functions 14% and 11% |
| value at the root from both ends | no | batches up to 6% slower |
| `G` and its derivatives near a pole | no | single solves up to 7% slower (GCC 13) |
| table rows of multiple revolutions | no | batches up to 7% slower |
| `1/(T-t)` and its derivatives at an end | no | same speed, but the last digit of single solves changes in about 0.02% of cases |
| `G` on fast hyperbolas; table rows in `solve_case` | no | same speed, but last digits of some single solves change |

Two of the shared ones, `rectangle_root` and `cubic_weights`, showed batches up to 28% slower in one of the six x86 builds of the first Linux run. That was noise: the unchanged source showed 18% in another build, the batch code with `cubic_weights` was the same instruction for instruction, and a second run with two copies of each gave at most 1.6%.

Most of the slowdowns come from the compiler: with plain `-O3`, gfortran leaves a longer procedure as a call, which stops the batch loop around it from vectorizing. The three formulas save only a few lines, so they are in section 8 of the same file and not in one of their own.

**Time** against the previous source, single solves (`excali_one`, `excali_solve`) and batches of 10, 100 and 1,000, before and after 90 degrees, fast hyperbolas and multiple revolutions; change of the best of 30 interleaved rounds, one thread. "Repeat" is the largest change either way between the previous source and the moved source without shared formulas, whose machine code is the same except for register names and a few reordered instructions:

| Native Linux | single solves | batches | repeat |
|---|---:|---:|---:|
| EPYC 7763, GCC 13 | -0.3 to +0.4% | -1.3 to +0.8% | 1.0% |
| EPYC 7763, GCC 14 | -0.3 to +0.6% | -0.8 to +0.9% | 0.9% |
| Neoverse N2, GCC 13 | -0.2 to +0.3% | -0.3 to +0.5% | 0.7% |
| Neoverse N2, GCC 14 | -0.4 to +0.3% | -0.3 to +0.2% | 0.3% |

On Linux, `solve_case` compiles to the same instructions with and without the shared formulas (GCC 13 and 14, x86-64 and ARM64, all the flags above).

On the M1 Pro, the moved source is within 1% of the previous one, and the version with the shared formulas within about 1% of the moved source, as are second copies of both. The exception is `excali_solve` with `-O3`: its own code is unchanged, but its readings over 9 rounds scatter by a few percent; over 40 rounds (before 90 degrees) it is within 0.3%.

## ExCALI v1 updated (2027-01-01)

The v1 source and its README are now the later `Exact_v2.2` version: regular contour rectangles are narrower (161 of width 0.5) and use 4 points instead of 10; the end rectangles near `z = 0` and `4*pi^2` keep 10. The previous source is in commit `0488cef`. The current solver (`src/`) is unchanged.

One million elliptic zero-revolution cases against quad-precision truth, one thread, Apple M1 Pro, GNU Fortran 16.2, `-O3` (the serial build also without vectorization); times are the median of three interleaved runs, in ns per case.

| Build | Source | median error | 99.9% | max | pass | no solution | single calls | one batch |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| serial | previous | 2.26e-16 | 3.60e-13 | 2.09e-10 | 99.971% | 290 | 120.1 | 92.6 |
| serial | updated | 2.26e-16 | 3.65e-13 | 2.09e-10 | 99.971% | 290 | 107.0 | 80.8 |
| `-DEXCALI_VECTOR` | previous | 2.24e-16 | 3.60e-13 | 2.09e-10 | 99.971% | 290 | 120.6 | 99.8 |
| `-DEXCALI_VECTOR` | updated | 2.24e-16 | 3.64e-13 | 2.09e-10 | 99.971% | 290 | 106.8 | 84.0 |

Timings of ExCALI v1 before this date used the previous source. CTest passes 5/5 with OpenMP on and off.

## Folders rearranged; threads in the Fortran library (2027-01-01)

**Moves.** The solver sources in `src/` are unchanged apart from two comments.

| Before | Now |
|---|---|
| `original/excali_v0.F90`, `adapters/excali_v0_adapter.f90`, `tests/test_excali_v0.f90` | `previous_versions/v0/` |
| `original/excali_v1.F90`, `README.md`, `CHANGES.txt`, `adapters/excali_v1_adapter.f90`, `tests/test_excali_v1.f90` | `previous_versions/v1/` |
| `python/test_excali.py` | `tests/test_excali_python.py` |
| `docs/VALIDATION.md` | `docs/HISTORY.md`; `VALIDATION.md` is now a summary |

**Build.** ExCALI v0 and v1 are built only with `-DEXCALI_BUILD_PREVIOUS=ON`. The build works inside another CMake project (`add_subdirectory`), which failed before because it looked for the v1 source in that project.

**Threads.** The library `excali` was compiled without OpenMP, whatever `EXCALI_OPENMP` said, so `excali_batch` called from Fortran ran on one thread. The C library and the comparison repository's build were not affected. It now uses OpenMP; the new test `excali_threads` fails if it runs on one thread or if any bit differs from one thread. Time on an Apple M1 Pro (6P+2E), GNU Fortran 16.2, 100,000 mixed cases, ns per case, range over the runs, interleaved:

| | before | now |
|---|---:|---:|
| `excali_one` | 96.6-98.5 | 96.9-98.1 |
| batches of 100, one thread | 46.1-47.7 | 46.1-47.2 |
| one batch, one thread | 44.9-45.9 | 45.1-45.8 |
| one batch, default threads | 45.1-45.8 | 8.4-8.7 |

**Tests.** CTest 6/6 with and without OpenMP (4/4 in the default build, without the previous versions) and pytest 12/12.

## Name and license (2027-01-01)

- **Name:** ExCALI in all text, including older entries of this file. The GitHub repository is renamed too; the old address redirects. File, module and routine names stay lower case (`excali_solver`), and build settings upper case (`EXCALI_OPENMP`).
- **License:** GNU GPL, version 3 or later, as ivLam. The supplied v0 and v1 files are not covered. The authors are named in the README and the source files.
- **Code:** only comments and message texts change.
- **CI:** one job per system, with and without OpenMP in each. Of 120 macOS jobs in the 60 latest runs, the 79 that got a machine all passed and the others never started, because GitHub had no Mac free. A change now asks for one Mac instead of four, and jobs that never started are retried up to three times.

## Against ivLam on native Linux, and the inline flag (2027-01-01)

Twenty GitHub machines: 12 x86-64 (AMD EPYC 7763, 9V45, 9V74; Intel Xeon 6975P-C, 8370C, 8573C) and 8 ARM64 (Neoverse N2), with GCC 13.3, 14.2, 14.4 and 16.2 and two processors each. [VALIDATION.md](VALIDATION.md) has the times.

**Method.** The comparison repository's build of both solvers, with one timing program, run from a test branch that has since been removed (last commit `802c6f2`). Random transfers rotated in 3-D, 20,000 of each kind, that both solvers solve to within 1e-6 of each other: ellipses, hyperbolas at 0.3 to 0.95 of the parabolic time, fast ones at 0.01 to 0.3 of it, and 1 to 10 revolutions. Best of 54 rounds in six runs that alternate between the builds. A second copy of the same program differs by 0.2% (median), 1.9% (95th percentile) and at most 4.2%.

**The flag `-finline-limit=2000`** for both solvers, change of the time of single solves, median over the kinds:

| | ivLam | ExCALI | ExCALI, batches of 1,000 |
|---|---:|---:|---:|
| Linux, x86-64, GCC 13 to 16 | -0.7 to +0.1% | -2.1 to +3.6% | -0.9 to +0.7% |
| Linux, ARM64, GCC 13 to 16 | -0.1 to +0.1% | -0.5 to +2.0% | -0.3 to 0.0% |
| Apple M1 Pro, GCC 16.2 | -9.9% | 0.0% | -0.7% |

It makes ivLam faster only on the Mac. There, ExCALI's single solves on the mixed set take 0.52 of ivLam's time without it and 0.58 with it. On Linux the comparison is the same either way.

**AVX2** (`-march=x86-64-v3`) for both makes ExCALI's batches of 1,000 24 to 41% shorter and ExCALI's single solves 10% shorter to 1% longer. ivLam's single solves change by -5 to +1%.

## Previous versions: v1.1 and the ExCALI-V1 submodule (2027-01-01)

- **v1 and v1.1** now come from their own repository, [ExCALI-V1](https://github.com/Ossama-Abdelkhalik-Lab/ExCALI-V1), as the submodule `previous_versions/v1/ExCALI-V1`. The copied v1 file, its README and its change list are removed; they described a benchmark folder (`Exact_v2.2`) that was never here. The removed file and the repository's `excali_v1.F90` differ only in module and routine names.
- **The library `excali_v1` builds v1.1** instead of v1, with the same calls. v1.1 has a finer guess table and better rectangles near 360 degrees. In ExCALI-V1's benchmark (1,000,000 problems per set, Apple M1 Pro, serial build) the 99.9% error falls from 2.9e-11 to 4.5e-14 above 355 degrees, and from 3.6e-13 to 7.6e-14 on the general set. The worst error at eccentricities of 0.85 to 0.999 falls from 0.12 to 3.5e-9. Batches take about the same time, single solves 4 to 11% longer.
- **License and authors:** Aimar Negrete is added to the authors, and the license now covers v0, v1 and v1.1 too.
- The current solver is unchanged.
- **Later the same day,** the submodule moved to ExCALI-V1 `dcef1de`. Only its documents changed: a description of the method, and a README that says why to use v1.1. On some short arcs with long flight times v1 returns wrong velocities without a warning; of 250,000 arcs under 5 degrees, 687 were outside the tolerance with v1 and none with v1.1.

## Intel's ifx, and a check of the tables (2027-01-01)

The solver and its tables are unchanged.

**ifx.** `CMakeLists.txt` accepts Intel's ifx on Linux, with `-O3 -fp-model=precise -no-ftz`, and CI tests it with and without OpenMP. All tests pass, v0 and v1.1 included. The source needed no change; the C test links with `-nofor-main`.

**Method.** Eight GitHub machines (3 AMD EPYC 7763, 3 EPYC 9V45, 2 Intel Xeon 6973P-C), ifx 2026.3.1 and GNU Fortran 15.2. 20,000 transfers of each of eight kinds, rotated in 3-D: ellipses, hyperbolas, fast hyperbolas, 1 to 10 revolutions, a mix of these, arcs under 5 degrees, within 0.01 rad of 180 degrees, and within 0.1 rad of 360 degrees. The reference is a quad-precision solution for the rounded inputs. Times are the best of 35 to 42 rounds, alternating between builds. A copy of the same program differs by at most 2.3% on the mix, mostly by less than 0.5%.

**Accuracy.** No build of ExCALI, at any flags below, has a case outside `1e-10 + 1e-10*|v|` or a rejected one. ifx and GNU Fortran for plain x86-64 (`-march=x86-64`) agree to the digits printed.

| Largest relative error, single solves | GNU, AVX2 | GNU, x86-64 | ifx |
|---|---:|---:|---:|
| ellipses | 9.9e-15 | 4.3e-14 | 4.3e-14 |
| hyperbolas | 3.7e-15 | 2.8e-13 | 2.8e-13 |
| 1 to 10 revolutions | 3.5e-15 | 1.3e-13 | 1.3e-13 |
| near 180 degrees | 2.2e-15 | 5.9e-11 | 5.9e-11 |

The difference is the fused multiply-add: a Mac build with `-ffp-contract=off` gives the same numbers as ifx. Near 180 degrees it is the subtraction `r2-(d/n1**2)*r1`, whose product is rounded before most of it cancels. `-fp-model=precise` turns fusing off in ifx, also with `-march=x86-64-v3`, `-fma`, `-xCORE-AVX2` or `-ffp-contract=fast`. With AVX2, ifx's default model fuses and is 4 to 6% faster, but the single solves near 180 degrees do not gain digits from it, and it allows the compiler to assume there are no NaNs.

**Time.** [VALIDATION.md](VALIDATION.md) has the table. With the same instruction set, ifx takes 0 to 6% less time than GNU Fortran on single solves and 12 to 17% less on batches of 1,000. `!DIR$ VECTOR ALWAYS` on the batch loops makes batches 2 to 4% slower, and a higher inlining limit changes them by about 1%; neither is used. GNU Fortran on Ubuntu 26.04 targets x86-64-v3 (AVX2) by default, unlike on earlier versions, so its plain `-O3` times are AVX2 times.

**Tables.** `tools/gen_starters.py --check` compares `src/excali_starters.inc` with newly generated tables, and the test `excali_tables` runs it. The file is reproduced exactly on the Mac. Elsewhere rounding changes some values, by at most 3.2e-8, so the check allows 1e-7. The least-squares coefficients `bb` change by 4e-4, but their polynomials only by 5e-6, so those are compared by value, within 1e-4.

## The transfer plane near 180 degrees (2027-01-01)

**The fault.** The plane comes from `r1 x (r2-p*r1)`, `p = (r1.r2)/r1**2`. Near 180 degrees `p*r1` cancels most of `r2`, and what is left has the rounding error of the product unless the compiler fuses the multiply and the subtract. GNU Fortran does on ARM and with AVX2; ifx as built here and GNU Fortran for plain x86-64 do not. The entry above measured this down to 1e-6 rad from 180 degrees, where the error stays inside the tolerance. Closer, it does not: of 20,000 transfers at 1e-12 to 1e-6 rad, 15,723 were outside `1e-10 + 1e-10*|v|`, and the largest relative error was 5e-5. Results on the Mac and on ARM are not affected, because fused multiply-adds were used there.

**The change.** Within 3 degrees of 0 or 180 degrees (`|r1 x r2|**2 < 0.003*(r1*r2)**2`), `small_cross` splits `p` and `r1` into factors of half length, whose products are exact, and subtracts the four products one by one. `solve_case` and `solve_block` both use it. The factors come from clearing bits: with the usual multiplication by 2**27+1, GNU Fortran on ARM fused the splitting itself under `-finline-limit=2000`, and the error grew to 4e-14 at 1e-11 rad.

**Accuracy,** 20,000 transfers of each kind against quad precision, largest relative error, batches of 1,000:

| | before, without fused multiply-adds | after, without | before and after, with them |
|---|---:|---:|---:|
| ellipses | 4.3e-14 | 1.3e-14 | 1.7e-14 |
| hyperbolas | 2.8e-13 | 2.6e-15 | 2.7e-15 |
| 1 to 10 revolutions | 1.3e-13 | 3.3e-15 | 3.7e-15 |
| 1e-6 to 0.01 rad from 180 degrees | 5.9e-11 | 2.3e-15 | 2.2e-15 |
| 1e-12 to 1e-6 rad from 180 degrees | 5.1e-5 | 2.0e-15 | 2.1e-15 |

ifx (also with AVX2) and GNU Fortran for plain x86-64 give the same figures. No status changes in 12,000,000 random stress solves of every kind, in three builds with and without fused multiply-adds; with them, the velocities differ from before by at most 7.4e-14.

**Time,** four GitHub machines (AMD EPYC 9V74, two Intel Xeon 8573C, Xeon 8370C), change of the time per case: median over the machines and five kinds of ordinary transfers, and in the last two columns within 0.01 rad of 180 degrees:

| | single | batches of 1,000 | single, near 180 | batches, near 180 |
|---|---:|---:|---:|---:|
| GNU, plain x86-64 | +0.9% | +2.0% | +17% | +13% |
| GNU, AVX2 | +1.1% | +2.4% | +26% | +15% |
| the same with this library's flags, plain x86-64 | +0.7% | +1.7% | +6% | +13% |
| the same with this library's flags, AVX2 | +1.5% | +2.0% | +4% | +16% |
| ifx, plain x86-64 | +0.2% | -1.0% | +23% | +22% |
| ifx, AVX2 | +0.7% | +0.8% | +25% | +19% |

On an Apple M1 Pro, ordinary transfers take 0 to 4% longer. Batches list the cases first, without a branch: in an earlier form of the change a branch in the loop cost 3.5% there instead of 2%, and splitting every case 5.5%.

**Test.** `excali_truth` checks that the velocities stay in the plane of the two positions, down to 1e-11 rad from 180 degrees. The previous code fails it without fused multiply-adds.

## Version 2.0.0 (2027-01-02)

The first tagged version, `v2.0.0`. The solver source is the same as in the entry above (git blob `fa760abc`), so accuracy and timing don't change. The number follows the previous versions v0, v1 and v1.1.

- `METHOD.md` said that any starter within 5% gets a second rectangle. The short-time side of zero revolutions has none; the text now says so, with the count from a stress run.
- The same source was checked by `studies/run_studies.sh` in Lamberts-Comparison (Apple M1 Pro, GNU Fortran 16.2): 200,000 transfers of ten kinds and 2,000,000 stress cases against quad-precision references, with no valid case rejected and no wrong status.

## Authors, and current numbers in the documents (2027-01-02)

- **Authors.** ExCALI: Matthew Staber, Laila Yahya, David Tuck Forbes, Ossama Abdelkhalik. v1 and v1.1: Laila Yahya, David Tuck Forbes, Matthew Staber, Ossama Abdelkhalik. v0: Ossama Abdelkhalik, Aimar Negrete. This replaces the list of 2027-01-01. In the source files only the copyright line changes, so accuracy and timing don't.
- `VALIDATION.md` has the results of version 2.0.0, and the README no longer repeats older timings.
