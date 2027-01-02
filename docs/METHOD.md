# Method

How ExCALI solves Lambert's problem since 2026-12-29. The code is `src/excali_solver.f90`: `solve_case` (one case), `solve_block` (batches, the same formulas as vectorized loops), `near_minimum` and `nearly_closed`. Measured accuracy and times are in [VALIDATION.md](VALIDATION.md), and the dated record in [HISTORY.md](HISTORY.md).

## 1. One equation for every conic

Given `r1`, `r2`, the time `tof` and `mu = 1`, let `theta` be the transfer angle, `R = r1+r2` (lengths), and

```
A = ±sqrt(r1 r2 (1+cos theta))      (+ short way, - long way)
b = sqrt2 A/R,    k2 = 1-|b| = chord^2/(R (R + sqrt2 |A|)),    t = tof/R^1.5.
```

The unknown is `v`, half the change of eccentric anomaly within one turn, and `m` counts the complete revolutions. With `y = 1 - b cos v`,

```
T(v) = sqrt(y) (y F(v) + b/sqrt2) = t,      F = (v + m pi - sin v cos v)/(sqrt2 sin(v)^3).      (1)
```

This is the universal-variable time equation in units of `R`. Hyperbolas have `C = cosh w` in place of `cos v`, with `F = (sinh w cosh w - w)/(sqrt2 sinh(w)^3)`, and the parabola is `C = 1`. `F` satisfies

```
F' = (sqrt2 - 3 cos v F)/sin v,
```

so `T'` and `T''` cost a few multiplications once `F` is known. `k2` is computed from the chord, which keeps its digits when the endpoints are close.

- **Zero revolutions:** `T` falls from infinity at `v = pi` to zero at the hyperbolic end, so there is one root.
- **`m >= 1`:** `T` is infinite at both `v = 0` and `v = pi` and has one minimum `t_min` at `v*`. There are two roots above it, one at it, and none below.

## 2. The root from a rectangle of zero height

`f = 1/(T-t)` has a simple pole at the root `r`, with residue `1/T'(r)`. ExCALI v1 integrates `f` and `v f` around a thin rectangle and takes the ratio. In the limit of zero height the ratio needs real arithmetic only. For any quadrature rule on `[c-L, c+L]`, let `Q[g']` be the exact integral of a derivative minus the rule's value. Then

```
root = c + Q[((x-c) f)']/Q[f'].                                                                  (2)
```

**Why it works.** Write `f = a/(x-r) + h` with `a = 1/T'(r)` and `h` analytic. `Q` is linear, so

```
Q[((x-c)f)'] = (r-c) a Q[(1/(x-r))'] + Q[((x-c)h)'],    Q[f'] = a Q[(1/(x-r))'] + Q[h'],
```

and the error of (2) is exactly `Q[((x-r)h)']/Q[f']`. The pole contributes nothing to it. Only the rule's error on the analytic remainder is left, which is tiny when the interval is small against the distance to the next singularity.

**The rule.** ExCALI uses the trapezoidal rule with its end correction, which needs `f`, `f'` and `f''` at the two ends. In units of `L`,

```
Q[g'] = g(1) - g(-1) - (g'(1) + g'(-1)) + (g''(1) - g''(-1))/3 = (2/45) g^(5)(xi),
```

the last form for `g` analytic on the interval. `f` is never evaluated at the root.

**The error.** With `z = (r-c)/L`, the pole gives `Q[(1/(x-r))'] = W(z)/L`,

```
W(z) = 2/(1-z^2) + 2 (1+z^2)/(1-z^2)^2 + 4 (1+3z^2)/(3 (1-z^2)^3),    W(0) = 16/3,
```

and, leaving out `Q[h']`, which is smaller by another factor of order `(L/R_s)^6`,

```
error = (2/45) L^6 g5(xi) T'(r)/W(z),    g5 the fifth derivative of (x-r)/(T-t).                  (3)
```

For a root well outside the interval, `W` falls as `-16/(3 z^6)`, so the error grows with the sixth power of the root's distance from the centre. If the starter is off by `d`, and `R_s` is the distance from the root to the next singularity, the error is of order `(d/R_s)^6 R_s`.

ExCALI takes `L = R_s/512` and accepts `|root - c| <= 0.002 R_s`, about the half-width. Then (3) is of order `1e-17 R_s` or less, below rounding. In 36 test cases in 60-digit arithmetic, the true error was 46 to 99.7% of the largest value (3) allows, and at most `2.8e-18 R_s`.

For the long-time side of zero revolutions (`t` at or above the time at 90 degrees) and for whole revolutions, a starter outside `0.002 R_s` but within 5% puts the first result within about `2e-8 R_s` of the root, so one more rectangle centred there finishes. This is done at most once. In 1,765,837 solved stress cases it happened 130 times, always on the long-time side, close to the edge of its table. The short-time side has no second rectangle: every test case there lies inside the first one, and a result outside it would return status -4.

## 3. Starters

`R_s` and the unknown depend on the region. The tables hold single-precision values and are read with 4x4 cubic interpolation (`tools/gen_starters.py`).

| Region | Unknown | Starter |
|---|---|---|
| `m = 0`, `t < T(pi/2)`: ellipses before `v = pi/2`, the parabola, every hyperbola | `C` | closed form for large `t` or small `y`, times a table |
| `m = 0`, `t >= T(pi/2)` | `pi - v` | table in `(T(pi/2)/t)^(1/3)` and `k2^(1/4)` |
| `m >= 1` | distance to the pole on the branch's side | tables for `t_min` and `v*`, then one in `sqrt(sigma)`, `sigma = sqrt(1-(t_min/t)^(1/3))`, `k2^(1/4)` and `1/m` |

In the first region `F` and its derivatives are polynomials in a rational function of `1-C` up to `C = 1.6`, across the parabola, and closed forms beyond.

## 4. Near a minimum time

For `sigma < 0.02` the other branch's root is close, and `t - t_min` has few digits left. Two rectangles replace one:

1. `1/T'` has a simple pole at `v*`. The ratio (2) on it, about the tabulated `v*`, gives the minimum. `T(v*)` is then evaluated with its rounding corrected, and decides: status 5 for `t` below it, 1 within 32 units in the last place, otherwise two roots.
2. The root's starter is the solution of the cubic Taylor polynomial of `T` at `v*`. The ratio on `1/(T-t)` finishes it, with `T - t = (T - T(v*)) - (t - T(v*))` and the first difference written as increments that do not cancel.

The root itself is ill-conditioned there: one unit in the last place of `t` moves it by about `1/sigma` units.

## 5. Transfers that end almost where they started

When the chord is under about 1.4% of `R` (`k2 < 1e-4`) and the path is the long way or makes complete revolutions, `y` is almost zero at one pole. The minimum then lies about `k2^(1/4)` from that pole, and roots can be closer still, where no table on a fixed grid resolves them.

- **Minimum:** the pole's two leading terms balance in a quartic, solved in closed form, within 0.5%. A rectangle on `1/T'` of half-width `R_s/32` then gives `v*`.
- **Root:** closed forms for the layer at the pole, for the body beyond it (a small table) and for the stretch between them, within 10% of `R_s`. A rectangle of half-width `R_s/4` brings it within `3e-4 R_s`, and the rectangle of section 2 finishes it.

## 6. Velocities

With the root's `y` and `C`, the radial and transverse components of `v1` and `v2` follow in closed form. Each has two algebraically equal forms, and the one without cancellation is used. Near the parabola, and near the shortest short-way times, the Lagrange form `v1 = (r2 - f r1)/g` is better conditioned and is used there. The choice depends on the starter, not on the finished root, so both forms are valid at the switch.

`r1 x r2` is formed as `r1 x (r2 - p r1)`, `p = (r1.r2)/r1^2`, which removes the part of `r2` along `r1` first. Within 3 degrees of 0 or 180 degrees `p r1` cancels most of `r2`, so `p` and `r1` are split there into factors of half length, whose products are exact.

At exactly 180 degrees `A = 0` and `r1 x r2 = 0`: the time equation still holds with `b = 0`, and the caller's `plane_normal` gives the plane.

## 7. What is proved and what is measured

- Equations (1) and (2) and the error formula of (2) are exact. The bound (3) follows from the rule's remainder term, with `Q[h']` left out.
- That every starter lies within its stated distance is measured, on 17 reference sets and millions of random cases, not proved. A starter beyond the 5% limit would give status -4, not a wrong answer. No valid test case returns it.
