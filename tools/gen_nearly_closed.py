"""Generate the starter tables for transfers that end almost where they started
(src/excali_nearly_closed_tables.inc, used by src/excali_nearly_closed.inc).

usage: python3 tools/gen_nearly_closed.py [OUT]

As the chord goes to zero, the time tends to |b|**1.5 times a function of one variable
(the body limit), and a boundary layer at the pole corrects it. b = +-sqrt(2)*A/R.

Zero revolutions, long way: d = pi - v from T/|b|**1.5, polynomials bb (long_body).

Multiple revolutions: with mu = 1/M (short way, M = m*pi) or -1/M (long way,
M = (m+1)*pi), T = M*|b|**1.5*Q(x)/4, Q(x) = (1 + mu*(x + sin x))/cos(x/2)**3, x = v
(short way) or pi - v (long way). Q increases to infinity at pi; on the long way
it has a minimum at x_b ~ 8|mu|/3, where x_b/(8|mu|/3) - 1 = mu**2*poly(mu**2)
(bt_db, degree 4, 2e-8 for m >= 1). Inverse tables of the far side, 8 mu
points by 16, uniform:
  x <= pi/2: bt_a(:,:,1) = x/xq (short way, mu in [0,1/pi]), xq the root of
  3xq**2/8 + 2*mu*xq = Q - 1, on xq/xq(pi/2); bt_a(:,:,2) = (x - x_b)/(xq - x_b)
  (long way, |mu| in [0,1/(2pi)]), xq = x_b + sqrt(8*(Q - Q_b)/3), on
  (xq - x_b)/(xq(pi/2) - x_b);
  x >= pi/2: bt_b = cos(x/2)/c0, c0 = Q**(-1/3), on c0/c0(pi/2), signed mu in
  [-1/(2pi),1/pi].
Every value tends to a finite limit at its ends, so the interpolated root
keeps its relative accuracy at x_b and at pi (within 3e-4 of min(x - x_b, pi - x)).
"""
import sys
import numpy as np

PI = np.pi
BB_DEG = 5


def P_body(d):
    """T/|b|**1.5 near the long-way limit y_end -> 0, d = pi - v, without
    cancellation: in v = pi - d, (v - sin v cos v)/(4 sin(v/2)**3) - cos(v/2),
    with the series of v - sin(2v)/2 below v = 0.5."""
    v = PI - d; s = np.sin(v / 2)
    ser = np.zeros_like(v); term = np.ones_like(v)          # sum (-1)^(k+1) 4^k v^(2k+1)/(2(2k+1)!)
    for k in range(1, 12):
        term = term * (2 * v) ** 2 / ((2 * k) * (2 * k + 1)) if k > 1 else (2 * v) ** 3 / 6
        ser = ser + (-1) ** (k + 1) * term / 2
    num = np.where(v < .5, ser, v - np.sin(2 * v) / 2)
    return num / (4 * s ** 3) - np.cos(v / 2)


def long_body(deg=BB_DEG):
    """Long-way limit tau -> -1: d = pi - v from P_body(d) = t/|b|**1.5 in
    u = (t/|b|**1.5 - 1/3)/(pi/4 - 1/3) (P_body is 1/3 at the parabola and
    pi/4 at the pole). Least-squares polynomials of degree deg in the local
    variable of each half: v**2/u = sum bb(k,1) (4u-1)**k on [0,1/2] and
    d/(1-u) = sum bb(k,2) (4u-3)**k on [1/2,1]. Both quantities are smooth and
    finite at their ends; degree 5 is within 2.4e-5 of min(v,d)."""
    d = np.r_[np.linspace(1e-6, PI - 1e-6, 6000), PI - np.logspace(-6, -1, 400)]
    u = (P_body(d) - 1 / 3) / (PI / 4 - 1 / 3); v = PI - d
    lo = u <= .5
    P = np.polynomial.Polynomial
    c1 = P.fit(u[lo], v[lo] ** 2 / u[lo], deg, domain=[0, .5]).coef
    c2 = P.fit(u[~lo], d[~lo] / (1 - u[~lo]), deg, domain=[.5, 1]).coef
    return np.stack([c1, c2], axis=-1)


BT_NM = 8; BT_NA = 16; MU_S = 1 / PI; MU_L = 1 / (2 * PI)


def body_Q(x, mu):
    return (1 + mu * (x + np.sin(x))) / np.cos(x / 2) ** 3


def body_inv(Qv, mu, lo, hi):
    """x on [lo, hi] (Q increasing there) with body_Q(x, mu) = Qv, by bisection."""
    lo = np.broadcast_to(np.asarray(lo, float), np.shape(Qv)).copy()
    hi = np.broadcast_to(np.asarray(hi, float), np.shape(Qv)).copy()
    for _ in range(100):
        m = .5 * (lo + hi); up = body_Q(m, mu) < Qv
        lo = np.where(up, m, lo); hi = np.where(up, hi, m)
    return .5 * (lo + hi)


def body_db_poly():
    """Coefficients (highest first) of (x_b/(8a/3) - 1)/a**2 in a**2, a = |mu|,
    x_b the long-way minimum: a = 1/(x + sin x + 4 cos(x/2)**3/(3 sin(x/2)))."""
    k = np.arange(40); a = MU_L * (1 - np.cos(PI * (k + .5) / 40)) / 2
    lo = np.full_like(a, 1e-12); hi = np.full_like(a, 2.0)
    for _ in range(200):
        d = .5 * (lo + hi); up = 1 / (d + np.sin(d) + 4 * np.cos(d / 2) ** 3 / (3 * np.sin(d / 2))) < a
        lo = np.where(up, d, lo); hi = np.where(up, hi, d)
    return np.polyfit(a * a, (.5 * (lo + hi) / (8 * a / 3) - 1) / a ** 2, 4)


def body_min(a, C):
    """x_b and Q(x_b) - 1 (cancellation-free), as the solver computes them."""
    db = 8 * a / 3 * (1 + a * a * np.polyval(C, a * a)); c = np.cos(db / 2)
    return db, (2 * np.sin(db / 4) ** 2 * (1 + c + c * c) - a * (db + np.sin(db))) / c ** 3


def body_tables():
    C = body_db_poly(); a = np.linspace(0, 1, BT_NA); qh = lambda mu: body_Q(PI / 2, mu)
    A = np.zeros((BT_NA, BT_NM, 2)); B = np.zeros((BT_NA, BT_NM))
    for k, mu in enumerate(np.linspace(0, MU_S, BT_NM)):          # short way
        eh = qh(mu) - 1; xh = 2 * eh / (2 * mu + np.sqrt(4 * mu * mu + 1.5 * eh)); xq = a * xh
        x = body_inv(1 + 3 * xq ** 2 / 8 + 2 * mu * xq, mu, 0, PI / 2 + 1e-9)
        A[:, k, 0] = np.where(a > 0, x / np.where(a > 0, xq, 1), 1)
    for k, am in enumerate(np.linspace(0, MU_L, BT_NM)):          # long way
        db, em = body_min(am, C); xh = db + np.sqrt(8 * (qh(-am) - 1 - em) / 3); xq = db + a * (xh - db)
        x = body_inv(1 + em + 3 * (xq - db) ** 2 / 8, -am, db, PI / 2 + 1e-9)
        c = np.cos(db / 2); s = np.sin(db / 2); n = 1 - am * (db + np.sin(db))
        L2 = am * np.sin(db) / n - (am * (1 + np.cos(db)) / n) ** 2 + .75 / c ** 2   # (log Q)''
        A[:, k, 1] = np.where(a > 0, (x - db) / np.where(a > 0, xq - db, 1), np.sqrt(.75 / ((1 + em) * L2)))
    for k, mu in enumerate(np.linspace(-MU_L, MU_S, BT_NM)):      # far side, both ways
        c0 = a * qh(mu) ** (-1 / 3)
        x = body_inv(np.where(a > 0, 1 / np.maximum(c0, 1e-300) ** 3, np.inf), mu, PI / 2 - 1e-9, PI)
        B[:, k] = np.where(a > 0, np.cos(x / 2) / np.maximum(c0, 1e-300), (1 + mu * PI) ** (1 / 3))
    return A, B, C


def lit(x):
    """Shortest literal for float32(x) (correctly rounded on input)."""
    x = np.float32(x)
    a = np.format_float_positional(x, unique=True, trim='.')
    b = np.format_float_scientific(x, unique=True, trim='.', exp_digits=1)
    r = min(a, b, key=len)
    return r.replace('0.', '.', 1) if r.startswith(('0.', '-0.')) else r


def arr(f, name, M):
    """Declare a protected array and initialize it with DATA statements of
    whole columns (at most 1000 values, under the standard's 255
    continuation lines). Values are stored in single precision (relative
    rounding 6e-8, far below every starter's error) as the shortest decimal
    that rounds back to the same float32."""
    shp = M.shape
    f.write(f"   real(real32),protected::{name}({','.join(str(x) for x in shp)})\n")
    n1 = shp[0]; cols = [()] if len(shp) == 1 else list(np.ndindex(*shp[1:][::-1]))
    cols = [c[::-1] for c in cols]                      # Fortran column order
    per = max(1, 1000 // n1)
    groups = []
    for c in cols:
        if groups and len(groups[-1]) < per and groups[-1][-1][1:] == c[1:]:
            groups[-1].append(c)
        else:
            groups.append([c])
    for grp in groups:
        if len(shp) == 1:
            target = f"{name}(1:{n1})"
        else:
            # consecutive first-trailing indices with the rest fixed
            lead = [c[0] for c in grp]; rest = grp[0][1:]
            assert all(c[1:] == rest for c in grp) and lead == list(range(lead[0], lead[0] + len(lead)))
            idx = ",".join(str(r + 1) for r in rest)
            target = f"(({name}(ti_,tj_{',' + idx if idx else ''}),ti_=1,{n1}),tj_={lead[0] + 1},{lead[-1] + 1})"
        vals = np.concatenate([M[(slice(None),) + c] for c in grp]) if len(shp) > 1 else M
        f.write(f"   data {target}/ &\n")
        f.write(", &\n".join("      " + ",".join(lit(x) for x in vals[k:k + 16]) for k in range(0, len(vals), 16)))
        f.write("/\n")


if __name__ == "__main__":
    LB = long_body(); BA, BB, BC = body_tables()
    with open(sys.argv[1] if len(sys.argv) > 1 else "src/excali_nearly_closed_tables.inc", 'w') as f:
        f.write("   ! Generated by tools/gen_nearly_closed.py; do not edit.\n")
        f.write("   integer,private::ti_,tj_\n")
        f.write("   ! Zero revolutions, long way, d = pi-v from T/|b|**1.5 = th, u = (th-1/3)/(pi/4-1/3):\n")
        f.write("   ! v**2/u = sum bb(k,1)*(4u-1)**k on [0,1/2], d/(1-u) = sum bb(k,2)*(4u-3)**k on [1/2,1].\n")
        f.write(f"   integer,parameter::bb_n={LB.shape[0]}\n")
        f.write("   real(dp),protected::bb(bb_n,2)=reshape([" + ",".join(f"{x:.17e}_dp" for x in LB.T.ravel()) + "],[bb_n,2])\n")
        f.write("   ! Multiple revolutions, inverses of the body limit (mu = 1/M short way, -1/M long way):\n")
        f.write("   ! bt_a(:,:,1) = x/xq, bt_a(:,:,2) = (x-x_b)/(xq-x_b) for x <= pi/2; bt_b = cos(x/2)/c0 beyond.\n")
        f.write(f"   integer,parameter::bt_na={BT_NA},bt_nm={BT_NM}\n")
        f.write("   real(dp),parameter::bt_db(5)=[" + ",".join(f"{x:.17e}_dp" for x in BC) + "]\n")
        arr(f, "bt_a", BA); arr(f, "bt_b", BB)
