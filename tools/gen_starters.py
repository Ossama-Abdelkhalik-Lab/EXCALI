"""Generate every table of ExCALI (src/excali_starters.inc).

usage: python3 tools/gen_starters.py [OUT]     (numpy, mpmath)
       python3 tools/gen_starters.py --check   does the file match? (a test runs this)

1. The main tables: starters for the small rectangle. Units of R = r1+r2:
b = +-(1-k**2) (+ short way), k**2 = chord**2/(R*(R+sqrt2*A)), y = 1-b*cos(v),
and T = sqrt(y)*(y*F+b/sqrt2) = t. Cubic interpolation on uniform grids:
  st_low(:,:,h)   v < pi/2, the parabola and every hyperbola, on
                  (sqrt(t/T(pi/2)), k**2): C = cos v (cosh w) is Ccf*(1+table*y)
                  short way (h=1), Ccf*(1+table) long way (h=2), with Ccf the
                  closed form exact where y = 0;
  st_high(:,:,h)  v >= pi/2: (pi-v)/s on (s, sqrt k), s = (T(pi/2)/t)**(1/3);
  st_min(:,:,q,h) cbrt(t_min/m) (q=1) and v at t_min (q=2) on sqrt k, as
                  polynomials in 1/m;
  st_mrev(:,:,:,h) the branch roots' pole distance over its harmonic anchor on
                  (sqrt sigma, sqrt k), polynomials in 1/m, sigma =
                  sqrt(1-(t_min/t)**(1/3)); h = 1,2 short way, 3,4 long way,
                  branch -1 then +1.
st_f0..st_f2 are F and its derivatives in G = 1-C as polynomials in
p = G/(st_ga-G); F itself is exact at the parabola.
KL and S0 bound the tabulated k (v > pi/2 and multiple revolutions) and sigma.

2. Transfers that end almost where they started. As the chord goes to zero, the
time tends to |b|**1.5 times a function of one variable (the body limit), and a
boundary layer at the pole corrects it.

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
import io
import os
import re
import sys
try:
    import mpmath as mp
    import numpy as np
except ImportError as e:
    print(e)
    sys.exit(77)        # CTest reports the check as skipped

S2 = np.sqrt(2)
PI = np.pi

# ---- 1. Main tables ----

N_LOW, N_HIGH, N_MIN, N_SIG, N_K, DEG = 32, 32, 128, 20, 28, 4
KL, S0, EX = .01, .02, 1.04          # EX: the time grids extend 4% past the split
MS = np.array([1, 2, 3, 4, 6, 10, 20, 1000])


def bisect(below, lo, hi, n=70):
    """Vectorized bisection; below(x) is true left of the root."""
    for _ in range(n):
        c = .5*(lo+hi)
        f = below(c)
        lo, hi = np.where(f, c, lo), np.where(f, hi, c)
    return .5*(lo+hi)


def series(x, sign):
    """(v - sin v cos v)/(sqrt2 sin(v)**3) near v = 0, x = v**2 (sign -1 for w)."""
    from math import factorial
    num, den = np.zeros_like(x), np.zeros_like(x)
    for k in range(12, 0, -1):
        num = num*(-sign*x) + 2**(2*k)/factorial(2*k+1)
    for k in range(12, -1, -1):
        den = den*(-sign*x) + 1/factorial(2*k+1)
    return num/den**3/S2


def F_v(v):
    with np.errstate(all='ignore'):
        big = (v-np.sin(v)*np.cos(v))/(S2*np.sin(v)**3)
    return np.where(v < .7, series(np.minimum(v, .7)**2, 1), big)


def F_w(w):
    e = np.exp(-2*w)                  # scaled by exp(3w): no overflow at large w
    with np.errstate(all='ignore'):
        big = 2*((1-e*e)-4*w*e)*np.exp(-w)/(S2*(1-e)**3)
    return np.where(w < .7, series(np.minimum(w, .7)**2, -1), big)


def T_v(v, k, way, m=0):
    b = way*(1-k*k)
    y = np.where(way > 0, k*k+b*2*np.sin(v/2)**2, k*k-b*2*np.cos(v/2)**2)
    F = F_v(v) if m == 0 else (v+m*PI-np.sin(v)*np.cos(v))/(S2*np.sin(v)**3)
    return np.sqrt(y)*(y*F+b/S2)


def T_half(k, way):
    return PI/(2*S2)+way*(1-k*k)/S2


def T_C(C, k, way):
    """T as a function of C = cos v or cosh w (C >= 0)."""
    b = way*(1-k*k)
    y = np.maximum(1-b*C, 0)
    v, w = np.arccos(np.clip(C, -1, 1)), np.arccosh(np.maximum(C, 1))
    F = np.where(C <= 1, F_v(np.maximum(v, 1e-9)), F_w(np.maximum(w, 1e-9)))
    return np.sqrt(y)*(y*F+b/S2)


def root_v(t, k, way):
    return bisect(lambda v: T_v(v, k, way) < t, np.zeros_like(t), np.full_like(t, PI))


def root_C(t, k, way):
    b = way*(1-k*k)
    hi = np.minimum(np.where(b > 0, np.log1p(1/np.maximum(b, 1e-300)), 60.), 60)
    return np.expm1(bisect(lambda c: T_C(np.expm1(c), k, way) > t, np.zeros_like(t), hi))


def C_closed(t, k, way):
    b = way*(1-k*k)
    q = np.sqrt(b*b+8*t*t)
    return np.where(b > 0, 2/(b+q), (q-b)/(4*t*t))


def dT_v(v, k, way, m):
    b = way*(1-k*k)
    y = np.where(way > 0, k*k+b*2*np.sin(v/2)**2, k*k-b*2*np.cos(v/2)**2)
    sn, cn = np.sin(v), np.cos(v)
    F = (v+m*PI-sn*cn)/(S2*sn**3)
    F1 = (S2-3*cn*F)/sn
    y1, q = b*sn, np.sqrt(y)
    return .5*y1/q*(y*F+b/S2)+q*(y1*F+y*F1)


def t_min(k, way, m):
    v = bisect(lambda c: dT_v(c, k, way, m) < 0, np.full_like(k, 1e-6), np.full_like(k, PI-1e-6))
    return v, T_v(v, k, way, m)


def branch(t, k, way, m, span, h):
    """Distance of the branch root from its pole: 0 (h=0, branch -1) or pi (h=1)."""
    return bisect(lambda c: T_v(c if h == 0 else PI-c, k, way, m) > t, np.full_like(k, 1e-9), span)


def low():
    T = np.zeros((N_LOW, N_LOW, 2))
    X, U = np.meshgrid(np.clip(np.linspace(0, 1, N_LOW), 1e-5, 1-2e-7),
                       np.maximum(np.linspace(0, EX, N_LOW), 1.5e-2)**2, indexing='ij')
    k = np.sqrt(X)
    for h, way in enumerate((1, -1)):
        Th = T_half(k, way)
        t = U*Th
        v = root_v(np.maximum(t, Th*(1-1e-12)), k, way)         # C < 0 just past the split
        C = np.where(U > 1, np.cos(v), root_C(t, k, way))
        c0 = C_closed(t, k, way)
        T[:, :, h] = ((C/c0-1)/(1-way*(1-X)*c0 if way > 0 else 1)).T
    return T


def high():
    T = np.zeros((N_HIGH, N_HIGH, 2))
    K, S = np.meshgrid(np.linspace(KL**.5, 1, N_HIGH)**2,
                       np.maximum(np.linspace(0, EX, N_HIGH), 1e-5), indexing='ij')
    for h, way in enumerate((1, -1)):
        T[:, :, h] = ((PI-root_v(T_half(K, way)/S**3, K, way))/S).T
    return T


def mu_fit(Y):
    """Least-squares polynomials in 1/m through the rows of Y (one per MS)."""
    return np.linalg.lstsq(np.vander(1/MS, DEG+1, increasing=True), Y, rcond=None)[0]


def minimum():
    k = np.linspace(KL**.5, 1, N_MIN)**2
    T = np.zeros((N_MIN, DEG+1, 2, 2))
    for h, way in enumerate((1, -1)):
        r = [t_min(k, way, m) for m in MS]
        T[:, :, 0, h] = mu_fit(np.array([np.cbrt(t/m) for (_, t), m in zip(r, MS)])).T
        T[:, :, 1, h] = mu_fit(np.array([v for v, _ in r])).T
    return T


def mrev():
    T = np.zeros((N_SIG, DEG+1, N_K, 4))
    K, U = np.meshgrid(np.linspace(KL**.5, 1, N_K)**2,
                       np.minimum(np.linspace(S0**.5, 1, N_SIG), 1-1e-5), indexing='ij')
    sig = U*U
    r = 1-sig*sig
    for w, way in enumerate((1, -1)):
        for h in (0, 1):
            Y = []
            for m in MS:
                vs, tm = t_min(K, way, m)
                span = vs if h == 0 else PI-vs
                yp = np.where((way > 0) == (h == 0), K*K, 2-K*K)              # y at the pole
                D = np.cbrt((m+h)*PI/m/S2)*np.sqrt(yp)/np.cbrt(tm/m)
                d = r/(1+sig)*span/(1-sig+sig*sig*span/(2*D))
                Y.append((branch(tm/r**3, K, way, m, span, h)/d).ravel())
            T[:, :, :, 2*w+h] = np.transpose(mu_fit(np.array(Y)).reshape(DEG+1, N_K, N_SIG), (2, 0, 1))
    return T


def F_polys():
    """F and its derivatives in G, interpolated at Chebyshev points (60 digits)."""
    mp.mp.dps = 60
    ga = mp.mpf('2.4')                  # chosen for the smallest errors at these degrees

    def Fd(G, n):
        c = 2/(3*mp.sqrt(2))
        for i in range(n):
            c *= mp.mpf((3+i)*(1+i))/(mp.mpf(5)/2+i)/2
        return c*mp.re(mp.hyp2f1(3+n, 1+n, mp.mpf(5)/2+n, G/2))
    lo, hi = [G/(ga-G) for G in (mp.mpf('-0.62'), mp.mpf('1.02'))]
    F0 = Fd(mp.mpf(0), 0)
    out = [('st_ga', ga), ('st_f00', F0)]
    for n, d in ((0, 15), (1, 14), (2, 11)):
        ps = [(lo+hi)/2+(hi-lo)/2*mp.cos(mp.pi*(j+mp.mpf(1)/2)/(d+1)) for j in range(d+1)]
        A, y = mp.matrix(d+1, d+1), mp.matrix(d+1, 1)
        for i, p in enumerate(ps):
            y[i] = (Fd(ga*p/(1+p), n)-F0)/p if n == 0 else Fd(ga*p/(1+p), n)
            for j in range(d+1):
                A[i, j] = p**j
        out.append(('st_f%d' % n, list(mp.lu_solve(A, y))))
    return out


# ---- 2. Transfers that end almost where they started ----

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


# ---- Output ----

def table(f, name, T):
    """A real32 array and its DATA statements, 8 columns each (few lines per
    statement: any compiler's limits), 9 digits per value. Single precision
    rounds by 6e-8, far below every starter's error."""
    f.write('   real(real32),protected::%s(%s)\n' % (name, ','.join(map(str, T.shape))))
    subs = [c[::-1] for c in np.ndindex(*T.shape[1:][::-1])]
    for q in range(0, len(subs), 8):
        part = subs[q:q+8]
        f.write('   data '+','.join('%s(:,%s)' % (name, ','.join(str(i+1) for i in c)) for c in part)+'/ &\n      ')
        v = ['%.8e' % x for c in part for x in T[(slice(None),)+c]]
        f.write(', &\n      '.join(','.join(v[j:j+10]) for j in range(0, len(v), 10))+'/\n')


def write(f):
    f.write('   ! Generated by tools/gen_starters.py (documented there); do not edit.\n\n')
    f.write('   ! ---- 1. Main tables (solve_case, solve_block) ----\n\n')
    f.write('   integer,parameter::st_nlow=%d,st_nhigh=%d,st_nmin=%d,st_nsig=%d,st_nk=%d\n' % (N_LOW, N_HIGH, N_MIN, N_SIG, N_K))
    f.write('   real(dp),parameter::st_ex=%.17g_dp,st_qk0=%.17g_dp,st_qs0=%.17g_dp\n' % (EX, KL**.5, S0**.5))
    f.write('   ! F and its derivatives in G = 1-C, polynomials in G/(st_ga-G):\n')
    for name, v in F_polys():
        num = lambda x: mp.nstr(x, 20)+'_dp'
        if isinstance(v, list):
            f.write('   real(dp),parameter::%s(0:%d)=[ &\n      ' % (name, len(v)-1))
            f.write(', &\n      '.join(','.join(map(num, v[i:i+4])) for i in range(0, len(v), 4))+']\n')
        else:
            f.write('   real(dp),parameter::%s=%s\n' % (name, num(v)))
    for name, note, make in (('st_low', 'Zero revolutions before v = pi/2, the parabola and hyperbolas:', low),
                             ('st_high', 'Zero revolutions after v = pi/2:', high),
                             ('st_min', 'Multiple revolutions, the minimum time and its place:', minimum),
                             ('st_mrev', 'Multiple revolutions, the root on each branch:', mrev)):
        f.write('   ! %s\n' % note)
        table(f, name, make())
    LB = long_body(); BA, BB, BC = body_tables()
    num = lambda x: '%.17e_dp' % x
    f.write('\n   ! ---- 2. Transfers that end almost where they started (nearly_closed) ----\n\n')
    f.write('   ! Zero revolutions, long way, d = pi-v from T/|b|**1.5 = th, u = (th-1/3)/(pi/4-1/3):\n')
    f.write('   ! v**2/u = sum bb(k,1)*(4u-1)**k on [0,1/2], d/(1-u) = sum bb(k,2)*(4u-3)**k on [1/2,1].\n')
    f.write('   integer,parameter::bb_n=%d\n' % LB.shape[0])
    f.write('   real(dp),protected::bb(bb_n,2)=reshape([ &\n      ')
    f.write(', &\n      '.join(','.join(map(num, c)) for c in LB.T)+'],[bb_n,2])\n')
    f.write('   ! Multiple revolutions, inverses of the body limit (mu = 1/M short way, -1/M long way):\n')
    f.write('   ! bt_a(:,:,1) = x/xq, bt_a(:,:,2) = (x-x_b)/(xq-x_b) for x <= pi/2; bt_b = cos(x/2)/c0 beyond.\n')
    f.write('   integer,parameter::bt_na=%d,bt_nm=%d\n' % (BT_NA, BT_NM))
    f.write('   real(dp),parameter::bt_db(5)=[ &\n      '+','.join(map(num, BC))+']\n')
    table(f, 'bt_a', np.float32(BA))
    table(f, 'bt_b', np.float32(BB))


# ---- Check ----

NUMBER = re.compile(r'(?<![\w.])[-+]?\d+\.\d+(?:e[-+]?\d+)?')


def check(path):
    """Compare the file with newly generated tables; returns the differences.
    Rounding differs between systems, by up to 3e-8 in the tables. The
    least-squares coefficients bb differ more (4e-4), but not the polynomials:
    those are compared by value, whose error as a starter is 2e-5."""
    f = io.StringIO(); write(f)
    parts = [re.split(r'(protected::bb\(.*?\]\))', t, flags=re.S) for t in (open(path).read(), f.getvalue())]
    if any(len(p) != 3 for p in parts):
        return ['the array bb is missing']
    out = []
    for p, q in zip(*parts):
        if NUMBER.sub('#', p) != NUMBER.sub('#', q):
            return ['text or number of values']
        x, y = [np.array(NUMBER.findall(t), float) for t in (p, q)]
        if 'protected::bb(' in p:
            z = np.linspace(-1, 1, 201)
            x, y = [np.polynomial.polynomial.polyval(z, c.reshape(2, -1).T).ravel() for c in (x, y)]
            out += ['bb: value %.9g, generated %.9g' % c for c in zip(x, y) if not abs(c[0]-c[1]) <= 1e-4*abs(c[1])]
        else:
            out += ['%.9g, generated %.9g' % c for c in zip(x, y) if not abs(c[0]-c[1]) <= 1e-7*max(1, abs(c[1]))]
    return out


if __name__ == '__main__':
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'src', 'excali_starters.inc')
    if sys.argv[1:] == ['--check']:
        bad = check(path)
        if bad:
            sys.exit('src/excali_starters.inc is not what tools/gen_starters.py writes (%d differences):\n  ' % len(bad)
                     + '\n  '.join(bad[:10]))
        print('src/excali_starters.inc matches tools/gen_starters.py')
    else:
        with open(sys.argv[1] if len(sys.argv) > 1 else path, 'w') as f:
            write(f)
