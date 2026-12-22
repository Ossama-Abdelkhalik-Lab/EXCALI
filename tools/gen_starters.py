"""Generate the tables of EXCALI's main method (src/excali_starters.inc).

usage: python3 tools/gen_starters.py [OUT]     (numpy, mpmath)

The block (src/excali_solve_block.inc) works in units of R = r1+r2: b = +-(1-k**2)
(+ short way), k**2 = chord**2/(R*(R+sqrt2*A)), y = 1-b*cos(v), and
T = sqrt(y)*(y*F+b/sqrt2) = t. Its starters are cubic interpolations of
(all grids uniform, real32):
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
"""
import sys
import mpmath as mp
import numpy as np

S2 = np.sqrt(2)
PI = np.pi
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


def write(out):
    lit = lambda x: ('%.8e' % x)
    with open(out, 'w') as f:
        f.write('   ! Generated by tools/gen_starters.py (documented there); do not edit.\n')
        f.write('   integer,parameter::st_nlow=%d,st_nhigh=%d,st_nmin=%d,st_nsig=%d,st_nk=%d\n' % (N_LOW, N_HIGH, N_MIN, N_SIG, N_K))
        f.write('   real(dp),parameter::st_ex=%.17g_dp,st_qk0=%.17g_dp,st_qs0=%.17g_dp\n' % (EX, KL**.5, S0**.5))
        for name, v in F_polys():
            num = lambda x: mp.nstr(x, 20)+'_dp'
            if isinstance(v, list):
                f.write('   real(dp),parameter::%s(0:%d)=[ &\n      ' % (name, len(v)-1))
                f.write(', &\n      '.join(','.join(map(num, v[i:i+4])) for i in range(0, len(v), 4))+']\n')
            else:
                f.write('   real(dp),parameter::%s=%s\n' % (name, num(v)))
        for name, T in (('st_low', low()), ('st_high', high()), ('st_min', minimum()), ('st_mrev', mrev())):
            f.write('   real(real32),protected::%s(%s)\n' % (name, ','.join(map(str, T.shape))))
            subs = [c[::-1] for c in np.ndindex(*T.shape[1:][::-1])]
            for q in range(0, len(subs), 8):              # few lines per statement: any compiler's limits
                part = subs[q:q+8]
                f.write('   data '+','.join('%s(:,%s)' % (name, ','.join(str(i+1) for i in c)) for c in part)+'/ &\n      ')
                v = [lit(x) for c in part for x in T[(slice(None),)+c]]
                f.write(', &\n      '.join(','.join(v[j:j+10]) for j in range(0, len(v), 10))+'/\n')


if __name__ == '__main__':
    write(sys.argv[1] if len(sys.argv) > 1 else 'src/excali_starters.inc')
