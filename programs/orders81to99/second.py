"""Second program for part 11: a certified lower bound of  log per(A)/per(J) - (what is enough)  for all doubly stochastic A of one order n, 81 <= n <= 99.

    python second.py 90                 one order
    python second.py 81 99              the orders 81 to 99
    python second.py 81 99 1/3          part 1 of 3 of the cells of each of these orders (the parts can run side by side)
    python second.py controls           damaged lists that must be refused

It was written from the statements and proofs of part 11, not from the code of check.py. Both programs read the same parameters and the same tables.
What is different from check.py:

* The range of u (called t here) is not halved. It is cut at the points where another term of the minimum M' becomes the smallest one. On each piece
  the straight lines F_1, F_2 of Lemma 11.8 are used, and the quadratic chi (1-d'')^2 u^2 is kept, so the minimum over a piece has a closed form.
* 13 values of chi are tried for each level and each interval of d. The slope p is the one of the common tangent at u = 0.
* For q both upper bounds of (10.17) are tried, and heavy columns are looked at only up to their largest possible squared length.
* What is enough for a known v (Lemma 11.11) is computed for 6 parts of the interval of v and 4 parts of each piece of H.
* An interval of d is halved if its bound lies more than a tolerance below the smallest value at a midpoint. The midpoints never enter the result.

Arithmetic: doubles, not rounded step by step. A line uses at most 300 operations with numbers below 50, so its rounding error is below 2e-11.
MARGIN = 1e-10 is subtracted for every level and every line, and 1e-9 for every cell. We assume that log1p, exp and sqrt of the machine have a relative
error below 1e-14. A cell is accepted only if its bound is above 1e-4, or if it is still positive when the search ends. Corners and the cover use fractions."""
import sys, os, json, math, time
from fractions import Fraction as Q
import numpy as np
from numba import njit
HERE = os.path.dirname(os.path.abspath(__file__)); PUB = os.environ.get('LW_TABLES', os.path.join(HERE, '..'))
MARGIN = 1e-10                      # per level and line, for the rounding of doubles (see above)

# ------------------------------------------------------------------ one level, one line
@njit(cache=True)
def psi(F, l, two):
    """psi^_l(F); for l = 2 beyond 9/16 its tangent there"""
    add = 0.
    if two and F > .5625: add = (8. / 27.) * (F - .5625); F = .5625
    x = l * math.sqrt(F) / (l + 1.); return -math.log1p(x) - l * math.log1p(-x / l) + add

@njit(cache=True)
def pair(l, kind):
    """D = a d, B = b W"""
    if kind == 1: return 0., 0., (l + 1.) / (l - 1.)
    A = 1. / l; z = (1 - A) * (1 - 2 * A); return (1 + A) / z, (4 * A + 2 * A ** 3) / z, 0.

@njit(cache=True)
def old_line(d1, d2, l, lam, w):
    """lower bound of R_l(d;lam,w) for all d in [d1,d2] (l >= 3, or lam = 0)"""
    f = max(0., d1 - (1 - d1) / l)
    if lam == 0.: return psi(f, l, l == 2)
    a, b, _ = pair(l, 0); D = a * d2; B = b * (1 - d1); K = 1 + D + B; L = (1 + D) * w * w + B * w; T = 2 * (1 - w) * d2
    F = min(1., max(f, T / (K - L))); m = 1e9                                  # K'F on [f,F], L'F+T' on [F,1]
    if F > f: m = min(m, psi(f, l, False) - lam * K * f, psi(F, l, False) - lam * K * F)
    if F < 1 or F <= f: m = min(m, psi(F, l, False) - lam * (L * F + T), psi(1., l, False) - lam * (L + T))
    return m

@njit(cache=True)
def new_line(n, d1, d2, l, lam, w, kind, Vb, X, U0, U1):
    """lower bound of S_l(d;lam,w,tau) for all d in [d1,d2], best tau of a short list; Vb >= V_l(d).
    X, U0, U1: work arrays (points t, lower values at the two ends of each piece)"""
    two = l == 2; al = 1. / l - 1. / (n - 1.); be = 1. / (n - 1.); f = max(0., d1 - (1 - d1) / l)
    a, b, B0 = pair(l, kind); D = a * d2; b *= (1 - d1) * l                     # B' = B0 + b (t+al)
    k0 = 1 + D + B0 + b * al; k1 = b; l0 = (1 + D) * w * w + (B0 + b * al) * w; l1 = b * w
    md = (n * d2 - 1.) / (n - 1.); t0 = 2 * (1 - w) * md; t1 = 2 * (1 - w) * (1 - d2); c0 = md + (1 - d2) * al; c1 = 2 * (1 - d2)
    # points: uniform ones, 0, and the places where the kind of the minimum changes
    N = 8 + int(40. / l); m = 0
    for i in range(N + 1): X[m] = -al + (al + be) * i / N; m += 1
    X[m] = 0.; m += 1; X[0] = -al; X[N] = be
    P = ((t0 - (k0 - l0) * f, t1 - (k1 - l1) * f), (c0 - k0 * f, c1 - k1 * f), (t0 - k0 + l0, t1 - k1 + l1), (c0 - t0 - l0, c1 - t1 - l1), (c0 - k0, c1 - k1), (c0 - t0 - l0 * f, c1 - t1 - l1 * f))
    for p, q in P:
        if q != 0.:
            x = -p / q
            if -al < x < be: X[m] = x; m += 1
    # T K = (K-L) C
    qa = t1 * k1 - (k1 - l1) * c1; qb = t0 * k1 + t1 * k0 - (k0 - l0) * c1 - (k1 - l1) * c0; qc = t0 * k0 - (k0 - l0) * c0
    if abs(qa) > 1e-14:
        di = qb * qb - 4 * qa * qc
        if di > 0:
            r = -.5 * (qb + math.copysign(math.sqrt(di), qb))
            for x in (r / qa, qc / r if r != 0. else 9.):
                if -al < x < be: X[m] = x; m += 1
    elif qb != 0.:
        x = -qc / qb
        if -al < x < be: X[m] = x; m += 1
    for i in range(1, m):                                                      # insertion sort
        x = X[i]; j = i - 1
        while j >= 0 and X[j] > x: X[j + 1] = X[j]; j -= 1
        X[j + 1] = x
    pf = psi(f, l, two); p1 = psi(1., l, two)
    for i in range(m - 1):
        ta = X[i]; tb = X[i + 1]
        tm = .5 * (ta + tb); K = k0 + k1 * tm; L = l0 + l1 * tm; T = t0 + t1 * tm; C = c0 + c1 * tm; A = T * K <= (K - L) * C
        Ka = k0 + k1 * ta; La = l0 + l1 * ta; Ta = t0 + t1 * ta; Ca = c0 + c1 * ta; Kb = k0 + k1 * tb; Lb = l0 + l1 * tb; Tb = t0 + t1 * tb; Cb = c0 + c1 * tb
        if A: F1a = Ta / (Ka - La); F2a = (Ca - Ta) / La; F1b = Tb / (Kb - Lb); F2b = (Cb - Tb) / Lb
        else: F1a = Ca / Ka; F2a = F1a; F1b = Cb / Kb; F2b = F1b
        F1a = min(1., max(f, F1a)); F2a = min(1., max(F1a, F2a)); F1b = min(1., max(f, F1b)); F2b = min(1., max(F1b, F2b))
        # selection: K'F on [f,F1(t)], L'F+T' on [F1(t),F2(t)], C' on [F2(t),1]; F1, F2 affine in t on the piece
        g1a = psi(F1a, l, two); g2a = psi(F2a, l, two); g1b = psi(F1b, l, two); g2b = psi(F2b, l, two); ua = 1e9; ub = 1e9
        dK = max(0., Kb - Ka); dL = max(0., Lb - La); e1 = max(0., F1a - F1b); e2 = max(0., F2a - F2b)
        if F1a > f or F1b > f:
            ua = min(ua, pf - lam * Ka * f, g1a - lam * Ka * F1a - .25 * lam * dK * e1); ub = min(ub, pf - lam * Kb * f, g1b - lam * Kb * F1b - .25 * lam * dK * e1)
        if (F2a > F1a or F2b > F1b) or (F2a >= 1. and F2b >= 1. and F1a <= f and F1b <= f):
            ua = min(ua, g1a - lam * (La * F1a + Ta) - .25 * lam * dL * e1, g2a - lam * (La * F2a + Ta) - .25 * lam * dL * e2)
            ub = min(ub, g1b - lam * (Lb * F1b + Tb) - .25 * lam * dL * e1, g2b - lam * (Lb * F2b + Tb) - .25 * lam * dL * e2)
        if F2a < 1. or F2b < 1.: ua = min(ua, g2a - lam * Ca); ub = min(ub, g2b - lam * Cb)
        ea = lam * ta * ((1 - d2) if ta >= 0 else (1 - d1)); eb = lam * tb * ((1 - d2) if tb >= 0 else (1 - d1)); U0[i] = ua + ea; U1[i] = ub + eb
    best = -1e9; q = (1 - d2) ** 2
    for tau in (0., .3, .6, 1., 1.5, 2.2, 3.2, 4.5, 6.5, 9., 13., 20., 35.):
        if tau > 0. and l == n - 1: break
        s = tau * q
        # slope p: supporting line at 0 of the points (t, value): from the best pair t_i <= 0 <= t_j
        i0 = 0; j0 = m - 1; val = 1e9; p = 0.
        for rep in range(4):
            v0 = 1e18
            for j in range(m):
                if X[j] > 0.:
                    y = min(U0[j] if j < m - 1 else 1e9, U1[j - 1] if j > 0 else 1e9) + s * X[j] ** 2; yi = min(U0[i0], U1[i0 - 1] if i0 > 0 else 1e9) + s * X[i0] ** 2
                    z = (y - yi) / (X[j] - X[i0])
                    if z < v0: v0 = z; j0 = j
            v0 = -1e18
            for i in range(m - 1):
                if X[i] <= 0.:
                    y = min(U0[i], U1[i - 1] if i > 0 else 1e9) + s * X[i] ** 2; yj = min(U0[j0] if j0 < m - 1 else 1e9, U1[j0 - 1]) + s * X[j0] ** 2
                    z = (yj - y) / (X[j0] - X[i])
                    if z > v0: v0 = z; i0 = i
            p = v0
        if abs(p) > 1e4: continue                                              # keeps the rounding error of p t below 1e-11
        lo = 1e18
        for i in range(m - 1):
            ta = X[i]; tb = X[i + 1]
            if tb <= ta: lo = min(lo, min(U0[i], U1[i]) + s * ta * ta - p * ta); continue
            ba = U0[i] - p * ta; g = (U1[i] - p * tb - ba) / (tb - ta)                 # chord ba + g (t-ta), plus s t^2
            z = min(ba + s * ta * ta, U1[i] - p * tb + s * tb * tb)
            if s > 0.:
                ts = -g / (2 * s)
                if ta < ts < tb: z = min(z, ba + g * (ts - ta) + s * ts * ts)
            lo = min(lo, z)
        best = max(best, lo - tau * Vb)
    return best

@njit(cache=True)
def hmax_up(d, n):
    a = 1. / n + math.sqrt(max(0., (1 - 1. / n) * (d - 1. / n))); a = min(1., a)
    b = (1 - a) / (n - 1.); return phi(a) + (n - 1.) * phi(b) - n * phi(1. / n)
@njit(cache=True)
def phi(x): return 1. if x >= 1. else x + (1 - x) * math.log1p(-x)
@njit(cache=True)
def hmin_dn(d, n): return phi(d) / d - n * phi(1. / n)

@njit(cache=True)
def G_up(n, d1, d2, heavy, ds, v2, e1, e2, some):
    """upper bound of sum_{c != h} (a_h'a_c)^2 for all columns h with norm in [d1,d2]; ds = d*; e1 <= excess of the heavy norms <= e2; some = there are heavy columns"""
    u = 1. / n; de = ds - u; o = d2 * (1 + v2 - d1)
    k1 = math.sqrt(d2 * ds) * (1 - d1); k2 = math.sqrt(d2 * u) * (1 - d1); ru = lambda x: x - math.sqrt(u * x); rs = lambda x: x - math.sqrt(ds * x); r = ru(ds) / de
    cu = (ru(1.) - ru(ds)) / (1 - ds); cs = rs(1.) / (1 - ds)
    if not heavy:
        if not some: return min(o, k1, k2 + d2 * max(0., r * v2 - ru(d1)))
        g1 = k1 + d2 * min(rs(ds + e2), e2 * cs)
        x = max(r * (v2 - e1 - de) + ru(ds + e1), r * (v2 - e2 - de) + ru(ds + e2)); y = max(r * (v2 - e1 - de) + ru(ds) + e1 * cu, r * (v2 - e2 - de) + ru(ds) + e2 * cu)
        return min(o, g1, k2 + d2 * max(0., min(x, y) - ru(d1)))
    f = d1 - ds; e1 = min(e2, max(e1, f)); g1 = k1 + d2 * min(rs(ds + e2 - f), (e2 - f) * cs)
    x = max(r * (v2 - e1 - 2 * de) + ru(ds + e1 - f), r * (v2 - e2 - 2 * de) + ru(ds + e2 - f)); y = max(r * (v2 - e1 - 2 * de) + ru(ds) + (e1 - f) * cu, r * (v2 - e2 - 2 * de) + ru(ds) + (e2 - f) * cu)
    return min(o, g1, k2 + d2 * max(0., min(x, y)))

@njit(cache=True)
def column(n, d1, d2, heavy, ds, v2, e1, e2, some, L0, L1, c0, c1, kap, b, ent, loss, X, U0, U1):
    """lower bound, for all d in [d1,d2], of c0 sum(lines 0) + c1 sum(lines 1) + (entropy) - b d. Rows of L0: level, lam, w, kind (-1 old), weight"""
    G = G_up(n, d1, d2, heavy, ds, v2, e1, e2, some) * (1 + 1e-12); s = 0.
    for r in range(len(L0)):
        l, lam, w, kind, wt = L0[r]
        if kind < 0: y = old_line(d1, d2, l, lam * loss, w)
        else:
            V = (n - 1 - l) / (l * (n - 2.)) * max(0., G / (n - 1.) - ((1 - d2) / (n - 1.)) ** 2) * (1 + 1e-12)
            y = new_line(n, d1, d2, int(l), lam * loss, w, int(kind), V, X, U0, U1)
        s += c0 * wt * (y - MARGIN)
    for r in range(len(L1)):
        l, lam, w, kind, wt = L1[r]; s += c1 * wt * (old_line(d1, d2, l, lam * loss, w) - MARGIN)
    if not heavy: s -= kap * hmax_up(d2, n)
    else: s += ent * (hmin_dn(d1, n) if ent >= 0 else hmax_up(min(1., d2), n))
    return s - max(b * d1, b * d2)

@njit(cache=True)
def columns(D, n, heavy, ds, v2, e1, e2, some, L0, L1, c0, c1, kap, b, ent, loss):
    X = np.empty(100); U0 = np.empty(100); U1 = np.empty(100); o = np.empty(len(D))
    for i in range(len(D)): o[i] = column(n, D[i, 0], D[i, 1], heavy, ds, v2, e1, e2, some, L0, L1, c0, c1, kap, b, ent, loss, X, U0, U1)
    return o

# ------------------------------------------------------------------ need
def table(*p): return {int(z.split()[0]): float(z.split()[1]) for z in open(os.path.join(PUB, *p)) if z.strip() and z[0] != '#'}
V1, H1 = table('near', 'limits.txt'), table('far', 'limits.txt')
def rho(y):
    y = np.asarray(y, float); s = np.zeros_like(y)
    for k in range(16, 1, -1): s = s * y + 1. / (k * (k - 1))
    z = np.where(np.abs(y) < .03, .5, np.minimum(y, 1 - 1e-16)); return np.where(np.abs(y) < .03, s, np.where(y >= 1, 1., (z + (1 - z) * np.log1p(-z)) / z ** 2))
ZG = np.linspace(-.05, 1., 210001); RG = np.maximum.accumulate(rho(ZG))
_mk = {}; _tail = {}
def tail(n, v):
    if (n, v) not in _tail: _tail[n, v] = tail0(n, v)
    return _tail[n, v]
def tail0(n, v):
    if n not in _mk:
        for q in ('enough', 'near', 'far'): sys.path.insert(0, os.path.join(PUB, q))
        from small_H import lmk
        _mk[n] = np.asarray(lmk(n)), np.arange(5, n + 1)
    m, k = _mk[n]; return 2 * float(np.exp(m + k / 2. * math.log(v / 4)).sum()) * (1 + 1e-9)
_near = {}
CUT = 6
def near(n, *a):
    if (n, CUT) + a not in _near: _near[(n, CUT) + a] = near0(n, *a, cut=CUT)
    return _near[(n, CUT) + a]
def near0(n, v1, v2, h1, h2, cut=6, N=400):
    """log(1+F) >= what is enough (Lemma 11.11) for all A with v in [v1,v2], H in [h1,h2]; v is cut too"""
    r = n / (n - 1.); u = 1. / (n - 1.); out = 0.; h2 = min(h2, 9.)
    a3 = n / (6. * (n - 2)); a4 = n ** 3 / ((n - 1.) * (n - 2) * (n - 3)); R0 = float(rho(np.array([-u]))[0]) - 1e-12
    for i in range(cut):
        a, b = v1 + (v2 - v1) * i / cut, v1 + (v2 - v1) * (i + 1) / cut
        y = np.r_[0., u * (1 + 1e-15), np.linspace(u, min(1., r * math.sqrt(b)), N)[1:]]; ya, yb = y[:-1], y[1:] * (1 + 1e-15); wa, wb = (ya / r) ** 2 * (1 - 1e-14), np.minimum((yb / r) ** 2 * (1 + 1e-14), b)
        rest = h2 / r * (1 + 1e-13) - wa * np.where(ya > 0, rho(ya) - 1e-12, 0.); left = a - wb           # (v-w) rho(z') <= rest, v-w >= left
        ok = (rho(yb) + 1e-12 >= h1 / (r * b)) & (rest > 0) & (left * R0 <= rest * (1 + 1e-12))
        # z' <= largest z with rho(z) <= rest/left: the next point of a fixed table above it (rho rises)
        frac = np.where(left > 1e-9, rest / np.maximum(left, 1e-9), 2.); hi = ZG[np.minimum(np.searchsorted(RG, frac + 1e-12, side='right'), len(ZG) - 1)]
        z = np.maximum(0., np.minimum(yb, np.where(frac < 1, hi, 1.) + 1e-10)); s = b - wa; k = np.maximum(0., 2 * np.sqrt(wb * np.maximum(s, 0.)) - 3 * wa)
        F = r * b / 4 + a3 * (wb * yb + s * z) + a4 / 8 * (b * b / 8 + (wb ** 2 + s ** 2 + k * k / 4) / 4) + tail(n, b)
        if ok.any(): out = max(out, float(F[ok].max()))
    return math.log1p(out) + 1e-11
def offset(n, V, h1, h2, kap, NEED, cut=4, extra=0.):
    """a with a + kap H >= what is enough, for all A with v in V, v > V_1, H in [h1,h2], H < H_1 (so H >= v/2 > V_1/2)"""
    CE, row = NEED; lo = max(h1, V[0] / 2 * (1 - 1e-15), V1[n] / 2 * (1 - 1e-15)); hi = min(h2, H1[n]); a = -9.
    if hi <= lo: return None
    seen = lo
    for x, y, r in zip(CE, CE[1:], row):
        if y <= lo or x >= hi: continue
        assert r is not None and x <= seen, 'gap in the need table'
        seen = y; X, Y = max(x, lo), min(y, hi); g = lambda H: r[0] + (r[1] - r[0]) * (H - x) / (y - x) + 1e-11
        for i in range(cut):
            p, q = X + (Y - X) * i / cut, X + (Y - X) * (i + 1) / cut; t = max(g(p) - kap * p, g(q) - kap * q); f = near(n, V[0] * (1 - 1e-15), V[1] * (1 + 1e-15), p * (1 - 1e-15), q * (1 + 1e-15)) - kap * p
            a = max(a, min(t, f) + extra)
    assert seen >= hi, 'need table too short'
    return a + 1e-11

# ------------------------------------------------------------------ one cell
fr = lambda x: Q(repr(x)) if isinstance(x, float) else Q(x)
def lines(P, S, br, top, n):
    """rows level, lam, w, kind, weight (weights of a level sum to 1); exact sums of lam and lam/l"""
    o = []; La = Q(0); In = Q(0); nb = len(br) - 1
    for b in range(max(len(P), len(S))):
        A = [(fr(q[0]), fr(q[1]), -1, fr(q[-1])) for q in (P[b] if b < len(P) else [])] + [(fr(q[0]), fr(q[1]), int(q[2]), fr(q[-1])) for q in (S[b] if b < len(S) else [])]
        assert all(q[0] >= 0 and q[3] >= 0 for q in A) and A; W = sum(q[3] for q in A); assert W > 0
        for l in range(br[b], min(br[b + 1] - 1, top) + 1):
            for lam, w, kind, wt in A:
                assert 0 <= w < 1 and (kind in (0, 1) or kind == -1) and (l >= 3 or lam == 0 or kind == 1); assert kind < 0 or Q(1, 2) <= w
                wt = wt / W
                if wt == 0: continue
                La += lam * wt; In += lam * wt / l; o.append((l, float(lam), float(w), kind, float(wt)))
    return np.array(o, float).reshape(-1, 5), La, In
def E_up(n, m):
    g = lambda j: -j * math.log1p(1. / j); return sum(g(n - k) - g(n - 1) for k in range(1, m + 1)) + 1e-11
def cell(n, z, br, NEED, loss=1., more=0., goal=1e-4):
    """returns (lower bound of (11.13) over the cell, number of intervals); stops as soon as the bound is > goal. loss, more: only for the controls"""
    v1, v2 = map(fr, z['v']); m1, m2 = z['m']; s1, s2 = map(fr, z['share']); c = fr(z['c']); pi, kap, bO, bI = (fr(z[k]) for k in ('pi', 'kappa', 'beta_light', 'beta_heavy'))
    assert 0 <= pi <= 1 and kap >= 0 and c > 1 and br[0] == 2 and br[-1] == n and all(x < y for x, y in zip(br, br[1:])); assert m2 > 0 or (m1 == 0 and pi == 1)
    ds = c / n; de = ds - Q(1, n); un = Q(1, n)
    L0, La0, _ = lines(z['first0'], z['new0'], br, n - 1, n) if pi > 0 else (np.zeros((0, 5)), Q(0), Q(0))
    if pi < 1:
        assert m2 <= n - 5; assert all(q[1] >= .5 for m in z['firstI'] for q in m)
        L1, La1, In1 = lines(z['firstI'], [], br, n - m2 - 1, n)
    else: L1, La1, In1 = np.zeros((0, 5)), Q(0), Q(0)
    a = offset(n, (float(v1), float(v2)), *z['H'], float(kap), NEED, extra=more)
    if a is None: return 9., 0
    a = Q(a); E = Q(E_up(n, m2)) if m2 else Q(0); e1 = max(Q(0), s1 * v1 - m2 * de); e2 = s2 * v2 - m1 * de
    if m2 and e2 < 0: return 9., 0                                              # no matrix
    c0 = float(pi) / n; dl = float(ds)
    K = dict(n=n, ds=dl, v2=float(v2), e1=float(e1), e2=float(e2), some=m2 > 0, L0=L0, L1=L1, c0=c0, kap=float(kap), ent=float(1 - pi - kap), loss=loss)
    T1 = lambda D: columns(D, heavy=False, b=float(bO), c1=0. if m2 == 0 else float(1 - pi) / (n - m1), **K)   # corrected below by the sign of the sum
    T2 = lambda D: columns(D, heavy=True, b=float(bI), c1=0., **K)
    def T1s(D):
        y = T1(D)
        if m2 > m1 and pi < 1:                                                    # 1/N at the other end
            K2 = dict(K); y = np.minimum(y, columns(D, heavy=False, b=float(bO), c1=float(1 - pi) / (n - m2), **K2))
        return y
    brk = [1. / (l + 1) for l in range(2, n)]
    def start(x, y, N): return np.unique(np.r_[np.geomspace(x, y, N + 1), [t for t in brk if x < t < y]])
    g = start(1. / n, dl, 24); g[0] = min(g[0], 1. / n); g[-1] = max(g[-1], dl); DO = np.c_[g[:-1], g[1:]]; FO = T1s(DO)
    if m2:
        top = min(1., float(ds + e2) * (1 + 1e-14))
        g = start(dl, max(top, dl * (1 + 1e-9)), 24); g[0] = min(g[0], dl); g[-1] = max(g[-1], top); DI = np.c_[g[:-1], g[1:]]; FI = T2(DI)
    else: DI = np.zeros((0, 2)); FI = np.zeros(0)
    P = []                                                                        # corners: (constant, factor of aO, factor of aI)
    for qt in ((0, 1) if m2 else (0,)):
        for v in (v1, v2):
            for m in {m1, m2}:
                for s in {s1, s2}:
                    S = s * v + Q(m, n); q = Q(0) if not m2 else (Q(m2, n) if qt == 0 else (m - S) / (n - m2)); x = pi * La0 * v / (n - 1) - a + bO * (1 + v - S) + bI * S
                    if pi < 1:
                        assert La1 / (n - m1 - 1) <= In1; x += (1 - pi) * (-E + La1 * (v - S + q) / (n - m1 - 1) - q * In1)
                    P.append((qt, float(x), n - m, m))
    mid = lambda D: np.c_[.5 * (D[:, 0] + D[:, 1]), .5 * (D[:, 0] + D[:, 1])]
    CO = T1s(mid(DO)); CI = T2(mid(DI)) if m2 else np.zeros(0); cnt = len(DO) + len(DI); step = .03
    def rooms(aO, aI): return max(min(x + no * aO + mi * aI for t, x, no, mi in P if t == qt) for qt in ((0, 1) if m2 else (0,))) - 1e-9
    def split(D, F, C, fun, tol):
        """halve every interval whose lower bound is more than tol below the smallest value found at a midpoint"""
        c = .5 * (D[:, 0] + D[:, 1]); k = (F < C.min() - tol) & (c > D[:, 0]) & (c < D[:, 1])
        if not k.any(): return D, F, C, 0
        N = np.r_[np.c_[D[k, 0], c[k]], np.c_[c[k], D[k, 1]]]; return np.r_[D[~k], N], np.r_[F[~k], fun(N)], np.r_[C[~k], fun(mid(N))], len(N)
    while True:
        room = rooms(float(FO.min()), float(FI.min()) if m2 else 0.)
        if room > goal: return room, cnt
        if rooms(float(CO.min()), float(CI.min()) if m2 else 0.) <= min(goal, 0.): return room, cnt   # hopeless: already the values at points are too small
        DO, FO, CO, x1 = split(DO, FO, CO, T1s, step / n); x2 = 0
        if m2: DI, FI, CI, x2 = split(DI, FI, CI, T2, step / m2)
        cnt += x1 + x2
        if x1 + x2 == 0:
            step /= 2.5
            if step < 2e-5: return room, cnt
        if cnt > 60000: return room, cnt

# ------------------------------------------------------------------ cover
def cover(n, R):
    """every (v,H,m,sigma) that a matrix with v > V_1, H < H_1 can have lies in a cell"""
    V0 = fr(V1[n]); h1 = fr(H1[n]); bad = []
    # rectangles of (v,H): v in (V0, 2 h1), v/2 <= H < h1
    vs = sorted({V0, 2 * h1} | {fr(x) for r in R for x in r['v'] if V0 < fr(x) < 2 * h1})
    for a, b in zip(vs, vs[1:]):
        x = a / 2
        for lo, hi in sorted((fr(r['H'][0]), fr(r['H'][1])) for r in R if fr(r['v'][0]) <= a and fr(r['v'][1]) >= b):
            if lo <= x: x = max(x, hi)
        if x < h1: bad.append(('H', float(a), float(b), float(x)))
    for r in R:
        v1, v2 = map(fr, r['v']); c = {fr(z['c']) for z in r['cells']}
        for z in r['cells']:
            if [fr(x) for x in z['v']] != [v1, v2] or [fr(x) for x in z['H']] != [fr(x) for x in r['H']]: bad.append(('cell', z['v'], z['H']))
        if len(c) != 1: bad.append(('c',)); continue
        c = c.pop(); m = 0
        while True:                                                               # m = number of columns with d > c/n: m (c-1)/n < sigma v <= v
            if m and not (m * (c - 1) / n < v2 and m <= n): break
            if m == 0: ok = any(z['m'][0] == 0 for z in r['cells'])
            else:
                x = m * (c - 1) / (n * v2); y = min(Q(1), m * (1 - Q(1, n)) / v1)
                for lo, hi in sorted((fr(z['share'][0]), fr(z['share'][1])) for z in r['cells'] if z['m'][0] <= m <= z['m'][1]):
                    if lo <= x: x = max(x, hi)
                ok = x >= y
            if not ok: bad.append(('m', m, r['v'], r['H'], float(x) if m else 0))
            m += 1
    return bad

# ------------------------------------------------------------------ lists
NEEDS = json.load(open(os.path.join(PUB, 'enough', 'requirement_81_99.json')))
def load(n):
    """the list of the order n; every cell gets the v, H, c of its region"""
    P = json.load(open(os.path.join(HERE, 'parameters', 'order_%d.json' % n))); assert P['order'] == n
    for r in P['regions']:
        for z in r['cells']: z.update(v=r['v'], H=r['H'], c=r['c'])
    return P['regions'], P['buckets'] + [n]
def order(n, i=1, k=1, data=None, loss=1., more=0.):
    """part i of k of the cells of the order n, and the whole cover"""
    t = time.time(); R, br = data or load(n); bad = cover(n, R); Z = [z for r in R for z in r['cells']][i - 1::k]; o = [cell(n, z, br, (NEEDS['cells'], NEEDS['R'][str(n)]), loss, more) for z in Z]
    neg = sum(not x[0] > 0 for x in o); ok = not bad and not neg
    print('order %d, part %d of %d: %s, %d cells, smallest bound %.6f, %d intervals, cover %s, %.0f s' % (n, i, k, 'CERTIFIED' if ok else 'REFUSED (%d cells not positive)' % neg, len(Z), min(x[0] for x in o), sum(x[1] for x in o), 'complete' if not bad else 'NOT COMPLETE %s' % (bad[0],), time.time() - t), flush=True)
    return ok, len(Z)
def controls():
    n = 90; r = []
    print('0. the list as it is, every 40th cell: must be certified'); good = order(n, 1, 40)[0]
    print('1. one cell is left out: must be refused'); R, br = load(n); k = max(range(len(R)), key=lambda i: len(R[i]['cells'])); del R[k]['cells'][len(R[k]['cells']) // 2]; r.append(order(n, 1, 40, (R, br))[0])
    print('2. one region is left out: must be refused'); R, br = load(n); del R[len(R) // 2]; r.append(order(n, 1, 40, (R, br))[0])
    print('3. the list of order 90 for order 82: must be refused'); R, br = load(n); br = [x for x in br if x < 82] + [82]
    for z in (z for q in R for z in q['cells']):
        for key in ('first0', 'new0', 'firstI'): z[key] = z[key][:len(br) - 1]
    r.append(order(82, 1, 10, (R, br))[0])
    print('4. every lambda is 3 % larger in the lines, but not in the gain: must be refused'); r.append(order(n, 1, 10, loss=1.03)[0])
    print('5. .02 more is needed: must be refused'); r.append(order(n, 1, 10, more=.02)[0])
    def wrong(text, change):
        print(text + ': must be refused'); R, br = load(n); change([z for q in R for z in q['cells']])
        try: r.append(order(n, 1, 1, (R, br))[0])
        except AssertionError: print('REFUSED: a parameter is not allowed'); r.append(False)
    def low(Z): [z for z in Z if z['pi'] < 1][0]['firstI'][-1][0][1] = .49
    def two(Z): [z for z in Z if z['pi'] == 1][0]['new0'][0][0][2] = 0
    def neg(Z): Z[0]['kappa'] = -.1
    wrong('6. a w below 1/2 with the heavy columns first', low); wrong('7. pair 0 at the level 2', two); wrong('8. a negative kappa', neg)
    print('controls as expected:', good and not any(r)); return good and not any(r)
if __name__ == '__main__':
    a = sys.argv[1:]
    if not __debug__: sys.exit('run this program without -O: it uses assert')
    if not a: sys.exit(__doc__)
    if a[0] == 'controls': sys.exit(0 if controls() else 1)
    i, k = map(int, a.pop().split('/')) if '/' in a[-1] else (1, 1); x = [order(n, i, k) for n in range(int(a[0]), int(a[-1]) + 1)]
    print('part %d of %d: %d orders, %d cells, all certified: %s' % (i, k, len(x), sum(y[1] for y in x), all(y[0] for y in x))); sys.exit(0 if all(y[0] for y in x) else 1)
