"""Certified lower bound of  log per(A)/per(J) - (what is enough)  for all doubly stochastic A of one order n, 81 <= n <= 99 (statement and proof: part 11).

    python check.py 90                  one order
    python check.py 81 99               the orders 81 to 99
    python check.py 81 99 1/3           part 1 of 3 of the cells of each of these orders (the parts can run side by side)
    python check.py controls            damaged lists that must be refused

Tables (public): limits.txt of near/ and far/, requirement_81_99.json of enough/, and the constants M_k of enough/small_H.py.

Arithmetic: doubles. In the functions of d (the squared length of a column) the result of every operation is moved by 2^-50 of its size in the
safe direction (up, dn). In the functions of t (section 11.6, where t is called u) the operations are not moved one by one. There all products are below
50, a count of the operations gives an error below 5e-14, and MARGIN = 1e-12 is subtracted from every value. Corners and the cover use fractions.
"""
import sys, os, json, math, time
from fractions import Fraction as Q
import numpy as np
from numba import njit
HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = os.environ.get('LW_TABLES', os.path.join(HERE, '..'))
E = 2.0 ** -50
MARGIN = 1e-12
GOAL, TOL = 1e-5, 1e-5                       # when the search stops; no influence on the truth of a bound
@njit(cache=True)
def up(x): return x + abs(x) * E + 1e-300
@njit(cache=True)
def dn(x): return x - abs(x) * E - 1e-300

# ---------------------------------------------------------------- tables, and what is enough (section 11.7)
def table(*p): return {int(z.split()[0]): float(z.split()[1]) for z in open(os.path.join(TABLES, *p)) if z.strip() and z[0] != '#'}
V1, H1 = table('near', 'limits.txt'), table('far', 'limits.txt')
_r = json.load(open(os.path.join(TABLES, 'enough', 'requirement_81_99.json'))); NEED = {int(k): (_r['cells'], x) for k, x in _r['R'].items()}
def rho(y):
    """h(y)/y^2, h(y) = y+(1-y)log(1-y)"""
    y = np.asarray(y, float); z = np.where(np.abs(y) < .02, .5, np.minimum(y, 1 - 1e-16)); s = 0.
    for k in range(13, 1, -1): s = s * y + 1 / (k * (k - 1))
    return np.where(np.abs(y) < .02, s, np.where(y >= 1, 1., (z + (1 - z) * np.log1p(-z)) / z ** 2))
def rho_inverse(q, lo):
    a = np.full(np.shape(q), lo); b = np.ones(np.shape(q))
    for _ in range(50): m = (a + b) / 2; t = rho(m) < q; a = np.where(t, m, a); b = np.where(t, b, m)
    return np.where(q < 1, b, 1.) + 1e-12
_mk = {}
def tail(n, v):
    """T_5(v) = 2 sum_{k>=5} M_k (v/4)^(k/2), with the constants M_k of small_H.py"""
    if n not in _mk:
        for q in ('enough', 'near', 'far'): sys.path.insert(0, os.path.join(TABLES, q))
        from small_H import DBf
        d = DBf(n); _mk[n] = d.lm, d.k
    lm, k = _mk[n]; return 2 * float(np.exp(lm + k / 2 * math.log(v / 4)).sum()) * (1 + 1e-10)
def enough_near(n, v1, v2, h1, h2, N=300):
    """Lemma 11.11: log(1+F) is enough for all A with v in [v1,v2] and H in [h1,h2]. The range of r sqrt(w) is cut into N pieces [ya,yb]"""
    r = n / (n - 1); t = 1 / (n - 1); e = 1e-11; y = np.r_[0., np.linspace(t, min(1., r * math.sqrt(v2)), N)]; ya, yb = y[:-1], y[1:]
    wa, wb = (ya / r) ** 2, np.minimum((yb / r) ** 2, v2); s = np.maximum(v2 - wa, 0.)
    left = h2 / r - wa * rho(ya) * (1 - e); mass = v1 - wb; low = float(rho(-t)) * (1 - e); mean = np.where(mass > 1e-9, left / np.where(mass > 1e-9, mass, 1.), 2.)
    possible = (rho(yb) * (1 + e) >= h1 / (r * v2)) & (left > 0) & (mean >= low); z = np.maximum(np.minimum(yb, rho_inverse(np.clip(mean, low, 2.), -t)), 0.)
    k = np.maximum(0., 2 * np.sqrt(wb * s) - 3 * wa); a4 = n ** 3 / ((n - 1) * (n - 2) * (n - 3))
    F = r * v2 / 4 + n / (6 * (n - 2)) * (wb * yb + s * z) + a4 / 8 * (v2 * v2 / 8 + (wb ** 2 + s ** 2 + k * k / 4) / 4)
    return math.log1p((F[possible].max() if possible.any() else 0.) + tail(n, v2)) * (1 + 1e-10) + 1e-12
_nl = {}
def enough_line(n, v1, v2, h1, h2, kap):
    """a with a + kap H >= what is enough, for all H in [h1, min(h2,H_1(n))] that occur for v > V_1(n)"""
    h1 = max(h1, V1[n] / 2); h2 = min(h2, H1[n]); seen = h1; a = -9.
    if h2 <= h1: return a
    key = (n, v1, v2, h1, h2)
    if key not in _nl:
        o = []; C, R = NEED[n]
        for x, y, r in zip(C, C[1:], R):
            if y <= h1 or x >= h2: continue
            if r is None or x > seen: raise ValueError('need is not known on [%g,%g]' % (h1, h2))
            seen = y; X, Y = max(x, h1), min(y, h2); g = [X + (Y - X) * i / 4 for i in range(4)] + [Y]; at = lambda H: r[0] + (H - x) / (y - x) * (r[1] - r[0])
            for p, q in zip(g, g[1:]): o.append((p, q, at(p), at(q), enough_near(n, v1, v2, p * (1 - 1e-15), q * (1 + 1e-15))))
        if seen < h2: raise ValueError('need is not known up to H_1')
        _nl.clear(); _nl[key] = o
    return max(min(max(f - kap * p, g - kap * q), u - kap * p) for p, q, f, g, u in _nl[key]) + 1e-9

# ---------------------------------------------------------------- the lines of part 10
@njit(cache=True)
def psi_low(l, F):
    """psi_l(F) = -log(1+x) - l log(1-x/l), x = l/(l+1) sqrt F, rounded down"""
    x = max(dn(dn(l / (l + 1)) * dn(math.sqrt(max(F, 0.)))), 0.)
    return max(dn(dn(l * dn(-math.log1p(-max(dn(x / l), 0.)))) - up(math.log1p(x))), 0.)
@njit(cache=True)
def R_low(d1, d2, l, lam, w):
    """R_l(d;lam,w) of (10.14) from below, for all d in [d1,d2], l >= 3"""
    A = 1 / l; q = dn(dn(1 - up(A)) * dn(1 - up(2 * A))); D = up(up(up(1 + up(A)) * d2) / q); B = up(up(up(up(4 * up(A)) + up(2 * up(up(A * A) * up(A)))) * up(1 - d1)) / q)
    K = up(up(1 + D) + B); L = up(up(up(up(1 + D) * w) * w) + up(B * w)); T = up(up(2 * up(1 - w)) * d2)
    f = max(dn(d1 - up(up(1 - d1) / l)), 0.); c = min(max(T / (K - L), f), 1.); pc = psi_low(l, c); o = np.inf          # K F on [f,c], L F + T on [c,1]
    if c > f or c >= 1: o = min(o, dn(psi_low(l, f) - up(lam * up(K * f))), dn(pc - up(lam * up(K * c))))
    if c < 1: o = min(o, dn(pc - up(lam * up(up(L * c) + T))), dn(psi_low(l, 1.) - up(lam * up(L + T))))
    return o

# ---------------------------------------------------------------- the new lines (Proposition 11.5 and section 11.6)
@njit(cache=True)
def psi_hat(l, F):
    """psi_l; for l = 2 the tangent from F = 9/16 on (slope 8/27)"""
    if l < 2.5 and F > .5625: return dn(psi_low(l, .5625) + dn(dn(F - .5625) * dn(8 / 27)))
    return psi_low(l, F)
@njit(cache=True)
def excess(x, z): return up(x - dn(math.sqrt(dn(x * z))))            # x - sqrt(z x), rises for x >= z/4
@njit(cache=True)
def G_up(d1, d2, heavy, n, ds, v2, some, e1, e2):
    """Lemma 11.6: sum_{c != h} (a_h'a_c)^2 from above, for all columns h with squared length in [d1,d2]; some: there are heavy columns"""
    i0, i1 = dn(1 / n), up(1 / n); de = dn(ds - i1); zd = dn(ds); u = up(1 - d1); r0 = excess(ds, i0); r = up(r0 / de) * (1 + 1e-13); G = up(d2 * up(up(1 + v2) - d1))
    q1 = up(up(1 - dn(math.sqrt(zd))) / dn(1 - ds)); q2 = up(up(up(1 - dn(math.sqrt(i0))) - dn(r0 * (1 - 1e-13))) / dn(1 - ds)) + 1e-14
    if not heavy:
        if some:
            a = min(excess(up(ds + e2), zd), up(q1 * e2)) + 1e-15; b = c = -1.
            for e in (e1, e2): s = up(r * up(up(v2 - e) - de)); b = max(b, s + excess(up(ds + e), i0)); c = max(c, s + r0 + up(q2 * e))
            b = min(b, c)
        else: a = 0.; b = up(r * v2)
        b = up(b - max(0., dn(d1 - up(math.sqrt(up(d1 * i1))))))
    else:
        dl = max(0., dn(d1 - ds)); y = max(0., up(e2 - dl)); a = min(excess(up(ds + y), zd), up(q1 * y)) + 1e-15; b = c = -1.; e3 = max(e2, dl)
        for e in (min(max(e1, dl), e3), e3): y = max(0., up(e - dl)); g = up(v2 - e) - dn(2 * de); s = up(r * up(g)) if g >= 0 else 0.; b = max(b, s + excess(up(ds + y), i0)); c = max(c, s + r0 + up(q2 * y))
        b = min(b, c)
    return min(G, up(up(up(math.sqrt(up(d2 * ds))) * u) + up(d2 * a)), up(up(up(math.sqrt(up(d2 * i1))) * u) + up(d2 * max(0., b)))) + 1e-15
@njit(cache=True)
def V_up(l, n, d2, G):
    """V_l of (11.6) from above"""
    w = dn(dn(1 - d2) / up(n - 1)); return max(0., up(up(up(n - 1 - l) / dn(l * (n - 2))) * up(up(G / dn(n - 1)) - dn(w * w))))
TAU = np.array([0., .5, 1., 1.5, 2., 3., 4., 6., 8., 12., 16., 24.])
NODES = 3000
@njit(cache=True)
def S_low(W, I, J, d1, d2, l, n, lam, w, pair, Vm, tol):
    """(tau, lower bound of S_l + tau V_l for all d in [d1,d2]). W: nodes t, F1, F2 and the five values of Lemma 11.8 at t. tau and the slope p are chosen here"""
    e1, e2 = up(1 - d1), up(1 - d2); al = max(0., up(up(1 / l) - dn(1 / (n - 1)))); be = up(1 / (n - 1)); md = max(0., up(up(up(n * d2) - 1) / dn(n - 1))); m = 1e-13
    if pair == 0: A = 1 / l; q = dn(dn(1 - up(A)) * dn(1 - up(2 * A))); D = up(up(up(1 + up(A)) * d2) / q); K1 = up(up(up(up(up(4 * up(A)) + up(2 * up(up(A * A) * up(A)))) / q) * e1) * l); b0 = up(K1 * al)
    else: D = 0.; K1 = 0.; b0 = up(up(l + 1) / dn(l - 1))
    g = up(2 * up(1 - w)); K0 = up(up(1 + D) + b0) + m; L0 = up(up(up(up(1 + D) * w) * w) + up(b0 * w)) + m; L1 = up(K1 * w); T0 = up(g * md) + m; T1 = up(g * e2); C0 = up(md + up(e2 * al)) + m; C1 = up(2 * e2)
    f = max(0., dn(d1 - up(up(1 - d1) / l))); pf = psi_hat(l, f); ep = dn(1 - d2); q0 = dn(ep * ep)
    def node(k, t):
        K, L, T, C = K0 + K1 * t, L0 + L1 * t, T0 + T1 * t, C0 + C1 * t; F1 = min(1., max(f, T / (K - L)))
        if F1 > f and K * F1 > C: F1 = min(1., max(f, C / K)); F2 = F1
        else: F2 = min(1., max(F1, (C - T) / L))
        p1 = psi_hat(l, F1); p2 = p1 if F2 == F1 else psi_hat(l, F2)
        W[k, 0] = t; W[k, 1] = F1; W[k, 2] = F2; W[k, 3] = pf - lam * K * f; W[k, 4] = p1 - lam * K * F1; W[k, 5] = p1 - lam * (L * F1 + T); W[k, 6] = p2 - lam * (L * F2 + T); W[k, 7] = p2 - lam * C
    def bound(i, j, tau, p):
        """Phi(t)-p t from below for t between the nodes i and j, on one side of 0 (Lemma 11.8)"""
        t1, A1, A2 = W[i, 0], W[i, 1], W[i, 2]; t2, B1, B2 = W[j, 0], W[j, 1], W[j, 2]; h = (t2 - t1) / 4 * (1 + 1e-12); x = tau * q0; tc = (t1 + t2) / 2; k = lam * (ep if t1 >= 0 else e1) - p + 2 * x * tc; o = np.inf
        w1 = A1 > f or B1 > f; w2 = A2 > A1 or B2 > B1; w3 = A2 < 1 or B2 < 1 or not (w1 or w2); s1 = max(0., A1 - B1) * h * lam; s2 = max(0., A2 - B2) * h * lam
        for r in (i, j):
            y = np.inf
            if w1: y = min(y, W[r, 3], W[r, 4] - K1 * s1)
            if w2: y = min(y, W[r, 5] - L1 * s1, W[r, 6] - L1 * s2)
            if w3: y = min(y, W[r, 7])
            o = min(o, y + k * W[r, 0])
        return o - x * tc * tc - MARGIN
    # choice of tau and p: values at single points only, nothing here has to be exact
    node(0, 0.); y0 = bound(0, 0, 0., 0.)
    if l >= n - 1.5: return 0., y0, 1                                 # the range of t is [0,beta] and 0 is an end of it
    for i in range(12): node(1 + i, -((1 - i / 12) ** 2) * al)
    for j in range(6): node(13 + j, (j + 1) / 6 * be)
    Y = np.empty(100)
    for i in range(1, 19): Y[i] = bound(i, i, 0., 0.)
    best = -np.inf; tau = 0.; ia = ib = 0
    for x in TAU:
        z = np.inf; xa = xb = 0
        for i in range(1, 13):
            ta = W[i, 0]; ya = Y[i] + x * q0 * ta * ta
            for j in range(13, 19):
                tb = W[j, 0]; u = (ya * tb - (Y[j] + x * q0 * tb * tb) * ta) / (tb - ta)
                if u < z: z = u; xa = i; xb = j
        z = min(z, y0) - x * Vm
        if z > best + 1e-9: best = z; tau = x; ia = xa; ib = xb
    for i in range(1, 19): Y[i] += tau * q0 * W[i, 0] ** 2
    k = 19; h1 = al / 6; h2 = be / 6; z = np.inf
    for _ in range(2):                                                # better touching points
        a0, b0_ = W[ia, 0], W[ib, 0]; k0 = k
        for i in range(5): node(k, min(-1e-9 * al, max(-al, a0 + h1 * (i - 2) / 2))); Y[k] = bound(k, k, tau, 0.); k += 1
        for j in range(5): node(k, max(1e-9 * be, min(be, b0_ + h2 * (j - 2) / 2))); Y[k] = bound(k, k, tau, 0.); k += 1
        z = np.inf
        for i in range(k0, k0 + 5):
            for j in range(k0 + 5, k0 + 10):
                u = (Y[i] * W[j, 0] - Y[j] * W[i, 0]) / (W[j, 0] - W[i, 0])
                if u < z: z = u; ia = i; ib = j
        h1 /= 2.5; h2 /= 2.5
    if z <= y0: p = (Y[ib] - Y[ia]) / (W[ib, 0] - W[ia, 0])
    else:
        lo = -np.inf; hp = np.inf
        for i in range(1, k):
            if W[i, 0] < 0: lo = max(lo, (y0 - Y[i]) / -W[i, 0])
            else: hp = min(hp, (Y[i] - y0) / W[i, 0])
        p = (lo + hp) / 2
    p = min(50., max(-50., p))                                        # any p is allowed; so |p t| < 50
    # the bound: min over the whole range of t, cut into intervals; an interval is halved until its bound is good enough
    hi = min(z, y0); out = np.inf; s = 0; k0 = k
    for i in range(7): node(k, -al * (1 - i / 6)); k += 1
    for j in range(3): node(k, be if j == 2 else be * (j + 1) / 3); k += 1
    for i in range(k0, k - 1): I[s] = i; J[s] = i + 1; s += 1
    while s:
        s -= 1; i, j = I[s], J[s]; y = bound(i, j, tau, p); t1, t2 = W[i, 0], W[j, 0]
        if y >= hi - tol or y >= out or t2 - t1 < 1e-9 * al or k >= NODES: out = min(out, y); continue
        node(k, (t1 + t2) / 2); hi = min(hi, bound(k, k, tau, p)); I[s] = i; J[s] = k; I[s + 1] = k; J[s + 1] = j; s += 2; k += 1
    return tau, out, k
@njit(cache=True)
def sums(D1, D2, heavy, A, B, n, ds, v2, some, e1, e2, tolS, loss):
    """for each interval [D1,D2]: sum over the levels of weight * line, from below. A: level, lam, w, weight (old lines). B: level, lam, w, pair, weight (new lines)"""
    o = np.zeros(len(D1)); W = np.empty((NODES + 2, 8)); I = np.empty(NODES + 20, np.int64); J = np.empty(NODES + 20, np.int64)
    for i in range(len(D1)):
        d1, d2 = D1[i], D2[i]; s = a = 0.
        for r in range(len(A)): y = A[r, 3] * R_low(d1, d2, A[r, 0], A[r, 1], A[r, 2]); s += y; a += abs(y)
        if len(B):
            dm = (d1 + d2) / 2; G = G_up(d1, d2, heavy, n, ds, v2, some, e1, e2); Gm = G_up(dm, dm, heavy, n, ds, v2, some, e1, e2)
            for r in range(len(B)):
                l = B[r, 0]; tau, S, _ = S_low(W, I, J, d1, d2, l, n, B[r, 1], B[r, 2], B[r, 3], V_up(l, n, dm, Gm), tolS / l)
                y = B[r, 4] * dn(S - up(tau * V_up(l, n, d2, G))) - loss * B[r, 4]; s += y; a += abs(y)
        o[i] = dn(s - (len(A) + len(B) + 5) * 2. ** -51 * a)
    return o

# ---------------------------------------------------------------- entropy of one column (Lemma 10.10)
upv = lambda x: x + np.abs(x) * E + 1e-300
dnv = lambda x: x - np.abs(x) * E - 1e-300
def phi(x, side):
    r = upv if side > 0 else dnv; s = dnv if side > 0 else upv; z = np.minimum(x, 1 - 1e-16); return np.where(x >= 1, r(np.ones_like(x)), r(x - s(s(1 - z) * s(-np.log1p(-z)))))
def n_phi(n): t = (n - 1) * -math.log1p(-1 / n); return 1 - t - 1e-14, 1 - t + 1e-14
def h_max(d, n):
    a = upv(upv(1 / n) + upv(np.sqrt(upv(upv(1 - dnv(1 / n)) * np.maximum(upv(d - dnv(1 / n)), 0.))))); b = upv(upv(1 - np.minimum(a, 1.)) / (n - 1)); return np.where(a >= 1, upv(1 - n_phi(n)[0]), upv(upv(phi(a, 1) + upv((n - 1) * phi(b, 1))) - n_phi(n)[0]))
def h_min(d, n): return np.maximum(dnv(dnv(phi(d, -1) / d) - n_phi(n)[1]), 0.)

# ---------------------------------------------------------------- one cell (section 11.8)
def rows(old, new, buckets, top):
    """lines per group of levels -> arrays (level, lam, w, weight) and (level, lam, w, pair, weight); the weights of a group are made to sum to at most 1"""
    a, b = [], []
    for i in range(len(old)):                                      # the last group given runs up to the top level
        first = buckets[i]; last = min(top, buckets[i + 1] - 1 if i + 1 < len(old) else top); s = sum(z[-1] for z in old[i]) + (sum(z[-1] for z in new[i]) if new else 0)
        for l in range(first, last + 1):
            a += [(l, *z[:-1], z[-1] / s * (1 - 1e-12)) for z in old[i] if z[0] > 0 and z[-1] > 0]; b += [(l, *z[:-1], z[-1] / s * (1 - 1e-12)) for z in (new[i] if new else []) if z[-1] > 0]
    a, b = np.array(a, float).reshape(-1, 4), np.array(b, float).reshape(-1, 5)
    if (a[:, 0] < 3).any() or (a[:, 1] < 0).any() or (a[:, 1] > 1).any() or (a[:, 2] < 0).any() or (a[:, 2] >= 1).any() or (a[:, 3] < 0).any(): raise ValueError('a line of part 10 is not allowed')
    if (b[:, 0] < 2).any() or (b[:, 1] < 0).any() or (b[:, 1] > 1).any() or (b[:, 2] < .5).any() or (b[:, 2] >= 1).any() or (b[:, 4] < 0).any() or ((b[:, 3] == 0) & (b[:, 0] < 3)).any() or not np.isin(b[:, 3], (0, 1)).all(): raise ValueError('a new line is not allowed')
    return a, b
def grid(a, b, parts):
    """[a,b] cut into intervals, narrower near a"""
    x = .9 * a; e = x + (a - x) * ((b - x) / (a - x)) ** np.linspace(0, 1, parts + 1); e[0] = a; e[-1] = b; return e[:-1], e[1:]
def lowest(D, y, f, best):
    """smallest value of f at the midpoints of the intervals with the lowest bounds; it only says where to go on"""
    k = np.argsort(y)[:3]; c = (D[0][k] + D[1][k]) / 2; return min(best, float(f(c, c).min()))
def split(D, y, f, aim):
    """halve the intervals whose bound is below aim"""
    d1, d2 = D; k = (y < aim) & (d2 - d1 > 1e-6 * d1)
    if not k.any(): return D, y, 0
    c = (d1[k] + d2[k]) / 2; e1, e2 = np.r_[d1[k], c], np.r_[c, d2[k]]; return (np.r_[d1[~k], e1], np.r_[d2[~k], e2]), np.r_[y[~k], f(e1, e2)], len(e1)
def room(n, R, z, buckets, loss=0.):
    """a lower bound of (11.13) for all matrices of order n in the cell z of the region R, and the number of intervals of d; None if no matrix is in the cell.
    The intervals of d are halved until the bound is above GOAL; so it is a true bound, but not the best one"""
    (v1, v2), (h1, h2), c = R['v'], R['H'], R['c']; m1, m2 = z['m']; s1, s2 = map(Q, z['share']); pi, kap = z['pi'], z['kappa']; ds = c / n
    if m2:
        m2 = min(m2, int(Q(v2) * n / (Q(c) - 1))); s1 = max(s1, Q(m1) * (Q(c) - 1) / (n * Q(v2)))
        if m2 < m1 or s1 >= s2: return None, 0
    if not (0 <= pi <= 1 and kap >= 0 and n - m2 >= 5 and ds < 1 and (m2 or pi == 1) and (m1 or not m2)): raise ValueError('bad cell')
    A0, B0 = rows(z['first0'], z['new0'], buckets, n - 1) if pi > 0 else rows([], [], [], 0); A1 = rows(z['firstI'], None, buckets, n - m2 - 1)[0] if pi < 1 else np.zeros((0, 4)); r1 = 1 - pi; b0, bI = z['beta_light'], z['beta_heavy']
    if (A1[:, 2] < .5).any(): raise ValueError('w >= 1/2 is needed')
    de = Q(c) / n - Q(1, n); e1 = float(max(Q(0), s1 * Q(v1) - m2 * de)) * (1 - 1e-15) if m2 else 0.; e2 = float(s2 * Q(v2) - m1 * de) * (1 + 1e-15) if m2 else 0.
    none = np.zeros((0, 5)); lines = lambda A, B, d1, d2, heavy: sums(d1, d2, heavy, A, B, float(n), ds * (1 + 1e-15), v2, m2 > 0, e1, e2, TOL, loss)
    slope = lambda b, d1, d2: upv(b * (d2 if b >= 0 else d1))
    def type0(d1, d2, heavy):
        if pi == 0: return 0 * d1
        g = lines(A0, B0, d1, d2, heavy); return dnv(dnv(np.where(g >= 0, dn(pi), up(pi)) * g) / n)
    def light(d1, d2):
        """(11.11) without a_0"""
        y = type0(d1, d2, False)
        if pi < 1: g = lines(A1, none, d1, d2, False); y = dnv(y + dnv(dnv(np.where(g >= 0, dn(r1), up(r1)) * g) / np.where(g >= 0, n - m1, n - m2)))
        return dnv(dnv(y - upv(kap * h_max(d2, n))) - slope(b0, d1, d2))
    def heavy(d1, d2):
        """(11.12) without a_1"""
        q = dn(dn(r1) - kap); return dnv(dnv(type0(d1, d2, True) + (dnv(q * h_min(d1, n)) if q >= 0 else dnv(q * h_max(d2, n)))) - slope(bI, d1, d2))
    a = Q(enough_line(n, v1, v2, h1, h2, kap)); p = Q(pi); lg = lambda j: j * math.log1p(-1 / (j + 1)); Em = Q(math.fsum(lg(n - k) - lg(n - 1) for k in range(1, m2 + 1)) + 1e-10) if m2 else Q(0)
    S0 = sum((Q(r[1]) * Q(r[-1]) for r in A0.tolist() + B0.tolist()), Q(0)); S1 = sum((Q(r[1]) * Q(r[-1]) for r in A1.tolist()), Q(0)) / (n - m1 - 1); I1 = sum((Q(r[1]) * Q(r[-1]) / int(r[0]) for r in A1.tolist()), Q(0)); corners = []
    if S1 > I1: raise ValueError('sign of the cross term')
    for v in {Q(v1), Q(v2)}:
        for s in {s1, s2}:
            for m in {m1, m2}: S = s * v + Q(m, n); q = Q(0) if not m2 else Q(m2, n) if z['q'] == 0 else (m - S) / (n - m2); corners.append((p * S0 * v / (n - 1) + (1 - p) * (-Em + S1 * (v - S + q) - q * I1) + Q(b0) * (1 + v - S) + Q(bI) * S - a, n - m, m))
    D0 = grid(1 / n * (1 - 1e-15), ds * (1 + 1e-15), 24); y0 = light(*D0); tests = 24; y1 = np.zeros(1)
    if m2: D1 = grid(ds * (1 - 1e-15), 1., 20); y1 = heavy(*D1); tests += 20
    value = lambda a0, a1: float(min(x + k * Q(float(a0)) + m * Q(float(a1)) for x, k, m in corners)) - 1e-12; g0 = g1 = np.inf
    while True:
        r = value(y0.min(), y1.min())
        if r > GOAL or tests > 40000: return r, tests
        g0 = lowest(D0, y0, light, g0); g1 = lowest(D1, y1, heavy, g1) if m2 else 0.; spare = value(g0, g1) - GOAL      # g0, g1: about the best that is possible
        if spare <= 0: return r, tests
        D0, y0, k = split(D0, y0, light, g0 - (.55 if m2 else .9) * spare / n); j = 0
        if m2: D1, y1, j = split(D1, y1, heavy, g1 - .35 * spare / m2)
        tests += k + j
        if k + j == 0: return r, tests

# ---------------------------------------------------------------- the cover
def region_gap(n, R):
    c = Q(R['c']); v1, v2 = map(Q, R['v']); C = [(z['m'], z['share']) for z in R['cells']]
    if not any(list(M) == [0, 0] for M, _ in C): return 'm = 0'
    for m in range(1, int(v2 * n / (c - 1)) + 1):
        lo = Q(m) * (c - 1) / (n * v2); hi = min(Q(1), Q(m) * (1 - Q(1, n)) / v1)
        for s in sorted(s for M, s in C if M[0] <= m <= M[1]):
            if Q(s[0]) <= lo: lo = max(lo, Q(s[1]))
        if lo < hi: return 'm = %d, share from %.4f to %.4f' % (m, lo, hi)
def cover_gap(n, P):
    """a place of the open zone V_1 < v < 2 H_1, max(v,V_1)/2 <= H < H_1 that no region contains; exact"""
    lo, hi = Q(V1[n]), Q(H1[n]); X = sorted({lo, 2 * hi} | {Q(x) for R in P['regions'] for x in R['v'] if lo < Q(x) < 2 * hi})
    for a, b in zip(X, X[1:]):
        h = a / 2
        for x, y in sorted((Q(R['H'][0]), Q(R['H'][1])) for R in P['regions'] if Q(R['v'][0]) <= a and b <= Q(R['v'][1])):
            if x <= h: h = max(h, y)
        if h < hi: return 'v from %.3f to %.3f, H from %.3f' % (a, b, h)
    for R in P['regions']:
        g = region_gap(n, R)
        if g: return 'v %s, H %s, %s' % (R['v'], R['H'], g)
def load(n): return json.load(open(os.path.join(HERE, 'parameters', 'order_%d.json' % n)))
def order(n, i=1, k=1, P=None, loss=0.):
    """part i of k of the cells of the order n, and the whole cover"""
    t = time.time(); P = P or load(n); Z = [(R, z) for R in P['regions'] for z in R['cells']][i - 1::k]; low = np.inf; where = ''; tests = bad = 0
    for R, z in Z:
        y, x = room(n, R, z, P['buckets'], loss); tests += x
        if y is None: continue
        bad += not y > 0
        if y < low: low = y; where = 'v %s, H %s, m %s, share %s' % (R['v'], R['H'], z['m'], z['share'])
    gap = cover_gap(n, P); ok = gap is None and not bad
    print('order %d, part %d of %d: %s, %d cells, smallest bound %.6f, %d intervals, cover %s, %.0f s' % (n, i, k, 'CERTIFIED' if ok else 'REFUSED (%d cells not positive, the first bad one or the worst: %s)' % (bad, where) if bad else 'REFUSED', len(Z), low, tests, gap or 'complete', time.time() - t), flush=True)
    return ok, len(Z)
def controls():
    n = 90; r = []
    print('0. the list as it is, every 40th cell: must be certified'); good = order(n, 1, 40)[0]
    print('1. one cell is left out: must be refused'); P = load(n); k = max(range(len(P['regions'])), key=lambda i: len(P['regions'][i]['cells'])); del P['regions'][k]['cells'][3]; r.append(order(n, 1, 40, P)[0])
    print('2. one region is left out: must be refused'); P = load(n); del P['regions'][len(P['regions']) // 2]; r.append(order(n, 1, 40, P)[0])
    print('3. the list of order 90 for order 82: must be refused'); r.append(order(82, 1, 10, load(n))[0])
    print('4. every new line is made smaller by .001: must be refused'); r.append(order(n, 1, 10, loss=.001)[0])
    print('5. a new line with w below 1/2: must be refused'); P = load(n); z = [z for R in P['regions'] for z in R['cells'] if z['pi'] == 1][0]; z['new0'][-1][0][1] = .49
    try: r.append(order(n, 1, 1, P)[0])
    except ValueError as x: print('REFUSED:', x); r.append(False)
    print('controls as expected:', good and not any(r)); return good and not any(r)
if __name__ == '__main__':
    a = sys.argv[1:]
    if not a: sys.exit(__doc__)
    if a[0] == 'controls': sys.exit(0 if controls() else 1)
    else:
        i, k = map(int, a.pop().split('/')) if '/' in a[-1] else (1, 1); x = [order(n, i, k) for n in range(int(a[0]), int(a[-1]) + 1)]
        print('part %d of %d: %d orders, %d cells, all certified: %s' % (i, k, len(x), sum(y[1] for y in x), all(y[0] for y in x))); sys.exit(0 if all(y[0] for y in x) else 1)
