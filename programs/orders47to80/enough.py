"""What log per(A)/per(J) must reach, for all doubly stochastic A of one order n with v in [v1,v2] and H in [h1,h2] (part 12, sections 12.4 to 12.8).
First program; check.py uses it. The statements that are used:

    joint(n, v1, v2, h2)    Proposition 12.8: the orders 3, 4 and 5 of the expansion of P_A are bounded together
    mixed(n, v1, v2, h2)    Proposition 12.13: the integral over the matching polynomial with two constants, lowered by its expansion at a small s
    near (part 11)          Lemma 11.11
    requirement_47_80.json  the table that depends on H alone (proofs/enough.md and section 4.8)

Each of the first three gives a number: if log per(A)/per(J) is at least this number, then (LW) holds for A and all 0 <= t <= 1/2.

Arithmetic: doubles, not rounded step by step. The sums have nonnegative terms, or terms of at most the size of the result. A relative margin between
1e-12 and 1e-10 is added to every sum, and 1e-8 to the logarithm of every integral, as in part 4. The boxes of b, t, v and H are closed, and every
function is taken at the worse end of each box. The numbers l, s_0, the certificate on each interval and the nodes are choices: each choice gives a true bound.
"""
import os, sys, json, math, heapq, importlib.util
from fractions import Fraction as Q
import numpy as np
from numba import njit
from mpmath import mp, mpf, log as mlog
mp.prec = 90
HERE = os.path.dirname(os.path.abspath(__file__)); TABLES = os.environ.get('LW_TABLES', os.path.join(HERE, '..'))
for _q in ('enough', 'near', 'far'): sys.path.insert(0, os.path.join(TABLES, _q))
import mu as MU
def part11(name):
    """a program of part 11 as a module"""
    if 'part11_' + name not in sys.modules:
        p = importlib.util.spec_from_file_location('part11_' + name, os.path.join(HERE, '..', 'orders81to99', name + '.py')); m = importlib.util.module_from_spec(p); sys.modules['part11_' + name] = m; p.loader.exec_module(m)
    return sys.modules['part11_' + name]
P11 = part11('check'); V1, H1, rho, rho_inverse = P11.V1, P11.H1, P11.rho, P11.rho_inverse
UP = 1 + 1e-10
Z = .1058                                                          # part 5: P_M''(1/2) >= 0 for v(M) <= Z

# ---------------------------------------------------------------- constants of one order
class Order:
    def __init__(s, n):
        from small_H import DBf
        d = DBf(n); s.n = n; s.r = n / (n - 1); s.k = d.k; s.m = d.lm                 # s.m = log M_k, k = 5..n
        assert s.k[0] == 5 and s.k[-1] == n and len(s.m) == n - 4
        s.la = np.array([k * math.log(n) + math.lgamma(n - k + 1) - math.lgamma(n + 1) for k in range(n + 1)])        # log a_k
        s.w = tuple(2. ** (1 - k) * math.exp(s.la[k]) * (1 + 1e-11) for k in (3, 4, 5))
        s.e = (.5 + sum(n ** -k / ((k + 1) * (k + 2)) for k in range(1, 40))) * (1 + 1e-15); s.ld = math.lgamma(n + 1) - n * math.log(n)
        s.low = float(rho(-1 / (n - 1))) * (1 - 1e-11); s.rp = rho(np.minimum(s.r * B, 1.))[:-1] * (1 - 1e-11); s.rm = rho(-np.minimum(s.r * B, 2. / n))[1:] * (1 - 1e-11); s.psi = {}; s.g = {}
_o = {}
def const(n):
    if n not in _o: _o[n] = Order(n)
    return _o[n]

# ---------------------------------------------------------------- the orders 3, 4 and 5 together (Proposition 12.6)
B = np.r_[0., np.geomspace(2e-4, 1., 1300)]                        # cells of |b|
T = np.r_[0., np.geomspace(2e-5, 3., 1400)]                        # cells of t
STEP = .005                                                        # the axis of v is cut at (1+STEP)^j
@njit(cache=True)
def psi_table(B, T, n, va, vb, w3, w4, w5):
    """upper bounds of psi_v(b) for v in [va,vb]; first row b in [B_i,B_i+1], second row -b in [B_i,B_i+1], b >= -1/n"""
    m = len(B) - 1; o = np.full((2, m), -np.inf); s = min(1., math.sqrt(vb)); ka = 2 * w3 / 3 + w5 * vb / 3; kb = 2 * w3 / 3 + w5 * va / 3
    for i in range(m):
        b1, b2 = B[i], B[i + 1]
        if b1 * b1 > vb: break
        for k in range(len(T) - 1):
            t1, t2 = T[k], T[k + 1]; w = vb - b1 * b1 - t1
            if w < 0: break
            q = math.sqrt(max(0., va - b2 * b2 - t2)) - (t2 / (2 * b1) if b1 > 0 else 1e9); x = -w4 / 4 * (3 * t1 + (q * q if q > 0 else 0.)); c = t2 * min(1., math.sqrt(w)) + s * (b2 * b2 + t2 / 2)
            o[0, i] = max(o[0, i], x + w5 * (c - 1.2 * b1 ** 3 - 2 * b1 * t1) + ka * b2)
            if b1 <= 1. / n: o[1, i] = max(o[1, i], x + w5 * (c + 1.2 * b2 ** 3 + 2 * b2 * t2) - kb * b1)
    return o
@njit(cache=True)
def least(P, rp, rm, h, va, vb):
    """smallest value found of l h + v max_b (psi_v(b) - l rho(r b)) for 0 <= l <= 6; every l is allowed"""
    def f(l):
        m = -1e300; q = len(rm)
        for i in range(len(rp)):
            m = max(m, P[0, i] - l * rp[i])
            if P[1, i] > -1e300: m = max(m, P[1, i] - l * rm[i])
        return l * h + (vb if m > 0 else va) * m
    a, b = 0., 6.; g = (5 ** .5 - 1) / 2; x, y = b - g * (b - a), a + g * (b - a); u, w = f(x), f(y); o = min(f(0.), u, w)
    for _ in range(26):
        if u < w: b, y, w = y, x, u; x = b - g * (b - a); u = f(x)
        else: a, x, u = x, y, w; y = a + g * (b - a); w = f(y)
        o = min(o, u, w)
    return o
def three(o, key, w, j, h):
    """w3 sigma_3 + w4 sigma_4 + w5 sigma_5 from above for all matrices with v in the interval number j and H <= h"""
    va, vb = (1 + STEP) ** j, (1 + STEP) ** (j + 1) * (1 + 1e-12)
    if (key, j) not in o.psi: o.psi[key, j] = psi_table(B, T, o.n, va * (1 - 1e-12), vb, *w)
    return 3 * w[1] / 8 * vb * vb + least(o.psi[key, j], o.rp, o.rm, h / o.r * UP, va, vb)
def first_interval(v2):
    j = math.floor(math.log(v2) / math.log1p(STEP)) + 1
    while (1 + STEP) ** j >= v2: j -= 1
    return j
def h_tilde(o, v2, h2): return max(h2, min(o.r * v2 / 2, h2 / (2 * o.low)) * UP)           # H(J+wB) <= w^2 h_tilde
def z_mean(o, v1, h2):
    """z with r S_3 <= v z (Jensen), z >= 0"""
    x = h2 / (o.r * v1) * UP; return 0. if x <= .5 else min(1., float(rho_inverse(np.array([min(x, 2.)]), 0.)[0])) * UP
def joint(n, v1, v2, h2):
    """Proposition 12.8"""
    o = const(n); j = first_interval(v2); H = h_tilde(o, v2, h2); high = lambda v, i: 2 * float(np.exp(o.m[i:] + o.k[i:] / 2 * math.log(v / 4)).sum()) * UP
    old = (o.r * v2 / 4 + n / (6 * (n - 2)) * v2 * z_mean(o, v1, h2) + 3 * o.w[1] / 8 * v2 * v2 + high(v2, 0)) * UP; best = .249 * v1
    while True:
        va, vb = (1 + STEP) ** j, (1 + STEP) ** (j + 1)
        best = max(best, (o.r * min(vb, v2) / 4 + three(o, 'half', o.w, j, H * min(1., vb / v1)) + high(vb, 1)) * max(1., math.sqrt(v2 / va)) * UP)
        if old * math.sqrt(va / v1) <= best: return math.log1p(best) + 1e-12
        j -= 1

# ---------------------------------------------------------------- the two constants (Theorem 12.9) and the integral (section 4.5)
RATIO = (.02, .035, .05, .06, .07, .08, .095, .12, .16, .25)
CERTIFICATES = ('certificate_a.json', 'certificate_b.json')
def profile(ratio):
    """on every interval between neighbouring nodes the pair (mu_2, mu_3) of one certificate, or mu of Theorem 4.1 for both: [(s1, s2, mu_2(s1), mu_2(s2), mu_3(s1), mu_3(s2))]"""
    C = [list(zip(MU.S, MU.S[1:], MU.M, MU.M[1:], MU.M, MU.M[1:]))]
    for f in CERTIFICATES: N = json.load(open(os.path.join(HERE, f)))['nodes']; s, x, y = ([Q(str(z)) for z in N[k]] for k in ('s', 'mu2', 'mu3')); C.append(list(zip(s, s[1:], x, x[1:], y, y[1:])))
    nodes = sorted({x for P in C for z in P for x in z[:2]}); ratio = Q(ratio); o = []
    for a, b in zip(nodes, nodes[1:]):
        k = []
        for P in C:
            for x, y, p, q, u, w in P:
                if x <= a and b <= y: f = lambda s, p, q: p + (q - p) * (s * s - x * x) / (y * y - x * x); k.append((f(a, p, q), f(b, p, q), f(a, u, w), f(b, u, w)))
        z = min(k, key=lambda z: z[0] + z[1] + ratio * (z[2] + z[3])); assert 0 <= z[0] <= z[1] and 0 <= z[2] <= z[3]; o.append((a, b) + z)
    assert o[0][0] == 0 and o[-1][1] == Q(22, 25); return o
_t = {}
def nodes(i, N=320, smin=.001):
    """nodes s from 1 down to smin, y = (1-s)^2/s, log s, and Lambda_2, Lambda_3 at the nodes with s <= .88"""
    if i in _t: return _t[i]
    P = profile(RATIO[i]); d = -math.log(.88) / N; s = {math.exp(-j * d) for j in range(1, int(-math.log(smin) / d) + 2)}
    s = np.array(sorted({x for x in s if abs(x - .88) > 1e-9} | {float(a) for a, *_ in P if a > 0} | {.88, 1.}, reverse=True)); s = s[np.r_[True, np.diff(s) < -1e-9]]; n1 = int(np.argmin(abs(s - .88))); assert s[n1] == .88 and all(float(p[0]) in s for p in P if p[0] > 0)
    L = lambda x: -mlog(1 - x * x); m = lambda x: mpf(x.numerator) / x.denominator; A = np.zeros((2, len(s))); acc = [mpf(0), mpf(0)]; j = len(s) - 1
    for a, b, *z in P:
        a, b = m(a), m(b); f = []
        for p, q in (z[:2], z[2:]): be = (m(q) - m(p)) / (b * b - a * a); al = m(p) - be * a * a; f.append((al + be, be))
        F = lambda x, k: acc[k] + f[k][0] * (L(x) - L(a)) - f[k][1] * (x * x - a * a)
        while j >= n1 and mpf(float(s[j])) <= b * (1 + mpf(2) ** -52):
            for k in (0, 1): A[k, j] = float(F(mpf(float(s[j])), k)) * (1 + 1e-14)
            j -= 1
        acc = [F(b, 0), F(b, 1)]
    assert j == n1 - 1; _t[i] = n1, s, np.array([float((1 - mpf(float(x))) ** 2 / mpf(float(x))) for x in s]), np.array([float(mlog(mpf(float(x)))) for x in s]), A[0], A[1]; return _t[i]
@njit(cache=True)
def line_exp(a, b):
    """integral over [0,1] of exp of the affine function from a to b"""
    m = max(a, b); d = abs(a - b); return math.exp(m) * (1 - d / 2 + d * d / 6) if d < 1e-5 else math.exp(m) * -math.expm1(-d) / d
@njit(cache=True)
def bound_c(n, q, tau, lt, y): p = 1 / (1 + y); return n * (1 - tau * y + lt + math.log1p(y) - (1 - q) * (p - math.log1p(p)))
@njit(cache=True)
def integral(n, q, ld, t, n1, S, Y, LS, LF, LU):
    """log of c_n tau int f dy from above, with the bounds (m), (c), (o) of section 4.4. LF: bound of log F_A at the nodes for (m); LU: the same, not lowered, for the end part"""
    tau = t / (1 - t); lt = math.log(t); i = n1; E = lambda i: n * (1 - tau * Y[i] - S[i] + lt - LS[i])
    while i < len(S) - 1 and (S[i] >= t * (1 - 1e-6) or E(i) + LU[i] > -45.): i += 1
    if S[i] >= .999 * t: return np.inf
    m1 = E(i) + LF[i]; c1 = bound_c(n, q, tau, lt, Y[i]); u = min(m1, c1); I = math.exp(E(i) + LU[i]) / (n * (tau - S[i] / (1 - S[i])))
    while i > 0:
        i -= 1; h = Y[i + 1] - Y[i]; s = S[i]; p = 1 / (1 + Y[i]); z = 1 / Y[i + 1]; o1 = u - n * h * (z * (1 + 2 * z) / (1 + 3 * z + (1 + q) * z * z) - tau); J = line_exp(u, o1)
        c0 = bound_c(n, q, tau, lt, Y[i]); J = min(J, line_exp(c0, c1) * math.exp(n * h * h / 8 * (p * p + (1 - q) * p ** 4 * (3 + 2 * p) / (1 + p) ** 2))); u = min(o1, c0); c1 = c0
        if i >= n1: m0 = E(i) + LF[i]; J = min(J, line_exp(m0, m1) * math.exp(n * h * h / 8 * s * s / ((1 - s) ** 3 * (1 + s)))); u = min(u, m0); m1 = m0
        I += h * J
    return math.log(n) - n - ld + math.log(tau * I)

# ---------------------------------------------------------------- the expansion at a small s_0 (Lemma 12.11) and the two bounds together (Proposition 12.13)
S0 = (.2, .25, .3, .35, .4, .45)
def weights(o, s):
    """g_0(s)..g_5(s) of (12.11) from above, log(g_k(s) M_k/a_k) for k >= 5"""
    if s not in o.g:
        n = o.n; z = s / (1 - s) ** 2; g = []
        for j in range(n + 1): L = np.array([2 * (math.lgamma(n - j + 1) - math.lgamma(l + 1) - math.lgamma(n - j - l + 1)) + math.lgamma(l + 1) + l * math.log(z / n) for l in range(n - j + 1)]); m = L.max(); g.append(n * s + 2 * n * math.log1p(-s) + j * math.log(z) + m + math.log(np.exp(L - m).sum()))
        g = np.array(g); o.g[s] = np.exp(g[:6]) * UP, g[5:] + o.m - o.la[5:] + 1e-10
    return o.g[s]
def at_small_s(n, s, v1, v2, h2):
    """nu(s): log F(s) <= nu(s) for all matrices J+wB, 0 < w <= 1, A = J+B in the cell (Proposition 12.12)"""
    o = const(n); g, lk = weights(o, s); k = o.k / 2; j = first_interval(v2); H = h_tilde(o, v2, h2); high = lambda v, i: float(np.exp(lk[i:] + k[i:] * math.log(v)).sum())
    old = (g[2] * v2 / 2 + g[3] * 2 / 3 * v2 * z_mean(o, v1, h2) + 3 / 8 * g[4] * v2 * v2 + high(v2, 0)) * UP; best = .49 * g[2] * v1
    while True:
        va, vb = (1 + STEP) ** j, (1 + STEP) ** (j + 1) * (1 + 1e-12); best = max(best, (g[2] * min(vb, v2) / 2 + three(o, s, g[3:6], j, H * min(1., vb / v1)) + high(vb, 1)) * UP)
        if old * va / v1 <= best: return math.log(g[0] + best) + 1e-10
        j -= 1
def choice(v): return (.4, .45) if v < .73 else (.35, .4) if v < .8 else (.3, .35) if v < .84 else (.25, .3) if v < .96 else (.2, .25)          # which s_0 are tried
def mixed(n, v1, v2, h2):
    """Proposition 12.13, for v1 <= v <= v2 <= 2 h2; infinite if the steps in t do not arrive"""
    o = const(n); H = (h2 + o.e) * (1 + 1e-15); ratio = 2 * H / (1 + (v1 + v2) / 2) - 1; n1, S, Y, LS, A2, A3 = nodes(min(range(len(RATIO)), key=lambda i: abs(RATIO[i] - ratio))); q = (1 + v2) / n * (1 + 1e-14)
    F = [A2 * (1 + v) / 2 * (1 + 1e-15) + A3 * (max(0., H - (1 + v) / 2) * (1 + 1e-14) + 1e-15) for v in (v1, v2)]; LU = np.maximum(*F) * (1 + 1e-14); top = max(v1, min(v2, (2 * H - 1) * (1 - 1e-13)))
    low = np.minimum(*[A2 * (1 + v) / 2 + A3 * (H - (1 + v) / 2) for v in (v1, top)]) * (1 - 1e-14) - 1e-12; delta = np.zeros(len(S))
    for s in choice((v1 + v2) / 2):
        m = int(abs(S - s).argmin()); assert S[m] == s; d = low[m] - at_small_s(n, s, v1, v2, h2)
        if d > 0: delta[:m] = np.maximum(delta[:m], d)             # only the nodes with s > s_0
    U = lambda t: integral(n, q, o.ld, t, n1, S, Y, LS, LU - delta, LU) + 1e-8
    R = 2 * math.expm1(U(.5)) * (1 + 1e-5); t = .5; end = .5 * min(1., math.sqrt(Z / v2) * (1 - 1e-12))
    for _ in range(200):
        if t <= end: return math.log1p(R) + 1e-12
        x = math.expm1(U(t)) / R * (1 + 1e-12)
        if x >= t * (1 - 1e-7) and x > end: break
        t = x
    return math.inf

# ---------------------------------------------------------------- a region of v and H (section 12.9)
_r = json.load(open(os.path.join(TABLES, 'enough', 'requirement_47_80.json'))); TABLE = {int(k): (_r['cells'], x) for k, x in _r['R'].items()}
PARTS = 6
class Region:
    """v in V, H in [h1,h2]. offset(kap): a number a with a + kap H >= what is enough for every matrix of the region with v > V_1(n) and H < H_1(n)"""
    def __init__(s, n, V, h1, h2):
        s.n = n; s.V = V; s.f = {}; s.r = n / (n - 1); lo = max(h1, V1[n] / 2, V[0] / 2) * (1 - 1e-15); hi = min(h2, H1[n]); s.p = []; seen = lo
        def add(x, y, g, parts):
            e = [x + (y - x) * i / parts for i in range(parts)] + [y]; s.p.extend((p, q, g(p), g(q)) for p, q in zip(e, e[1:]) if q > p)
        gap = lambda x, y: add(x, y, lambda H: math.inf, 2 * max(1, math.ceil((y - x) / .003)))           # the table has no value here
        if Q(hi) > max(Q(h1), Q(V1[n]) / 2, Q(V[0]) / 2):              # H > v/2 for every A except J; so otherwise there is no matrix
            C, R = TABLE[n]
            for x, y, r in zip(C, C[1:], R):
                if y <= lo or x >= hi: continue
                p, q = max(x, lo), min(y, hi)
                if p > seen: gap(seen, p)
                if r is None: gap(p, q)
                else: add(p, q, lambda H: r[0] + (H - x) / (y - x) * (r[1] - r[0]) + 1e-12, 2)
                seen = q
            if seen < hi: gap(seen, hi)
            assert s.p[0][0] == lo and s.p[-1][1] == hi and all(a[1] == b[0] for a, b in zip(s.p, s.p[1:]))
    def empty(s, a, b, y, z):
        """no matrix has v in [a,b] and H in [y,z]: r v rho(-1/(n-1)) <= H <= r v rho(min(1, r sqrt v)) for every matrix (section 12.9)"""
        return z < s.r * const(s.n).low * a * (1 - 1e-10) or y > s.r * b * float(rho(min(1., s.r * math.sqrt(b)))) * (1 + 1e-10)
    def number(s, i, every=False):
        """a number that is enough for all matrices with H in the piece i: the largest one over parts of V, for each part the smallest one of the bounds.
        every: all bounds are tried, not only those that are expected to be good. -9 if the piece contains no matrix"""
        if (i, every) not in s.f:
            y, z = s.p[i][0] * (1 - 1e-15), s.p[i][1] * (1 + 1e-15); top = 2 * z * (1 + 1e-12); e = [s.V[0] + (s.V[1] - s.V[0]) * j / PARTS for j in range(PARTS)] + [s.V[1]]; o = -9.          # v <= 2 H <= top
            for a, b in zip(e, e[1:]):
                if a >= top: continue
                a, b = a * (1 - 1e-15), min(b * (1 + 1e-15), top); f = math.inf
                if s.empty(a, b, y, z): continue
                if .3 < a and b < 1.35 and (every or y < .8 * b): f = joint(s.n, a, b, z)
                if every or .7 <= b < 2.3: f = min(f, mixed(s.n, a, b, z))
                if every or f > 8: f = min(f, P11.enough_near(s.n, a, b, y, z, 400))
                if f > 1.2 and b >= 2.3: f = min(f, mixed(s.n, a, b, z))
                o = max(o, f)
            s.f[i, every] = o
        return s.f[i, every]
    def offset(s, kap, every=False):
        """largest value over the pieces; the numbers above are computed only for the pieces that decide. None if the region contains no matrix"""
        if not s.p: return None
        L = [max(f - kap * y, g - kap * z) for y, z, f, g in s.p]; hp = [(-x, i, False) for i, x in enumerate(L)]; heapq.heapify(hp)
        while not hp[0][2]: i = hp[0][1]; heapq.heapreplace(hp, (-min(L[i], s.number(i, every) - kap * s.p[i][0]), i, True))
        return -hp[0][0] + 1e-9
