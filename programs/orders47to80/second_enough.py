"""What log per(A)/per(J) must reach, for all doubly stochastic A of order n with v1 <= v <= v2 and H <= h2 (part 12, sections 12.4 to 12.8).
Second program; second.py uses it. It was written from the statements and proofs, not from the code of enough.py.

    need_joint : the orders 3, 4 and 5 together (Proposition 12.8)
    need_far   : the integral with two constants (Theorem 12.9); with mixed=True it is lowered by the expansion at a small s (Proposition 12.13)

What is different from enough.py:

* In y both the exponent E_t and the bound (c) of section 4.4 are concave. So on a cell the tangent at its middle is used. The bound of log F_A is convex,
  so its chord is used. The exponential of an affine function is integrated exactly. (enough.py uses the chord and adds an error term.)
* The maximum over t in psi_v(b) is not taken on boxes of t. For a cell of b all other terms are taken at the worse end, and the function of t is
  concave on two pieces. There the maximum is found by bisection, and the tangent at the end gives an upper bound.
* The intervals of v' = w^2 v grow geometrically and are cut where they matter.
* On every interval between neighbouring nodes the certificate with the smaller increase at the middle of the v-interval is used.
* The table that depends on H alone is not used.

Arithmetic: doubles, not rounded step by step. Margins: 1e-9 or 1e-10 relative for sums, 1e-8 for the logarithm of an integral, as in part 4.
"""
import os, sys, json, math
from fractions import Fraction as Q
import numpy as np
from numba import njit
HERE = os.path.dirname(os.path.abspath(__file__)); PUB = os.environ.get('LW_TABLES', os.path.join(HERE, '..')); CERT = tuple(os.path.join(HERE, q) for q in ('certificate_a.json', 'certificate_b.json'))
for q in ('enough', 'near', 'far'): sys.path.insert(0, os.path.join(PUB, q))
MG = 1e-8; Z = .1058
h_ = lambda a: a + (1 - a) * math.log1p(-a) if a < 1 else 1.
def rho(y):
    y = np.asarray(y, float); s = np.zeros_like(y)
    for k in range(16, 1, -1): s = s * y + 1. / (k * (k - 1))
    z = np.where(np.abs(y) < .03, .5, np.minimum(y, 1 - 1e-16)); return np.where(np.abs(y) < .03, s, np.where(y >= 1, 1., (z + (1 - z) * np.log1p(-z)) / z ** 2))
_c = {}
class Ord:
    """constants of one order"""
    def __init__(s, n):
        from small_H import lmk
        s.n = n; s.r = n / (n - 1.); s.en = sum(n ** -k / ((k + 1) * (k + 2)) for k in range(1, 40)) + .5; s.lm = np.asarray(lmk(n)); s.k = np.arange(5, n + 1); assert len(s.lm) == n - 4; s.la = np.array([k * math.log(n) + math.lgamma(n - k + 1) - math.lgamma(n + 1) for k in range(n + 1)])
        a = lambda k: math.exp(s.la[k]); s.w = (a(3) / 4, a(4) / 8, a(5) / 16); s.lgd = math.lgamma(n + 1) - n * math.log(n); s.pm = {}; s.gs = {}
        s.rm = float(rho(np.array([-1. / (n - 1)]))[0]) - 1e-12
    def g(s, x):
        """g_j(x), j = 0..n, of (12.11)"""
        if x not in s.gs:
            n = s.n; z = x / (1 - x) ** 2; lf = np.array([math.lgamma(i + 1) for i in range(n + 1)]); o = []
            for j in range(n + 1):
                l = np.arange(n - j + 1); e = 2 * (lf[n - j] - lf[l] - lf[n - j - l]) + lf[l] + l * math.log(z / n); m = e.max(); o.append(n * x + 2 * n * math.log1p(-x) + j * math.log(z) + m + math.log(np.exp(e - m).sum()))
            s.gs[x] = np.exp(np.array(o)) * (1 + 1e-11)
        return s.gs[x]
def order(n):
    if n not in _c: _c[n] = Ord(n)
    return _c[n]
# ------------------------------------------------------------------ the orders 3, 4 and 5 together (Propositions 12.6, 12.8)
@njit(cache=True)
def gt(t, w4, w5, cl, ch, b1, lin, first):
    """value and derivative in t; first: the square is present"""
    x = max(ch - t, 0.); q = math.sqrt(x); m = 1. if x >= 1 else q; dm = 1. if x >= 1 else (q - t / (2 * q) if q > 0 else -1e30)
    f = w5 * (lin * t + t * m) - .75 * w4 * t; d = w5 * (lin + dm) - .75 * w4
    if first:
        y = math.sqrt(max(cl - t, 0.)); e = y - t / (2 * b1); f -= .25 * w4 * e * e; d -= .5 * w4 * e * (-1 / (2 * y) - 1 / (2 * b1)) if y > 0 else 0.
    return f, d
@njit(cache=True)
def top_t(p, q, w4, w5, cl, ch, b1, lin, first):
    """upper bound of the maximum of a concave function of t on [p,q]"""
    fp, dp = gt(p, w4, w5, cl, ch, b1, lin, first)
    if dp <= 0 or q <= p: return fp
    fq, dq = gt(q, w4, w5, cl, ch, b1, lin, first)
    if dq >= 0: return fq
    for _ in range(26):
        m = .5 * (p + q); fm, dm = gt(m, w4, w5, cl, ch, b1, lin, first)
        if dm > 0: p = m; fp = fm; dp = dm
        else: q = m
    return fp + dp * (q - p)
@njit(cache=True)
def psi_cells(w3, w4, w5, va, vb, B, neg):
    """for every cell [B_i,B_i+1] of |b| (b < 0 if neg): number >= psi_v(b) for all v in [va,vb]"""
    o = np.empty(len(B) - 1); s = min(1., math.sqrt(vb))
    for i in range(len(B) - 1):
        b1 = B[i]; b2 = B[i + 1]; ch = max(vb - b1 * b1, 0.); cl = max(va - b2 * b2, 0.); lin = s / 2 + (2 * b2 if neg else -2 * b1); m = -1e30; ts = min(ch, 2 * b1 * (math.sqrt(b1 * b1 + cl) - b1))
        if b1 > 0 and ts > 0: m = top_t(0., ts, w4, w5, cl, ch, b1, lin, True)
        m = max(m, top_t(ts, ch, w4, w5, cl, ch, b1, lin, False))
        if neg: m += w5 * (1.2 * b2 ** 3 + s * b2 * b2) - (2 * w3 / 3 + w5 * va / 3) * b1
        else: m += w5 * (-1.2 * b1 ** 3 + s * b2 * b2) + (2 * w3 / 3 + w5 * vb / 3) * b2
        o[i] = m + 1e-12
    return o
@njit(cache=True)
def over_l(P, R, va, vb, hr):
    """min over l >= 0 of l*hr + v*max(P - l R); any l is allowed"""
    def f(l):
        m = -1e30
        for i in range(len(P)): m = max(m, P[i] - l * R[i])
        return l * hr + (vb if m > 0 else va) * m
    a = 0.; b = 4.; g = .6180339887498949; x = b - g * (b - a); y = a + g * (b - a); fx = f(x); fy = f(y); best = min(fx, fy, f(0.))
    for _ in range(34):
        if fx < fy: b = y; y = x; fy = fx; x = b - g * (b - a); fx = f(x); best = min(best, fx)
        else: a = x; x = y; fx = fy; y = a + g * (b - a); fy = f(y); best = min(best, fy)
    return best
NB = 2500
def psi_tab(O, key, w, va, vb):
    """cells of b with psi and rho at the worse end; kept for the order"""
    k = (key, va, vb, NB)
    if k not in O.pm:
        if len(O.pm) > 6000: O.pm.clear()
        n = O.n; e = min(math.sqrt(vb) * (1 + 1e-15), 1 - 1 / n); x = np.linspace(0, 1, NB + 1); B = e * (.5 * x + .5 * x * x); C = np.linspace(0, 1 / n * (1 + 1e-15), 121); up = 1 + 1e-12
        P = np.r_[psi_cells(w[0] * up, w[1], w[2] * up, va, vb, B, False), psi_cells(w[0], w[1], w[2] * up, va, vb, C, True)] + 1e-13; O.pm[k] = P, np.r_[rho(O.r * B[:-1]), rho(-O.r * C[1:])] - 1e-13
    return O.pm[k]
def joint(O, key, w, va, vb, H):
    """>= w3 sigma3 + w4 sigma4 + w5 sigma5 for all B with v in [va,vb], H(J+B) <= H"""
    P, R = psi_tab(O, key, w, va, vb); return .375 * w[1] * (1 + 1e-12) * vb * vb + over_l(P, R, va, vb, H / O.r) + 1e-11
def htil(O, v2, h2): return max(h2, min(O.r * v2 / 2, h2 / (2 * O.rm)))
def zbound(O, v1, h2):
    """largest z with rho(z) <= H/(r v1)"""
    x = h2 / (O.r * v1)
    if x >= 1: return 1.
    a, b = -.01, 1.
    for _ in range(60):
        m = .5 * (a + b); a, b = (m, b) if rho(np.array([m]))[0] <= x + 1e-12 else (a, m)
    return max(b, 0.)
E0 = 1e-4
def largest(f, v2, stop):
    """number >= sup of a function of v' <= v2, where f(va,vb) bounds it on [va,vb]; from v2 downwards until stop(va, best). An interval is halved while its bound is above the best value so far."""
    vb = v2; best = -1e30; d = E0
    while True:
        va = vb / (1 + d); x = f(va, vb)
        if x > best:
            if d > E0 * 1.5: d = max(E0, d / 3); continue
            best = x
        if stop(va, best): return best
        vb = va; d = min(.2, 1.6 * d)
def sum_high(O, vb, c=None):
    """orders 6.. : 2 (P(1/2)-1) if c is None, else sum of c_k |sigma_k|"""
    m = O.lm[1:]; k = O.k[1:]
    if c is None: return 2 * float(np.exp(m + k / 2. * math.log(vb / 4)).sum()) * (1 + 1e-9)
    return float((np.exp(m + k / 2. * math.log(vb) - O.la[6:]) * c[6:]).sum()) * (1 + 1e-9)
def need_joint(n, v1, v2, h2):
    v2 = min(v2, 2 * h2 * (1 + 1e-14)); v1 = min(v1, v2)
    O = order(n); r = O.r; Ht = htil(O, v2, h2); z = zbound(O, v1, h2); w = O.w; a4 = 8 * w[1]; old = (r * v2 / 4 + n / (6. * (n - 2)) * v2 * z + 3 / 64 * a4 * v2 ** 2 + 2 * float(np.exp(O.lm + O.k / 2. * math.log(v2 / 4)).sum())) * (1 + 1e-9)
    f = lambda va, vb: (r * vb / 4 + joint(O, 'half', w, va, vb, Ht * min(1., vb / v1)) + sum_high(O, vb)) * math.sqrt(v2 / va) * (1 + 1e-13)
    return math.log1p(largest(f, v2, lambda x, b: old * math.sqrt(x / v1) <= b)) + 1e-10
def nu(n, v1, v2, h2, s0):
    """>= log F_(J+wB)(s0) for all 0 < w <= 1 and all A = J+B of the cell"""
    v2 = min(v2, 2 * h2 * (1 + 1e-14)); v1 = min(v1, v2)
    O = order(n); g = O.g(s0); Ht = htil(O, v2, h2); z = zbound(O, v1, h2); w = (g[3], g[4], g[5]); old = (g[2] * v2 / 2 + g[3] * 2 / 3 * v2 * z / O.r + g[4] * .375 * v2 ** 2 + float((np.exp(O.lm + O.k / 2. * math.log(v2) - O.la[5:]) * g[5:]).sum())) * (1 + 1e-9)
    f = lambda va, vb: g[0] + g[2] * vb / 2 + joint(O, s0, w, va, vb, Ht * min(1., vb / v1)) + sum_high(O, vb, g)
    return math.log(max(g[0], largest(f, v2, lambda x, b: g[0] + x / v1 * old <= b))) + 1e-10
# ------------------------------------------------------------------ the two constants (Theorem 12.9) and the integral
class Far:
    """nodes in y, integrals of mu_2, mu_3 on them for the two possible choices (public constant, certificate) on every interval between neighbouring nodes of mu"""
    def __init__(s, cert=CERT, step=.0012):
        import mu as MU
        L = lambda x: -math.log1p(-x * x); C = [{k: [Q(str(z)) for z in J['nodes'][k]] for k in ('s', 'mu2', 'mu3')} for J in (json.load(open(f)) for f in cert)]; P = [Q(x) for x in MU.S]; M = [Q(x) for x in MU.M]; assert P[0] == 0 and P[-1] == Q(22, 25)
        nd = sorted(set(P).union(*[c['s'] for c in C])); s.nd = nd; s.op = []
        def lin(S, V, a, b):
            for i in range(len(S) - 1):
                if S[i] <= a and b <= S[i + 1]: be = (V[i + 1] - V[i]) / (S[i + 1] ** 2 - S[i] ** 2); assert be >= 0 and V[i] >= 0; return V[i] - be * S[i] ** 2, be
        for a, b in zip(nd, nd[1:]): p = lin(P, M, a, b); s.op.append([(p, p)] + [(u, w) for u, w in ((lin(c['s'], c['mu2'], a, b), lin(c['s'], c['mu3'], a, b)) for c in C) if u])
        S = np.exp(-np.arange(int(math.log(.88 / .001) / step) + 2) * step) * .88; S = np.array(sorted({float(x) for x in S if min(abs(x - float(q)) for q in nd) > 2e-7} | {float(x) for x in nd if x > 0} | {.2, .25, .3, .35, .4, .45, .5}, reverse=True))
        y0 = .12 ** 2 / .88; s.m0 = 60; ya = np.linspace(0, y0, s.m0 + 1)[:-1]; s.S = np.r_[2 / (2 + ya + np.sqrt(ya * ya + 4 * ya)), S]; s.Y = np.r_[ya, (1 - S) ** 2 / S]; s.Y[1:] = np.maximum(s.Y[1:], s.Y[:-1]); ym = .5 * (s.Y[1:] + s.Y[:-1]); s.Ym = ym; s.Sm = 2 / (2 + ym + np.sqrt(ym * ym + 4 * ym))
        k = np.clip(np.searchsorted(np.array([float(x) for x in nd]), s.S, side='left') - 1, 0, len(nd) - 2); s.iv = k; s.part = []; s.full = []                         # part: integral from the lower node to S inside its interval
        for i, ops in enumerate(s.op):
            a, b = float(nd[i]), float(nd[i + 1]); f = []; F = []
            for o in ops:
                q = [(lambda al, be: (lambda x: (al + be) * (L(x) - L(a)) - be * (x * x - a * a)))(float(z[0]), float(z[1])) for z in o]; x = s.S[(k == i) & (s.S <= .88 * (1 + 1e-15))]; f.append([np.array([g(t) for t in x]) for g in q]); F.append([g(b) for g in q])
            s.part.append(f); s.full.append(F)
    def logF(s, O, v1, v2, h2):
        """>= log F_A at the nodes with s <= .88 (inf before), as max over v = v1, v2'; also the two functions themselves at the nodes"""
        v2 = min(v2, 2 * h2 * (1 + 1e-15)); v1 = min(v1, v2); c = [((1 + v) / 2, h2 + O.en - (1 + v) / 2) for v in (v1, v2)]; assert min(x[1] for x in c) > 0; o = np.full((2, len(s.S)), np.inf); acc = [0., 0.]; m = [(x + y) / 2 for x, y in zip(*c)]
        for i in range(len(s.op)):
            j = min(range(len(s.op[i])), key=lambda j: s.full[i][j][0] * m[0] + s.full[i][j][1] * m[1]); ix = np.where((s.iv == i) & (s.S <= .88 * (1 + 1e-15)))[0]
            for e in (0, 1): o[e][ix] = acc[e] + s.part[i][j][0] * c[e][0] + s.part[i][j][1] * c[e][1]; acc[e] += s.full[i][j][0] * c[e][0] + s.full[i][j][1] * c[e][1]
        return o * (1 + 1e-13) + 1e-12
@njit(cache=True)
def ex(a, b):
    """integral over [0,1] of exp of the line from a to b"""
    m = max(a, b); d = abs(a - b); return math.exp(m) * ((1 - d / 2 + d * d / 6) if d < 1e-4 else -math.expm1(-d) / d)
@njit(cache=True)
def integral(n, q, t, Y, S, Ym, Sm, LF, low, m0):
    """>= int f dy / 1; LF = bound at the nodes (not lowered), low[j] = number that may be subtracted on the cell [Y_j,Y_j+1]"""
    tau = t / (1 - t); lt = math.log(t); N = len(Y) - 1; J = m0 + 1
    while J < N and not (S[J] < .98 * t and n * (1 - tau * Y[J] - S[J] + lt - math.log(S[J])) + LF[J] < -40): J += 1
    if S[J] >= .999 * t: return np.inf
    u = n * (1 - tau * Y[J] - S[J] + lt - math.log(S[J])) + LF[J]; I = math.exp(u) / (n * (tau - S[J] / (1 - S[J])))
    for j in range(J - 1, -1, -1):
        h = Y[j + 1] - Y[j]
        if h <= 0: continue
        y = Ym[j]; s = Sm[j]; best = 1e300
        # (c): concave in y
        cv = n * (1 - tau * y + lt + q * math.log1p(y) + (1 - q) * (math.log(2 + y) - 1 / (1 + y))); cd = n * (-tau + q / (1 + y) + (1 - q) * (1 / (2 + y) + 1 / (1 + y) ** 2)); best = min(best, ex(cv - cd * h / 2, cv + cd * h / 2)); yl = Y[j]; ul = n * (1 - tau * yl + lt + q * math.log1p(yl) + (1 - q) * (math.log(2 + yl) - 1 / (1 + yl)))
        # (o)
        yr = Y[j + 1]; z = 1 / yr; g = z * (1 + 2 * z) / (1 + 3 * z + (1 + q) * z * z) - tau; ue = u - n * g * h; best = min(best, ex(ue, u)); ul = min(ul, ue)
        # (m): tangent for E, chord for LF
        if j >= m0:
            e = n * (1 - tau * y - s + lt - math.log(s)); d = n * (s / (1 - s) - tau); a = LF[j] - low[j]; b = LF[j + 1] - low[j]; best = min(best, ex(e - d * h / 2 + a, e + d * h / 2 + b)); ul = min(ul, n * (1 - tau * yl - S[j] + lt - math.log(S[j])) + a)
        I += h * best; u = ul + 1e-12
    return I
FAR = {}
S0 = (.2, .25, .3, .35, .4, .45, .5)
def far(cert=CERT):
    if cert not in FAR: FAR[cert] = Far(cert)
    return FAR[cert]
def lowered(n, v1, v2, h2, mixed, cert=CERT):
    v2 = min(v2, 2 * h2 * (1 + 1e-14)); v1 = min(v1, v2)
    O = order(n); F = far(cert); o = F.logF(O, v1, v2, h2); low = np.zeros(len(F.Y) - 1)
    if mixed:
        for s0 in S0:
            i = int(np.argmin(np.abs(F.S - s0))); assert F.S[i] == s0; d = min(o[0][i], o[1][i]) - nu(n, v1, v2, h2, s0) - 1e-11
            if d > 0: low[:i] = np.maximum(low[:i], d)                               # cells with both ends s >= s0
    return O, F, np.maximum(o[0], o[1]), low
def U(n, v1, v2, h2, t, D):
    O, F, LF, low = D; q = (1 + v2) / n * (1 + 1e-14); return math.log(n) - n - O.lgd + math.log(t / (1 - t) * integral(n, q, t, F.Y, F.S, F.Ym, F.Sm, LF, low, F.m0)) + MG
def need_far(n, v1, v2, h2, mixed=False, cert=CERT):
    """None if the steps in t do not arrive"""
    v2 = min(v2, 2 * h2 * (1 + 1e-14)); v1 = min(v1, v2)
    D = lowered(n, v1, v2, h2, mixed, cert); R = 2 * math.expm1(U(n, v1, v2, h2, .5, D)) * (1 + 1e-5); t = .5; t0 = .5 * min(1., math.sqrt(Z / v2) * (1 - 1e-12))
    for _ in range(60):
        if t <= t0: return math.log1p(R) + 1e-10
        w = math.expm1(U(n, v1, v2, h2, t, D)) / R * (1 + 1e-12)
        if w >= t * (1 - 1e-7) and w > t0: return None
        t = w
    return None
