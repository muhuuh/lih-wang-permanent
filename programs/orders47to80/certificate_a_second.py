"""Second check of certificate_a.json (Theorem 12.9, nine functions): on every piece [lo,hi] and for all a, xi, eta in [0,1]

    W = p0^4 (1+s)^2 Z/(s^2 a) * (2 s a + 4 s^2/(1+s)^2 (mu_2 a^2/2 + mu_3 sum_{k=3..8} a^k/(k(k-1))) - E[psi_row + psi_column | N]) >= 0.

    python certificate_a_second.py [FILE] [first last] [mu2 | mu3 | coef]        the last line must say ALL OK

It was written from the row view and the edge view of section 4.2, not from the code of certificate_a.py. The polynomial is built in the variables
t (s = lo + (hi-lo) t), a, xi, eta with x = (1-a) xi, y = (1-a) eta, and compared with a direct evaluation from the definitions at random points.
All decisions are made with integers. The words mu2, mu3, coef damage the certificate (7 % less, or one coefficient 10 % larger): it must be refused.
"""
import sys, os, json, time, random, hashlib
from fractions import Fraction as Q
from math import comb, lcm
import numpy as np
# ---------- polynomials in (t,a,xi,eta): dictionaries exponent -> Fraction
def add(*ps):
    o = {}
    for p in ps:
        for e, c in p.items(): o[e] = o.get(e, 0) + c
    return {e: c for e, c in o.items() if c}
def sc(p, c): return {e: c * v for e, v in p.items()} if c else {}
def mul(*ps):
    o = ps[0]
    for q in ps[1:]:
        r = {}
        for e, c in o.items():
            for f, d in q.items(): g = (e[0] + f[0], e[1] + f[1], e[2] + f[2], e[3] + f[3]); r[g] = r.get(g, 0) + c * d
        o = {e: c for e, c in r.items() if c}
    return o
ONE = {(0, 0, 0, 0): Q(1)}; T_ = {(1, 0, 0, 0): Q(1)}; A_ = {(0, 1, 0, 0): Q(1)}; XI = {(0, 0, 1, 0): Q(1)}; ET = {(0, 0, 0, 1): Q(1)}
con = lambda c: {(0, 0, 0, 0): Q(c)} if c else {}
NM = ('E', 'F2', 'F3', 'H2', 'H3', 'P2', 'P3', 'Q2', 'Q3')
def horner(cs, X):
    o = {}
    for c in reversed(cs): o = add(mul(o, X), c)
    return o
def build(lo, hi, co, m2, m3):
    """m2, m3 = (al, be): mu = al + be s^2 on the piece. Returns Wb, [(A_i, B_i)] (the powers of the group mass are inside), pieces for W0"""
    s = add(con(lo), sc(T_, hi - lo)); p0 = add(ONE, sc(s, -1)); s1 = add(ONE, s); om = add(ONE, sc(A_, -1)); x = mul(om, XI); y = mul(om, ET); s2 = mul(s, s); sq = mul(s1, s1); p2 = mul(p0, p0)
    f = {n: [add(con(co[8 * i + 2 * k]), sc(T_, co[8 * i + 2 * k + 1])) for k in range(4)] for i, n in enumerate(NM)}; N = lambda X: add(p2, mul(s, X))
    # everything below is already divided by s^2; G carries s, so the terms of order s and s^0 are kept apart: L = L1/s + L0, L1 must cancel against the right side
    P = {k: {} for k in ('b1', 'b0')}; M = [[{}, {}] for _ in range(4)]           # M: groups row free, row covered, column free, column covered; sums of squares, cubes
    for side, (u, w) in enumerate(((x, y), (y, x))):
        for free in (True, False):
            X = add(u, A_) if free else u; v = {n: horner(f[n], X) for n in NM}; one = add(ONE, sc(X, -1)) if free else sc(X, -1); wt = p2 if free else mul(s, w)
            # N(X)(1+s)^2 [G + one*D + own terms - T], D and T with the moments (own entry added to its own group)
            P['b1'] = add(P['b1'], mul(wt, add(mul(sq, X), mul(one, s1, N(X)))))      # / s
            a2, a3 = mul(A_, A_), mul(A_, A_, A_); F, G = ('F2', 'F3') if free else ('H2', 'H3'); R, S = ('P2', 'P3') if free else ('Q2', 'Q3')
            own = add(mul(one, add(mul(s1, add(X, sc(p0, -1)), v['E']), mul(a2, v[F]), mul(a3, v[G]))), mul(A_, v[R]), mul(a2, v[S]), sc(add(mul(a2, v[R]), mul(a3, v[S])), -1)); P['b0'] = add(P['b0'], mul(wt, own))
            for g, (D2, D3, T2, T3) in enumerate((('F2', 'F3', 'P2', 'P3'), ('H2', 'H3', 'Q2', 'Q3'))):
                M[2 * side + g][0] = add(M[2 * side + g][0], mul(wt, add(mul(one, v[D2]), sc(v[T2], -1)))); M[2 * side + g][1] = add(M[2 * side + g][1], mul(wt, add(mul(one, v[D3]), sc(v[T3], -1))))
    Z4 = add(mul(p2, s, A_), mul(N(x), N(y))); mu = lambda q: add(con(q[0]), sc(s2, q[1]))
    b1 = add(sc(mul(Z4, sq), 2), sc(P['b1'], -1))                                  # must be divisible by s
    ta = add(sc(mul(mu(m2), A_), Q(1, 2)), mul(mu(m3), {(0, k - 1, 0, 0): Q(1, k * (k - 1)) for k in range(3, 9)})); Wb0 = add(sc(mul(Z4, ta), 4), sc(P['b0'], -1))
    b1s = divs(b1, lo, hi - lo); Wb = add(b1s, Wb0); g = [x, add(om, sc(x, -1)), y, add(om, sc(y, -1))]
    AB = [(mul(g[i], g[i], M[i][0]), mul(g[i], g[i], g[i], M[i][1])) for i in range(4)]
    return Wb, AB, f['E']
def divs(p, lo, w):
    """p / s for s = lo + w t (exact division in t; lo > 0)"""
    o = {}; q = {}
    for e, c in p.items(): q.setdefault(e[1:], {})[e[0]] = c
    for k, c in q.items():
        d = max(c); r = [c.get(i, Q(0)) for i in range(d + 1)]; z = [Q(0)] * (d + 1)
        for i in range(d, 0, -1): z[i - 1] = r[i] / w; r[i - 1] -= z[i - 1] * lo
        assert r[0] == 0, 'not divisible by s'
        for i in range(d):
            if z[i]: o[(i,) + k] = z[i]
    return o
def ev(p, *v): return sum((c * v[0] ** e[0] * v[1] ** e[1] * v[2] ** e[2] * v[3] ** e[3] for e, c in p.items()), Q(0))
def direct(lo, hi, co, m2, m3, t, a, row, col):
    """W from the definitions; row = (free entries, covered entries) besides a, col the same"""
    s = lo + (hi - lo) * t; p0 = 1 - s; z = s / p0 ** 2; N = lambda X: p0 ** 2 + s * X; pol = lambda n, X: sum((co[8 * NM.index(n) + 2 * k] + co[8 * NM.index(n) + 2 * k + 1] * t) * X ** k for k in range(4)); tot = Q(0); x = sum(row[0]); y = sum(col[0]); Z = z * a + (1 + z * x) * (1 + z * y)
    for (fr, cv), yy in ((row, y), (col, x)):
        for free in (True, False):
            S, C = (fr + [a], cv) if free else (fr, cv + [a]); X = sum(S); k = s ** 2 / ((1 + s) ** 2 * N(X)); G = z * X / (1 + z * X); q = lambda L, e: sum(b ** e for b in L)
            D = s / (1 + s) + s ** 2 * (X - p0) * pol('E', X) / ((1 + s) * N(X)) + k * (q(S, 2) * pol('F2', X) + q(S, 3) * pol('F3', X) + q(C, 2) * pol('H2', X) + q(C, 3) * pol('H3', X))
            T = k * (q(S, 2) * pol('P2', X) + q(S, 3) * pol('P3', X) + q(C, 2) * pol('Q2', X) + q(C, 3) * pol('Q3', X)); psi = lambda b, inS: b * (G + (1 - X) * D) + k * (b ** 2 * pol('P2', X) + b ** 3 * pol('P3', X)) - b * T if inS else b * (G - X * D) + k * (b ** 2 * pol('Q2', X) + b ** 3 * pol('Q3', X)) - b * T
            assert sum(psi(b, True) for b in S) + sum(psi(b, False) for b in C) == G                                  # the sum over the row is G
            wt = (1 + z * sum(fr) + z * a) if free else z * yy * (1 + z * sum(fr)); tot += wt * psi(a, free) / Z
    mu = lambda m: m[0] + m[1] * s ** 2; right = 2 * s * a + 4 * s ** 2 / (1 + s) ** 2 * (mu(m2) * a ** 2 / 2 + mu(m3) * sum(a ** k / Q(k * (k - 1)) for k in range(3, 9))); return p0 ** 4 * (1 + s) ** 2 * Z / (s ** 2 * a) * (right - tot)
def selftest(lo, hi, co, m2, m3, Wb, AB, rounds=3):
    rd = lambda: Q(random.randint(1, 20), 20)
    for _ in range(rounds):
        t = Q(random.randint(0, 10), 10); a = Q(random.randint(1, 9), 10); L = []; F = []
        for _ in range(2):
            xi = Q(random.randint(1, 9), 10); parts = []
            for g in ((1 - a) * xi, (1 - a) * (1 - xi)): w = [rd() for _ in range(random.randint(1, 3))]; parts.append([g * b / sum(w) for b in w])
            L.append(parts); F.append(xi)
        W = ev(Wb, t, a, *F)
        for i, g in enumerate((L[0][0], L[0][1], L[1][0], L[1][1])): m = sum(g); W -= ev(AB[i][0], t, a, *F) * sum(b * b for b in g) / m ** 2 + ev(AB[i][1], t, a, *F) * sum(b ** 3 for b in g) / m ** 3
        assert W == direct(lo, hi, co, m2, m3, t, a, *L), 'the polynomial does not agree with the definitions'
# ---------- Bernstein coefficients, integers
def bern(ps, deg):
    """rows of integers with ONE common denominator; axis order t, a, xi, eta"""
    o = []
    for p in ps:
        T = np.zeros([d + 1 for d in deg], dtype=object) + Q(0)
        for e, c in p.items(): T[e] = c
        for ax, n in enumerate(deg):
            C = np.array([[Q(comb(k, i), comb(n, i)) if i <= k else Q(0) for i in range(n + 1)] for k in range(n + 1)], dtype=object); T = np.moveaxis(np.tensordot(C, T, axes=(1, ax)), 0, ax)
        o.append(T)
    L = 1
    for T in o:
        for c in T.ravel(): L = lcm(L, c.denominator)
    return np.array([[int(c * L) for c in T.ravel()] for T in o], dtype=object).reshape([len(o)] + [d + 1 for d in deg])
def halve(T, ax):
    T = np.moveaxis(T, ax, 0); n = len(T) - 1; L = [None] * (n + 1); R = [None] * (n + 1); b = T
    for k in range(n + 1): L[k] = b[0] * 2 ** (n - k); R[n - k] = b[-1] * 2 ** (n - k); b = b[:-1] + b[1:]
    return np.moveaxis(np.array(L, dtype=object), 0, ax), np.moveaxis(np.array(R, dtype=object), 0, ax)
def top(A, B):
    """integer >= max over 0 <= tau <= 1 of A tau + B tau^2"""
    o = np.maximum(A + B, 0); k = (B < 0) & (A > 0) & (A + 2 * B < 0)
    if k.any(): o[k] = -((-A[k] * A[k]) // (-4 * B[k]))
    return o
def widest(T, skip=()):
    f = max(int(abs(T).max()), 1); G = np.array([[float(Q(int(c), f)) for c in r.ravel()] for r in T]).reshape(T.shape); return max((np.abs(np.diff(G, axis=i + 1)).max() * (G.shape[i + 1] - 1) if G.shape[i + 1] > 1 else -1., i) for i in range(4) if i not in skip)[1]
def run(T, lim=30000):
    st = [(T, [Q(0), Q(1)] * 4)]; n = 0; way = [0, 0]
    while st:
        T, bx = st.pop()
        if bx[4] >= bx[7]: continue                                                # xi >= eta: mirror image
        n += 1
        if n > lim: return False, n, 'too many boxes'
        S = sum(top(T[1 + 2 * i], T[2 + 2 * i]) for i in range(4)); LB = T[0] - S
        if (LB > 0).all(): way[0] += 1; continue
        if (S <= 0).all() and (T[9] > 0).all(): way[1] += 1; continue              # W >= W0 + a W1
        c = np.ix_(*[(0, -1)] * 4)
        if (LB[c] < 0).any(): return False, n, 'negative at a corner of the box ' + str([str(b) for b in bx])
        k = widest(np.concatenate([T[:9], LB[None]])); A, B = halve(T, k + 1); m = (bx[2 * k] + bx[2 * k + 1]) / 2; b1, b2 = bx[:], bx[:]; b1[2 * k + 1] = m; b2[2 * k] = m; st += [(B, b2), (A, b1)]
    return True, n, 'way 1: %d, way 2: %d' % tuple(way)
def zero_part(lo, hi, Wb, E):
    """W at a = 0 is the quadratic form of the text; e > 0; form >= 0"""
    s = add(con(lo), sc(T_, hi - lo)); p0 = add(ONE, sc(s, -1)); ex, ey = add(ONE, horner(E, XI)), add(ONE, horner(E, ET)); X, Y = add(XI, sc(p0, -1)), add(ET, sc(p0, -1)); br = add(mul(XI, ex), mul(ET, ey), sc(p0, -2))
    fo = mul(add(ONE, s), add(mul(p0, ex, X, X), mul(p0, ey, Y, Y), mul(s, br, X, Y))); W0 = {e: c for e, c in Wb.items() if e[1] == 0}; assert add(W0, sc(fo, -1)) == {}, 'W at a = 0 is not the quadratic form'
    di = add(sc(mul(p0, p0, ex, ey), 4), sc(mul(s, s, br, br), -1)); r = []
    for ps in ([ex], [fo, di]):
        st = [bern(ps, [max(e[i] for p in ps for e in p) for i in range(4)])]; n = 0
        while st:
            T = st.pop(); n += 1
            if any((t > 0).all() for t in T): continue
            if n > 4000: return False, n
            st += halve(T, widest(T) + 1)
        r.append(n)
    return True, r
def load(fn):
    d = json.load(open(fn)); nd = {k: [Q(str(z)) for z in d['nodes'][k]] for k in ('s', 'mu2', 'mu3')}; return nd, [(Q(str(p[0])), Q(str(p[1])), [Q(str(z)) for z in p[2]]) for p in d['pieces']]
def lin(nd, k, lo, hi):
    for i in range(len(nd['s']) - 1):
        a, b = nd['s'][i], nd['s'][i + 1]
        if a <= lo and hi <= b: be = (nd[k][i + 1] - nd[k][i]) / (b * b - a * a); return nd[k][i] - be * a * a, be
    raise ValueError('a piece crosses a node')
def main():
    ar = sys.argv[1:]; fn = ar.pop(0) if ar and ar[0].endswith('.json') else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'certificate_a.json'); num = [int(z) for z in ar if z.isdigit()]; dm = [z for z in ar if not z.isdigit()]; dm = dm[0] if dm else ''; nd, P = load(fn); i0, i1 = num if num else (0, len(P)); good = True; random.seed(1)
    fr = all(a < b for a, b in zip(nd['s'], nd['s'][1:])) and all(nd[k][0] >= 0 and all(a <= b for a, b in zip(nd[k], nd[k][1:])) for k in ('mu2', 'mu3')) and P[0][0] == nd['s'][0] and P[-1][1] == nd['s'][-1] and all(p[1] == q[0] for p, q in zip(P, P[1:])) and all(p[0] < p[1] and len(p[2]) == 72 for p in P)
    print('#', os.path.basename(fn), hashlib.sha256(open(fn, 'rb').read()).hexdigest()[:16], len(P), 'pieces cover [%s, %s], nodes and values rise, mu >= 0:' % (nd['s'][0], nd['s'][-1]), fr, dm, flush=True); good &= fr
    if dm in ('mu2', 'mu3'): nd[dm] = [z * Q(93, 100) for z in nd[dm]]
    for i in range(i0, i1):
        t0 = time.time(); lo, hi, co = P[i]
        if dm == 'coef': co = co[:]; co[0] *= Q(11, 10)
        m2, m3 = lin(nd, 'mu2', lo, hi), lin(nd, 'mu3', lo, hi); Wb, AB, E = build(lo, hi, co, m2, m3); selftest(lo, hi, co, m2, m3, Wb, AB); sw = lambda p: {(e[0], e[1], e[3], e[2]): c for e, c in p.items()}
        assert sw(Wb) == Wb and all(sw(AB[j][k]) == AB[j + 2][k] for j in (0, 1) for k in (0, 1)), 'no mirror symmetry'
        z, zi = zero_part(lo, hi, Wb, E); ps = [Wb] + [p for ab in AB for p in ab] + [{(e[0], e[1] - 1, e[2], e[3]): c for e, c in Wb.items() if e[1]}]; ok, n, info = run(bern(ps, [max(e[j] for p in ps for e in p) for j in range(4)])); good &= ok and z
        print('piece %d [%s, %s] %s boxes %d (%s), a = 0: %s %s, polynomial agrees with the definitions, %.0f s' % (i, lo, hi, 'OK' if ok and z else 'NOT OK', n, info, z, zi, time.time() - t0), flush=True)
    print('ALL OK' if good else 'NOT OK', i0, i1, flush=True); return good
if __name__ == '__main__': sys.exit(0 if main() else 1)
