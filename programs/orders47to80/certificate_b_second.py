"""Second check of certificate_b.json (Theorem 12.9, sixteen functions), written from sections 12.5 and 12.6, not from the code of certificate_b.py.

    python certificate_b_second.py [FILE] [first last] [mu2 | mu3 | coef]        the last line must say ALL OK

The polynomial is built with fractions in t, a, xi, eta (s = lo + (hi-lo) t, x = (1-a) xi, y = (1-a) eta), with the sums of the other entries as separate
symbols, and compared with a direct evaluation from the definitions at random points. The sign is decided with Bernstein coefficients on boxes:

* First way in doubles with a proved margin. Converting a coefficient gives an error of at most u F (u = 2^-53, F = largest coefficient of the tensor).
  One halving in an axis of degree d is d averagings, each adds at most u F, and averaging never enlarges errors. So the error stays below
  (1 + sum of the d) u F <= 1000 u F (checked) < 1.2e-13 F. The bound must be above 1e-12 times the sum of all F.
* The largest value of q = A1 t + A2 r + B1 t^2 + M t r + B2 r^2 on the square: the four sides by a formula, and near an inner critical point the VALUE of
  q at the computed point, because an error e of the point changes the value only by O(e^2). Let sc be the largest coefficient and D = 4 B1 B2 - M^2.
  If |D| <= 1e-7 sc^2, then q is first replaced by the larger q' = q + del (t-t^2) + del (r-r^2), del = 1e-5 sc. If D >= 0, then D' >= 4 del^2, the rounding
  errors of D' and of the numerators are below 1e-15 sc^2, so the point is right up to 1e-5 and the value up to 3e-10 sc; 1e-9 sc is added. The maximum
  of q' can also lie on a side, so its sides are used too. If D < 0, there is no inner maximum of q.
* Second way (W_1 > 0 and all maxima <= 0) in whole numbers.

The words mu2, mu3, coef damage the certificate (7 % less, or one coefficient 10 % larger): it must be refused.
"""
import sys, os, json, time, random, hashlib; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fractions import Fraction as Q
from certificate_a_second import add, sc, mul, ONE, T_, A_, XI, ET, con, horner, divs, ev, bern, halve, zero_part, lin
FE = [(0,0,0,0,0,0),(1,0,0,0,0,0),(0,1,0,0,0,0),(2,0,0,0,0,0),(1,1,0,0,0,0),(0,2,0,0,0,0),(0,0,1,0,0,0),(0,0,0,1,0,0)] + [(i,j,0,0,1,w) for i,j in ((0,0),(1,0),(0,1)) for w in (0,1)] + [(0,0,0,0,2,0),(0,0,0,0,2,1)]
O4 = (0, 0, 0, 0); MO = [(1,0,0,0),(0,1,0,0),(2,0,0,0),(1,1,0,0),(0,2,0,0),(0,0,1,0),(0,0,0,1)]                                # S2, C2, S2^2, S2 C2, C2^2, S3, C3 of the OTHER entries
def madd(*P):
    o = {}
    for p in P:
        for k, v in p.items(): o[k] = add(o.get(k, {}), v)
    return {k: v for k, v in o.items() if v}
def mmul(p, q):
    o = {}
    for k, v in p.items():
        for l, w in q.items(): m = tuple(i + j for i, j in zip(k, l)); o[m] = add(o.get(m, {}), mul(v, w))
    return {k: v for k, v in o.items() if v}
def build(lo, hi, co, m2, m3):
    s = add(con(lo), sc(T_, hi - lo)); p0 = add(ONE, sc(s, -1)); s1 = add(ONE, s); om = add(ONE, sc(A_, -1)); x = mul(om, XI); y = mul(om, ET); s2 = mul(s, s); sq = mul(s1, s1); p2 = mul(p0, p0); N = lambda X: add(p2, mul(s, X)); a2, a3 = mul(A_, A_), mul(A_, A_, A_)
    f = [[add(con(co[6 * i + 2 * k]), sc(T_, co[6 * i + 2 * k + 1])) for k in range(3)] for i in range(16)]; b1 = {}; side = []
    for u, w in ((x, y), (y, x)):
        L = {}
        for free in (True, False):
            X = add(u, A_) if free else u; Xc = add(ONE, sc(X, -1)); one = Xc if free else sc(X, -1); wt = p2 if free else mul(s, w); b1 = add(b1, mul(wt, add(mul(sq, X), mul(one, s1, N(X)))))
            S2, C2, S3, C3 = ({MO[0]: ONE}, {MO[1]: ONE}, {MO[5]: ONE}, {MO[6]: ONE})
            if free: S2, S3 = madd(S2, {O4: a2}), madd(S3, {O4: a3})
            else: C2, C3 = madd(C2, {O4: a2}), madd(C3, {O4: a3})
            for n, (i, j, k, l, e, kd) in enumerate(FE):
                Pn = horner(f[n], X)
                if n == 0: Pn = mul(s1, add(X, sc(p0, -1)), Pn)
                me = ({O4: X}, S2, S3)[e] if kd == 0 else ({O4: Xc}, C2, C3)[e]; phi = madd({O4: (ONE, A_, a2)[e]} if free == (kd == 0) else {}, {q: sc(v, -1) for q, v in me.items()}); m = {O4: ONE}
                for z, r in ((S2, i), (C2, j), (S3, k), (C3, l)):
                    for _ in range(r): m = mmul(m, z)
                L = madd(L, mmul({O4: mul(wt, Pn)}, mmul(m, phi)))
        assert set(L) <= set(MO) | {O4}, 'another monomial'; side.append(L)
    Z4 = add(mul(p2, s, A_), mul(N(x), N(y))); mu = lambda q: add(con(q[0]), sc(s2, q[1])); ta = add(sc(mul(mu(m2), A_), Q(1, 2)), mul(mu(m3), {(0, k - 1, 0, 0): Q(1, k * (k - 1)) for k in range(3, 9)}))
    Wb = add(divs(add(sc(mul(Z4, sq), 2), sc(b1, -1)), lo, hi - lo), sc(mul(Z4, ta), 4), sc(side[0].get(O4, {}), -1), sc(side[1].get(O4, {}), -1)); R = []
    for L, u in zip(side, (x, y)):
        g = add(om, sc(u, -1)); pw = [mul(u, u), mul(g, g), mul(u, u, u, u), mul(u, u, g, g), mul(g, g, g, g), mul(u, u, u), mul(g, g, g)]; R.append([mul(c, L.get(m, {})) for c, m in zip(pw, MO)])
    return Wb, R, f[0]
def direct(lo, hi, co, m2, m3, t, a, row, col):
    s = lo + (hi - lo) * t; p0 = 1 - s; z = s / p0 ** 2; x = sum(row[0]); y = sum(col[0]); Z = z * a + (1 + z * x) * (1 + z * y); tot = Q(0)
    def psi(S, C, b, free):
        X = sum(S); G = z * X / (1 + z * X); S2, S3, C2, C3 = (sum(q ** k for q in L) for L, k in ((S, 2), (S, 3), (C, 2), (C, 3))); o = Q(0)
        for n, (i, j, k, l, e, w) in enumerate(FE):
            P = sum((co[6 * n + 2 * m] + co[6 * n + 2 * m + 1] * t) * X ** m for m in range(3)) * ((1 + s) * (X - p0) if n == 0 else 1); o += P * S2 ** i * C2 ** j * S3 ** k * C3 ** l * ((b ** e if free == (w == 0) else 0) - sum(q ** (1 + e) for q in (C if w else S)))
        return b * (G + s / (1 + s) * ((1 if free else 0) - X) + s ** 2 / ((1 + s) ** 2 * (p0 ** 2 + s * X)) * o), G
    for (fr, cv), yy in ((row, y), (col, x)):
        for free in (True, False):
            S, C = (fr + [a], cv) if free else (fr, cv + [a]); assert sum(psi(S, C, b, True)[0] for b in S) + sum(psi(S, C, b, False)[0] for b in C) == psi(S, C, a, free)[1]
            tot += ((1 + z * sum(fr) + z * a) if free else z * yy * (1 + z * sum(fr))) * psi(S, C, a, free)[0] / Z
    mu = lambda m: m[0] + m[1] * s ** 2; return p0 ** 4 * (1 + s) ** 2 * Z / (s ** 2 * a) * (2 * s * a + 4 * s ** 2 / (1 + s) ** 2 * (mu(m2) * a ** 2 / 2 + mu(m3) * sum(a ** k / Q(k * (k - 1)) for k in range(3, 9))) - tot)
def selftest(lo, hi, co, m2, m3, Wb, R, rounds=3):
    for _ in range(rounds):
        t = Q(random.randint(0, 10), 10); a = Q(random.randint(1, 9), 10); L = []; F = []
        for _ in range(2):
            xi = Q(random.randint(1, 9), 10); parts = []
            for g in ((1 - a) * xi, (1 - a) * (1 - xi)): w = [Q(random.randint(1, 20)) for _ in range(random.randint(1, 3))]; parts.append([g * b / sum(w) for b in w])
            L.append(parts); F.append(xi)
        W = ev(Wb, t, a, *F)
        for (S, C), c in zip(L, R): x, g = sum(S), sum(C); tt, r, z, yy = sum(b * b for b in S) / x ** 2, sum(b * b for b in C) / g ** 2, sum(b ** 3 for b in S) / x ** 3, sum(b ** 3 for b in C) / g ** 3; assert tt * tt <= z <= tt; W -= sum(ev(p, t, a, *F) * v for p, v in zip(c, (tt, r, tt * tt, tt * r, r * r, z, yy)))
        assert W == direct(lo, hi, co, m2, m3, t, a, *L), 'the polynomial does not agree with the definitions'
def side_top(A, B):
    k = (B < 0) & (A > 0) & (A + 2 * B < 0); return np.maximum(np.maximum(A + B, 0), np.where(k, -A * A / np.where(k, 4 * B, 1.), 0))
def qmax(c):
    """doubles: number >= max q - 1e-14 sc"""
    A1, A2, B1, M, B2, G1, G2 = c; A1 = A1 + np.maximum(G1, 0); B1 = B1 + np.minimum(G1, 0); A2 = A2 + np.maximum(G2, 0); B2 = B2 + np.minimum(G2, 0); o = np.maximum(np.maximum(side_top(A1, B1), side_top(A2, B2)), np.maximum(A2 + B2 + side_top(A1 + M, B1), A1 + B1 + side_top(A2 + M, B2)))
    k = (B1 < 0) & (B2 < 0)
    if k.any():
        a1, a2, b1, m, b2 = (z[k].copy() for z in (A1, A2, B1, M, B2)); sc_ = np.maximum.reduce([abs(z) for z in (a1, a2, b1, m, b2)]); D = 4 * b1 * b2 - m * m; l = abs(D) <= 1e-7 * sc_ ** 2; d = 1e-5 * sc_[l]; a1[l] += d; b1[l] -= d; a2[l] += d; b2[l] -= d; D = 4 * b1 * b2 - m * m; p = D > 0; q = np.where(l, np.maximum(np.maximum(side_top(a1, b1), side_top(a2, b2)), np.maximum(a2 + b2 + side_top(a1 + m, b1), a1 + b1 + side_top(a2 + m, b2))), 0.); ad = np.where(l, 1e-9 * sc_, 0.)[p]; a1, a2, b1, m, b2, D = (z[p] for z in (a1, a2, b1, m, b2, D)); t = (m * a2 - 2 * b2 * a1) / D; r = (m * a1 - 2 * b1 * a2) / D; ins = (t > -1e-6) & (t < 1 + 1e-6) & (r > -1e-6) & (r < 1 + 1e-6); q[p] = np.maximum(q[p], np.where(ins, a1 * t + a2 * r + b1 * t * t + m * t * r + b2 * r * r + ad, 0)); o[k] = np.maximum(o[k], q)
    return o
def nonpos(c):
    """whole numbers: q <= 0 on the whole square, for every coefficient"""
    A1, A2, B1, M, B2, G1, G2 = c; A1 = A1 + np.maximum(G1, 0); B1 = B1 + np.minimum(G1, 0); A2 = A2 + np.maximum(G2, 0); B2 = B2 + np.minimum(G2, 0)
    for z, a, b in ((0, A1, B1), (0, A2, B2), (A2 + B2, A1 + M, B1), (A1 + B1, A2 + M, B2)):
        if not ((z <= 0) & (z + a + b <= 0)).all(): return False
        k = (b < 0) & (a > 0) & (a + 2 * b < 0)
        if k.any() and not ((4 * b * z - a * a >= 0) | ~k).all(): return False                              # z - a^2/(4b) <= 0
    D = 4 * B1 * B2 - M * M; t = M * A2 - 2 * B2 * A1; r = M * A1 - 2 * B1 * A2; k = (B1 < 0) & (B2 < 0) & (D > 0) & (t > 0) & (t < D) & (r > 0) & (r < D); return not (k & (A1 * t + A2 * r > 0)).any()
def fhalve(T, ax):
    T = np.moveaxis(T, ax, 0); n = len(T) - 1; L = np.empty_like(T); R = np.empty_like(T); b = T
    for k in range(n + 1):
        L[k] = b[0]; R[n - k] = b[-1]; b = .5 * (b[:-1] + b[1:])
    return np.moveaxis(L, 0, ax), np.moveaxis(R, 0, ax)
def run(I, lim=60000):
    deg = [d - 1 for d in I.shape[1:]]; big = [max(1, int(abs(t).max())) for t in I]; F0 = np.array([[float(Q(int(c), big[0])) for c in t.ravel()] for t in I]).reshape(I.shape); F = abs(F0).reshape(len(I), -1).max(1); mar = 1e-12 * F[:15].sum(); m1 = 1e-12 * F[15]; keep = {(): I}; n = 0; way = [0, 0]; st = [(F0, (), [0., 1.] * 4)]; corner = np.ix_(*[(0, -1)] * 4)
    def exact(p):
        if p not in keep:
            q = exact(p[:-1]); h = halve(q, p[-1][0] + 1); keep[p[:-1] + ((p[-1][0], 0),)], keep[p[:-1] + ((p[-1][0], 1),)] = h
            if len(keep) > 90: [keep.pop(k) for k in [k for k in keep if k != () and k != p and p[:len(k)] != k][:45]]
        return keep[p]
    while st:
        T, p, bx = st.pop()
        if bx[4] >= bx[7]: continue
        n += 1
        if n > lim: return False, n, 'too many boxes'
        assert 1 + sum(deg[k] for k, _ in p) < 1000; S = qmax(T[1:8]) + qmax(T[8:15]); LB = T[0] - S
        if (LB > mar).all(): way[0] += 1; continue
        if (T[15] > m1).all() and S.max() <= mar:
            E = exact(p)
            if nonpos(E[1:8]) and nonpos(E[8:15]): way[1] += 1; continue
        if (LB[corner] < -mar).any(): return False, n, 'negative at a corner of the box ' + str(bx)
        G = np.concatenate([T[:15] / max(F[0], 1e-300), LB[None] / F[0]]); w = [abs(np.diff(G, axis=i + 1)).max() * deg[i] if deg[i] else -1 for i in range(4)]; k = int(np.argmax(w)); A, B = fhalve(T, k + 1); m = (bx[2 * k] + bx[2 * k + 1]) / 2; b1, b2 = bx[:], bx[:]; b1[2 * k + 1] = m; b2[2 * k] = m; st += [(B, p + ((k, 1),), b2), (A, p + ((k, 0),), b1)]
    return True, n, 'way 1: %d, way 2 (whole numbers): %d' % tuple(way)
def main():
    ar = sys.argv[1:]; fn = ar.pop(0) if ar and ar[0].endswith('.json') else os.path.join(os.path.dirname(os.path.abspath(__file__)), 'certificate_b.json'); num = [int(z) for z in ar if z.isdigit()]; dm = [z for z in ar if not z.isdigit()]; dm = dm[0] if dm else ''; d = json.load(open(fn)); nd = {k: [Q(str(z)) for z in d['nodes'][k]] for k in ('s', 'mu2', 'mu3')}; P = [(Q(str(p[0])), Q(str(p[1])), [Q(str(z)) for z in p[2]]) for p in d['pieces']]; i0, i1 = num if num else (0, len(P)); random.seed(2)
    fr = all(a < b for a, b in zip(nd['s'], nd['s'][1:])) and all(nd[k][0] >= 0 and all(a <= b for a, b in zip(nd[k], nd[k][1:])) for k in ('mu2', 'mu3')) and P[0][0] == nd['s'][0] and P[-1][1] == nd['s'][-1] and all(p[1] == q[0] for p, q in zip(P, P[1:])) and all(p[0] < p[1] and len(p[2]) == 96 for p in P); good = fr
    print('#', os.path.basename(fn), hashlib.sha256(open(fn, 'rb').read()).hexdigest()[:16], len(P), 'pieces cover [%s, %s], nodes and values rise, mu >= 0:' % (nd['s'][0], nd['s'][-1]), fr, dm, flush=True)
    if dm in ('mu2', 'mu3'): nd[dm] = [z * Q(93, 100) for z in nd[dm]]
    for i in range(i0, i1):
        t0 = time.time(); lo, hi, co = P[i]
        if dm == 'coef': co = co[:]; co[0] *= Q(11, 10)
        m2, m3 = lin(nd, 'mu2', lo, hi), lin(nd, 'mu3', lo, hi); Wb, R, E = build(lo, hi, co, m2, m3); selftest(lo, hi, co, m2, m3, Wb, R); sw = lambda p: {(e[0], e[1], e[3], e[2]): c for e, c in p.items()}; assert sw(Wb) == Wb and all(sw(p) == q for p, q in zip(*R)), 'no mirror symmetry'
        z, zi = zero_part(lo, hi, Wb, E); ps = [Wb] + R[0] + R[1] + [{(e[0], e[1] - 1, e[2], e[3]): c for e, c in Wb.items() if e[1]}]; dg = [max(e[j] for p in ps for e in p) for j in range(4)]; t1 = time.time(); ok, n, info = run(bern(ps, dg)); good &= ok and z
        print('piece %d [%s, %s] %s boxes %d (%s), a = 0: %s %s, degrees %s, polynomial agrees with the definitions, %.0f + %.0f s' % (i, lo, hi, 'OK' if ok and z else 'NOT OK', n, info, z, zi, dg, t1 - t0, time.time() - t1), flush=True)
    print('ALL OK' if good else 'NOT OK', i0, i1, flush=True); return good
if __name__ == '__main__': sys.exit(0 if main() else 1)
