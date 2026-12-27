"""First check of certificate_b.json (Theorem 12.9, sixteen functions, 1/4 <= s <= 13/20), with integers.

    python certificate_b.py                 all pieces
    python certificate_b.py FILE [first last]

The frame is the one of ../far/matching_bound.py and certificate_a.py. New: the functions of a row are quadratic in the sums of squares of its free and
its covered entries. So the largest value of a quadratic form on the unit square is needed for every Bernstein coefficient (Lemma 12.10).
A run in floating point only proposes the boxes, every decision is repeated with integers. The last line must say RESULT True.
"""
import sys
import numpy as np
from fractions import Fraction as Q
from certificate_a import target, at_zero, main
from matching_bound import at, tens, split
from polynomials import R, s, a, X, Y, p0, q, bern, check
# a function (i,j,k,l,e,w): S_2^i C_2^j S_3^k C_3^l ([b is of kind w] b^e - M_(e,w)), kind 0 free, 1 covered; the first one has the factor (1+s)(X-p0)
F = [(0, 0, 0, 0, 0, 0), (1, 0, 0, 0, 0, 0), (0, 1, 0, 0, 0, 0), (2, 0, 0, 0, 0, 0), (1, 1, 0, 0, 0, 0), (0, 2, 0, 0, 0, 0), (0, 0, 1, 0, 0, 0), (0, 0, 0, 1, 0, 0)] + [(i, j, 0, 0, 1, w) for i, j in ((0, 0), (1, 0), (0, 1)) for w in (0, 1)] + [(0, 0, 0, 0, 2, w) for w in (0, 1)]
KEYS = [(1, 0, 0, 0), (0, 1, 0, 0), (2, 0, 0, 0), (1, 1, 0, 0), (0, 2, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]                 # S, C, S^2, SC, C^2, S3, C3
def mul(A, B):
    o = {}
    for x, u in A.items():
        for y, v in B.items(): k = tuple(p + r for p, r in zip(x, y)); o[k] = o.get(k, R(0)) + u * v
    return o
def add(A, B, f=1):
    o = dict(A)
    for k, v in B.items(): o[k] = o.get(k, R(0)) + f * v
    return o
ONE = (0, 0, 0, 0); V = [{k: R(1)} for k in ((1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))]
def psi(ft, cov, x):
    """phi_f(a) m_f for the entry a; x = mass of the free entries of the row (with a if it is free); a polynomial in the sums S, C, S3, C3 of the OTHER entries"""
    i, j, k, l, e, w = ft; S, C, S3, C3 = V
    if cov: C, C3 = add(C, {ONE: a ** 2}), add(C3, {ONE: a ** 3})
    else: S, S3 = add(S, {ONE: a ** 2}), add(S3, {ONE: a ** 3})
    me = (({ONE: x}, S, S3), ({ONE: 1 - x}, C, C3))[w][e]; o = add({ONE: a ** e if w == cov else R(0)}, me, -1)
    for z, n in ((S, i), (C, j), (S3, k), (C3, l)):
        for _ in range(n): o = mul(o, z)
    return o
def build(lo, hi, co, dg):
    """W_b, W_0, W_1, the 7 coefficients of the row and of the column (Lemma 12.10), e and the discriminant"""
    t = (s - q(lo)) * q(1 / (hi - lo)); it = iter(co); P = [[(lambda c0, c1: q(c0) + q(c1) * t)(next(it), next(it)) for _ in range(dg + 1)] for _ in F]; os_ = 1 + s; x = (1 - a) * X; y = (1 - a) * Y; N = lambda v: p0 ** 2 + s * v
    def line(u, w):
        f = u + a; L = {ONE: p0 ** 2 * (os_ ** 2 * s * f + (1 - f) * s * os_ * N(f)) + s * w * (os_ ** 2 * s * u - u * s * os_ * N(u))}
        for n, (ft, p) in enumerate(zip(F, P)):
            pf, pu = at(p, f), at(p, u)
            if n == 0: pf, pu = pf * (f - p0) * os_, pu * (u - p0) * os_
            L = add(L, mul({ONE: p0 ** 2 * s ** 2 * pf}, psi(ft, 0, f))); L = add(L, mul({ONE: s * w * s ** 2 * pu}, psi(ft, 1, u)))
        return L
    lr, lc = line(x, y), line(y, x); Z = s * p0 ** 2 * a + N(x) * N(y); Wb, r = divmod(Z * (2 * s * os_ ** 2 + 4 * s ** 2 * target(lo, hi)) - lr[ONE] - lc[ONE], s ** 2); assert r == 0; W0, W1, e, ds = at_zero(Wb, P[0]); G = []
    for L, u, c in ((lr, x, (1 - a) * (1 - X)), (lc, y, (1 - a) * (1 - Y))):
        assert all(k in KEYS or k == ONE or v == 0 for k, v in L.items())
        for k, z in zip(KEYS, (u ** 2, c ** 2, u ** 4, u ** 2 * c ** 2, c ** 4, u ** 3, c ** 3)): v, r = divmod(L.get(k, R(0)) * z, s ** 2); assert r == 0; G.append(v)
    return Wb, W0, W1, G, e, ds
# largest value of A1 t + A2 r + B1 t^2 + M t r + B2 r^2 + G1 z + G2 y for t, r in [0,1], z between t^2 and t, y between r^2 and r
def forms(T, i): A1, A2, B1, M, B2, G1, G2 = T[2 + 7 * i:9 + 7 * i]; P = lambda v: np.maximum(v, 0); return A1 + P(G1), A2 + P(G2), B1 - P(-G1), M, B2 - P(-G2)
def q1f(A, B):
    with np.errstate(divide='ignore', invalid='ignore'): v = np.where((B < 0) & (A > 0) & (A < -2 * B), A * A / (-4 * B), 0)
    return np.maximum(np.maximum(A + B, 0), v)
def qmaxf(A1, A2, B1, M, B2):
    m = np.maximum(np.maximum(q1f(A1, B1), A2 + B2 + q1f(A1 + M, B1)), np.maximum(q1f(A2, B2), A1 + B1 + q1f(A2 + M, B2))); D = 4 * B1 * B2 - M * M; ok = (B1 < 0) & (B2 < 0) & (D > 0); d = np.where(ok, D, 1); t = (M * A2 - 2 * B2 * A1) / d; r = (M * A1 - 2 * B1 * A2) / d; ok &= (t > 0) & (t < 1) & (r > 0) & (r < 1); return np.where(ok, np.maximum(m, (A1 * t + A2 * r) / 2), m)
def q1x(A, B):
    m = np.maximum(A + B, 0); I = (B < 0) & (A > 0) & (A < -2 * B)
    if I.any(): m = m.copy(); m[I] = np.maximum(m[I], A[I] * A[I] // (-4 * B[I]) + 1)
    return m
def qmaxx(A1, A2, B1, M, B2):
    """integer upper bound (exact value rounded up)"""
    m = np.maximum(np.maximum(q1x(A1, B1), A2 + B2 + q1x(A1 + M, B1)), np.maximum(q1x(A2, B2), A1 + B1 + q1x(A2 + M, B2))); D = 4 * B1 * B2 - M * M; nt = M * A2 - 2 * B2 * A1; nr = M * A1 - 2 * B1 * A2; I = ((B1 < 0) & (B2 < 0) & (D > 0) & (nt > 0) & (nr > 0)); I &= (nt < D) & (nr < D)
    if I.any(): m = m.copy(); m[I] = np.maximum(m[I], (A1[I] * nt[I] + A2[I] * nr[I]) // (2 * D[I]) + 1)
    return m
def testf(T, eps):
    qs = qmaxf(*forms(T, 0)) + qmaxf(*forms(T, 1)); T1 = T[0] - qs
    if T1.min() > eps: return 1, T1
    if qs.max() <= 0 and T[1].min() > eps: return 2, T1
    return 0, T1
def testx(T, kind):
    if kind == 2: return all((qmaxx(*forms(T, i)) <= 0).all() for i in (0, 1)) and (T[1] > 0).all()
    return (T[0] - qmaxx(*forms(T, 0)) - qmaxx(*forms(T, 1)) > 0).all()
def tree(T, exact=False, plan=None, maxbox=6000, eps=1e-12):
    if not exact: sc = float(max(abs(v) for v in T[0].flat)); T = np.array([float(Q(int(v), int(sc))) if v else 0. for v in T.flat]).reshape(T.shape)
    st = [('', T, [[0., 1.]] * 4)]; cnt = 0; new = {}
    while st:
        path, A, bx = st.pop(); cnt += 1
        if bx[2][0] >= bx[3][1]: new[path] = 'sym'; continue                       # X >= Y on the box: covered by the symmetry X <-> Y
        if exact:
            k = plan[path]
            if isinstance(k, tuple):
                if not testx(A, k[1]): return 'EXACT TEST FAILS at ' + str(bx), cnt, None
                continue
            ax = k
        else:
            k, T1 = testf(A, eps)
            if k: new[path] = ('acc', k); continue
            I = np.ix_(*[[0, -1]] * 4); c = T1[I]
            if c.min() < -1e-13: return 'REFUTED at ' + str([bx[i][j] for i, j in enumerate(np.unravel_index(int(c.argmin()), c.shape))]), cnt, None
            if cnt > maxbox: return 'UNDECIDED at ' + str(bx), cnt, None
            v = [0.] * 4
            for B, wt in ((A[0], 1.), (A[1], .3), (T1 - A[0], 1.)):
                for i in range(4):
                    if B.shape[i] > 2: v[i] += wt * float(np.abs(np.diff(B, 2, axis=i)).max()) * B.shape[i] ** 2
                    if B.shape[i] > 1 and wt == 1.: v[i] += .3 * float(np.abs(np.diff(B, axis=i)).max()) * B.shape[i]
            ax = int(np.argmax([v[i] if bx[i][1] - bx[i][0] > 2 ** -12 else 0 for i in range(4)])); new[path] = ax
        l, r = split(A, ax, exact); mid = (bx[ax][0] + bx[ax][1]) / 2
        for sd, h in (('0', l), ('1', r)): nb = [list(e) for e in bx]; nb[ax][1 - int(sd)] = mid; st.append((path + sd, h, nb))
    return 'OK', cnt, new
def piece(lo, hi, co, dg):
    Wb, W0, W1, G, e, ds = build(lo, hi, co, dg); L = [lo, Q(0), Q(0), Q(0)]; H = [hi, Q(1), Q(1), Q(1)]; bx = [[lo, hi]] + [[Q(0), Q(1)]] * 3; b = lambda p: bern(p, L, H); out = [('e>0',) + check([(b(e),)], 0, bx, 3000), ('W0>=0',) + check([(b(W0),), (b(ds),)], 0, bx, 3000)]
    if any(o[1] != 'OK' for o in out): return False, out
    T = tens([Wb, W1] + G, L, H); r = tree(T); out.append(('float', r[0], r[1]))
    if r[0] != 'OK': return False, out
    r = tree(T, True, r[2]); out.append(('exact', r[0], r[1])); return r[0] == 'OK', out
if __name__ == '__main__': sys.exit(0 if main(piece, 'certificate_b.json') else 1)
