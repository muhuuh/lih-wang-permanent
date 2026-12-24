"""First exact check of the certificate matching_bound.json (Theorem 4.1).

    python matching_bound.py matching_bound.json

W = W_b - sum_i (A_i tau_i + B_i tau_i^2) with four numbers tau_i in [0,1], which stand
for the other entries of the row and of the column. A box is accepted if all integer
Bernstein coefficients of the lower bound are positive, or if this holds for W_1, where
W_b = W_0 + a W_1 and W_0 >= 0 is shown first. A run in floating point only proposes the
boxes, every decision is repeated with integers. The last line must say RESULT True.
"""

import sys, json, time
import numpy as np
from fractions import Fraction as Q
from math import comb, lcm
from polynomials import R, s, a, X, Y, p0, q, bern, check
import mu as MU


def mupoly(lo, hi):
    for i in range(len(MU.S) - 1):
        l, h = (MU.S[i], MU.S[i + 1])
        if l <= lo and hi <= h:
            be = (MU.M[i + 1] - MU.M[i]) / (h * h - l * l)
            return q(MU.M[i] - be * l * l) + q(be) * s ** 2
    raise ValueError('piece crosses a node of mu')


def at(L, v):
    r = R(0)
    for c in reversed(L):
        r = r * v + c
    return r


def build(lo, hi, co, dg):
    t = (s - q(lo)) * q(1 / (hi - lo))
    it = iter(co)
    Fs = [[(lambda c0, c1: q(c0) + q(c1) * t)(next(it), next(it)) for _ in range(d + 1)] for d in dg]
    E, F2, F3, H2, H3, P2, P3, Q2, Q3 = Fs
    os_ = 1 + s
    x = (1 - a) * X
    y = (1 - a) * Y
    N = lambda v: p0 ** 2 + s * v
    mp = mupoly(lo, hi)
    def line(u, w):
        # value with S2=S3=C2=C3=0 of p0^4 (1+s)^2 * sum weight*psi/a ; and the four slopes divided by
        # s^2
        f = u + a
        Ef = at(E, f)
        Eu = at(E, u)
        V = lambda L: (at(L, f), at(L, u))
        f2, u2 = V(F2)
        f3, u3 = V(F3)
        h2, k2 = V(H2)
        h3, k3 = V(H3)
        pf2, pu2 = V(P2)
        pf3, pu3 = V(P3)
        qf2, qu2 = V(Q2)
        qf3, qu3 = V(Q3)
        L0 = p0 ** 2 * (os_ ** 2 * s * f + (1 - f) * (s * os_ * N(f) + s ** 2 * os_ * (f - p0) * Ef)
            + s ** 2 * ((1 - f) * (a ** 2 * f2 + a ** 3 * f3) + pf2 * (a - a ** 2) + pf3 * (a ** 2
            - a ** 3)))
        L0 += s * w * (os_ ** 2 * s * u - u * (s * os_ * N(u) + s ** 2 * os_ * (u - p0) * Eu)
            + s ** 2 * (-u * (a ** 2 * k2 + a ** 3 * k3) + qu2 * (a - a ** 2) + qu3 * (a ** 2 - a ** 3)))
        sl = lambda ff, fu, gf, gu: p0 ** 2 * ((1 - f) * ff - gf) - s * w * (u * fu + gu)
        return (L0, sl(f2, u2, pf2, pu2), sl(f3, u3, pf3, pu3), sl(h2, k2, qf2, qu2), sl(h3, k3, qf3, qu3))
    lr = line(x, y)
    lc = line(y, x)
    Z = s * p0 ** 2 * a + N(x) * N(y)
    eta = sum((a ** (k - 1) * q(Q(1, k * (k - 1))) for k in range(2, 9)), R(0))
    T = Z * (2 * s * os_ ** 2 + 4 * s ** 2 * mp * eta) - lr[0] - lc[0]
    Wb, r = divmod(T, s ** 2)
    assert r == 0
    cx = (1 - a) * (1 - X)
    cy = (1 - a) * (1 - Y)
    AB = [(lr[1] * x ** 2, lr[2] * x ** 3), (lr[3] * cx ** 2, lr[4] * cx ** 3), (lc[1] * y ** 2,
        lc[2] * y ** 3), (lc[3] * cy ** 2, lc[4] * cy ** 3)]
    W0 = R({k: v for k, v in Wb.items() if k[1] == 0})
    W1, r = divmod(Wb - W0, a)
    assert r == 0
    ex = 1 + at(E, X)
    ey = 1 + at(E, Y)
    xi = X - p0
    et = Y - p0
    B = s * (X * ex + Y * ey - 2 * p0)
    assert W0 == (1 + s) * (p0 * ex * xi ** 2 + p0 * ey * et ** 2 + B * xi * et)
    return (Wb, W0, W1, AB, ex, 4 * p0 ** 2 * ex * ey - B ** 2)


def tens(polys, lo, hi):
    # common degrees, common positive integer factor
    n = [max((max((k[i] for k in p), default=0) for p in polys)) for i in range(4)]
    D = lcm(*[int(v.denominator) for p in polys for v in p.values()])
    T = np.zeros([len(polys)] + [m + 1 for m in n], dtype=object)
    for j, p in enumerate(polys):
        for k, v in p.items():
            T[(j,) + k] = int(v.numerator) * (D // int(v.denominator))
    for i in range(4):
        m = n[i]
        l = Q(lo[i])
        w = Q(hi[i]) - l
        M = [[sum((Q(comb(k, j)) * l ** (k - j) * w ** j * Q(comb(r, j), comb(m, j)) for j in range(min(k, r)
            + 1))) for k in range(m + 1)] for r in range(m + 1)]
        d = lcm(*[v.denominator for r in M for v in r])
        M = np.array([[int(v * d) for v in r] for r in M], dtype=object)
        T = np.moveaxis(np.tensordot(M, T, axes=(1, i + 1)), 0, i + 1)
    return T


def split(T, ax, exact):
    A = np.moveaxis(T, ax + 1, 0)
    m = A.shape[0] - 1
    l = [None] * (m + 1)
    r = [None] * (m + 1)
    C = A
    if exact:
        l[0] = A[0] << m
        r[m] = A[m] << m
        for k in range(1, m + 1):
            C = C[:-1] + C[1:]
            l[k] = C[0] << m - k
            r[m - k] = C[-1] << m - k
    else:
        l[0] = A[0]
        r[m] = A[m]
        for k in range(1, m + 1):
            C = 0.5 * (C[:-1] + C[1:])
            l[k] = C[0]
            r[m - k] = C[-1]
    return (np.moveaxis(np.stack(l), 0, ax + 1), np.moveaxis(np.stack(r), 0, ax + 1))


def qmaxf(A, B):
    with np.errstate(divide='ignore', invalid='ignore'):
        v = np.where((B < 0) & (A > 0) & (A < -2 * B), A * A / (-4 * B), 0)
    return np.maximum(np.maximum(A + B, 0), v)


def testf(T, eps):
    qs = sum((qmaxf(T[2 + 2 * i], T[3 + 2 * i]) for i in range(4)))
    T1 = T[0] - qs
    if T1.min() > eps:
        return (1, T1)
    if qs.max() <= 0 and T[1].min() > eps:
        return (2, T1)
    return (0, T1)


def testx(T, kind):
    if kind == 2:
        return all(((T[2 + 2 * i] <= 0).all() and (T[2 + 2 * i] + T[3 + 2 * i] <= 0).all()
            for i in range(4))) and (T[1] > 0).all()
    S = T[0].copy()
    for i in range(4):
        A = T[2 + 2 * i]
        B = T[3 + 2 * i]
        m = np.maximum(A + B, 0)
        I = (B < 0) & (A > 0) & (A < -2 * B)
        if I.any():
            m = m.copy()
            m[I] = np.maximum(m[I], A[I] * A[I] // (-4 * B[I]) + 1)
        S = S - m
    return (S > 0).all()


def tree(T, exact=False, plan=None, maxbox=6000, eps=1e-12):
    # float run: returns (status, number of boxes, plan); the plan (dict path -> axis or accept kind) is
    # then replayed in integers
    if not exact:
        sc = float(max((abs(v) for v in T[0].flat)))
        T = (T / sc).astype(float) if T.dtype != object else np.array([float(Q(int(v), int(sc))) if v else 0.0
            for v in T.flat]).reshape(T.shape)
    st = [('', T, [[0.0, 1.0]] * 4)]
    cnt = 0
    new = {}
    while st:
        path, A, bx = st.pop()
        cnt += 1
        if bx[2][0] >= bx[3][1]:
            new[path] = 'sym'
            continue
        if exact:
            k = plan[path]
            if isinstance(k, tuple):
                if not testx(A, k[1]):
                    return ('EXACT TEST FAILS at ' + str(bx), cnt, None)
                continue
            ax = k
        else:
            k, T1 = testf(A, eps)
            if k:
                new[path] = ('acc', k)
                continue
            c = A[0][np.ix_(*[[0, -1]] * 4)] - sum((qmaxf(A[2 + 2 * i], A[3 + 2 * i])[np.ix_(*[[0, -1]] * 4)]
                for i in range(4)))
            if c.min() < -1e-13:
                return ('REFUTED at ' + str([bx[i][j] for i, j in enumerate(np.unravel_index(int(c.argmin()),
                    c.shape))]), cnt, None)
            if cnt > maxbox:
                return ('UNDECIDED at ' + str(bx), cnt, None)
            v = [0.0] * 4
            for B, wt in ((A[0], 1.0), (A[1], 0.3), (T1 - A[0], 1.0)):
                for i in range(4):
                    if B.shape[i] > 2:
                        v[i] += wt * float(np.abs(np.diff(B, 2, axis=i)).max()) * B.shape[i] ** 2
                    if B.shape[i] > 1 and wt == 1.0:
                        v[i] += 0.3 * float(np.abs(np.diff(B, axis=i)).max()) * B.shape[i]
            ax = int(np.argmax([v[i] if bx[i][1] - bx[i][0] > 2 ** (-12) else 0 for i in range(4)]))
            new[path] = ax
        l, r = split(A, ax, exact)
        mid = (bx[ax][0] + bx[ax][1]) / 2
        for sd, h in (('0', l), ('1', r)):
            nb = [list(e) for e in bx]
            nb[ax][1 - int(sd)] = mid
            st.append((path + sd, h, nb))
    return ('OK', cnt, new)


def piece(lo, hi, co, dg, exact=True, maxbox=6000):
    Wb, W0, W1, AB, ex, ds = build(lo, hi, co, dg)
    L = [lo, Q(0), Q(0), Q(0)]
    H = [hi, Q(1), Q(1), Q(1)]
    bx = [[lo, hi]] + [[Q(0), Q(1)]] * 3
    b = lambda p: bern(p, L, H)
    out = [('e>0',) + check([(b(ex),)], 0, bx, 3000), ('W0>=0',) + check([(b(W0),), (b(ds),)], 0, bx, 3000)]
    if any((o[1] != 'OK' for o in out)):
        return (False, out)
    T = tens([Wb, W1] + [p for ab in AB for p in ab], L, H)
    r = tree(T, maxbox=maxbox)
    out.append(('float', r[0], r[1]))
    if r[0] != 'OK':
        return (False, out)
    if exact:
        e = tree(T, True, r[2])
        out.append(('exact', e[0], e[1]))
        return (e[0] == 'OK', out)
    return (None, out)


def load(fn):
    J = json.load(open(fn))
    return (J['dg'], [(Q(str(l)), Q(str(h)), [Q(round(c * 10000), 10000) for c in v]) for l, h,
        v in J['pieces']])


if __name__ == '__main__':
    dg, P = load(sys.argv[1])
    mode = sys.argv[2] if len(sys.argv) > 2 else 'exact'
    good = True
    e = P[0][0]
    gap = False
    for lo, hi, co in P:
        t = time.time()
        ok, o = piece(lo, hi, co, dg, mode == 'exact')
        good &= bool(ok) if mode == 'exact' else ok is None
        gap |= lo > e
        e = max(e, hi)
        print(float(lo), float(hi), 'EXACT OK' if ok else 'float ok' if ok is None else 'NOT', o,
            '%.1fs' % (time.time() - t), flush=True)
    print('cover [%s,%s] gap %s RESULT %s (%s)' % (P[0][0], e, gap, good, mode))
