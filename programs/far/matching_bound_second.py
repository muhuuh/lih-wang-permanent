"""Second exact check of the certificate matching_bound.json (Theorem 4.1), written
independently of matching_bound.py.

    python matching_bound_second.py matching_bound.json [first last]

Bernstein coefficients as integers on boxes that are halved until all of them are
positive. The last line must be ALL OK.
"""

import sys, time, hashlib
from math import comb
from fractions import Fraction as Fr
import numpy as np
from sympy import ring, QQ
import second_polynomial as V
R = V.R
s, a, x, y = (V.s, V.a, V.x, V.y)


def lcm_den(ps):
    from math import lcm
    L = 1
    for p in ps:
        for c in p.values():
            L = lcm(L, int(c.denominator))
    return L


def topoly(d):
    # dict (4-exponents) -> ring element
    return R.from_dict({e + (0,) * 8: c for e, c in d.items()}) if d else R(0)


def subst(p, lo, w):
    """coefficients in (t,a,xi,eta) after s = lo + w t, x = (1-a)xi, y = (1-a)eta"""
    out = {}
    for e, c in p.terms():
        i, j, k, l = e[:4]
        c = Fr(int(c.numerator), int(c.denominator))
        for i2 in range(i + 1):
            ci = c * comb(i, i2) * lo ** (i - i2) * w ** i2
            if ci == 0:
                continue
            for j2 in range(k + l + 1):
                key = (i2, j + j2, k, l)
                out[key] = out.get(key, 0) + ci * comb(k + l, j2) * (-1) ** j2
    return {k: v for k, v in out.items() if v != 0}


def bern(p, deg):
    """Bernstein coefficients (exact Fractions, object array) of a dict polynomial, degree raised to deg"""
    T = np.full([n + 1 for n in deg], Fr(0), dtype=object)
    for e, c in p.items():
        T[e] = c
    for ax, n in enumerate(deg):
        T = np.moveaxis(T, ax, 0)
        U = T.copy()
        for k in range(n + 1):
            r = T[0] * Fr(1)
            for i in range(1, k + 1):
                r = r + T[i] * Fr(comb(k, i), comb(n, i))
            U[k] = r
        T = np.moveaxis(U, 0, ax)
    return T


def split(T, ax):
    """halves along axis ax of tensor T (first axis = number of the polynomial); common factor 2^deg"""
    T = np.moveaxis(T, ax, 0)
    n = T.shape[0] - 1
    L = np.empty_like(T)
    Rr = np.empty_like(T)
    b = T
    for k in range(n + 1):
        L[k] = b[0] * (1 << n - k)
        Rr[n - k] = b[n - k] * (1 << n - k)
        if k < n:
            b = b[:-1] + b[1:]
    return (np.moveaxis(L, 0, ax), np.moveaxis(Rr, 0, ax))


def maxima(A, B):
    """upper integer bound of max_{0<=tau<=1} A tau + B tau^2, coefficientwise"""
    M = np.maximum(A + B, 0)
    inner = (B < 0) & (A > 0) & (A < -2 * B)
    if inner.any():
        # A^2/(-4B) rounded up: -(floor(A^2/(4B)))
        Ai = A[inner]
        Bi = B[inner]
        M[inner] = -(Ai * Ai // (4 * Bi))
    return M


def prepare(lo, hi, d, al, be, W0sep=True, WbAB=None):
    Wb, AB = V.build(lo, hi, d, al, be) if WbAB is None else WbAB
    # symmetry row <-> column
    sw = lambda p: {(e[0], e[1], e[3], e[2]): c for e, c in p.items()}
    assert sw(Wb) == Wb and sw(AB[0][0]) == AB[2][0] and (sw(AB[0][1]) == AB[2][1]) and (sw(AB[1][0]) == AB[3][0]) and (sw(AB[1][1]) == AB[3][1]), 'symmetry'
    g = [x, 1 - a - x, y, 1 - a - y]
    w = hi - lo
    ps = [topoly(Wb)]
    for i in range(4):
        ps += [g[i] ** 2 * topoly(AB[i][0]), g[i] ** 3 * topoly(AB[i][1])]
    ps = [subst(p, lo, w) for p in ps]
    W0 = {e: c for e, c in ps[0].items() if e[1] == 0}
    W1 = {(e[0], e[1] - 1, e[2], e[3]): c for e, c in ps[0].items() if e[1] > 0}
    ps.append(W1)
    deg = [max((e[i] for p in ps for e in p)) for i in range(4)]
    used = [0] + [i for i in range(1, 9) if ps[i]] + [9]
    T = [bern(ps[i], deg) for i in range(10)]
    from math import lcm
    L = 1
    for t in T:
        for v in t.ravel():
            L = lcm(L, v.denominator)
    T = np.array([[int(v * L) for v in t.ravel()] for t in T], dtype=object).reshape([10]
        + [n + 1 for n in deg])
    return (T, deg, W0)


def check(T, maxbox=20000, verbose=False):
    """subdivision; returns (ok, boxes, info)"""
    st = [(T, (Fr(0), Fr(1)) * 4)]
    n = 0
    n1 = n2 = 0
    while st:
        T, bx = st.pop()
        if bx[4] >= bx[7]:
            # xi >= eta on the whole box: symmetric to a checked one
            continue
        n += 1
        if n > maxbox:
            return (False, n, ('too many boxes', [float(z) for z in bx]))
        M = [maxima(T[2 * i + 1], T[2 * i + 2]) for i in range(4)]
        S = M[0] + M[1] + M[2] + M[3]
        LB = T[0] - S
        if (LB > 0).all():
            n1 += 1
            continue
        if (T[9] > 0).all() and (S == 0).all():
            n2 += 1
            continue
        # vertices of the box carry true values of min over tau
        for i in (0, -1):
            for j in (0, -1):
                for k in (0, -1):
                    for l in (0, -1):
                        if LB[i, j, k, l] < 0:
                            return (False, n, ('REFUTED at vertex',
                                [str(bx[0 if i == 0 else 1]), str(bx[2 if j == 0 else 3]),
                                str(bx[4 if k == 0 else 5]), str(bx[6 if l == 0 else 7])]))
        F = np.abs(T).max()
        G = (T / F).astype(float) if F else T.astype(float)
        G = np.concatenate([G[:9], (LB / F).astype(float)[None]])
        best = max(range(4), key=lambda ax: (np.abs(np.diff(G, axis=ax + 1)).max() * (G.shape[ax + 1] - 1)
            if G.shape[ax + 1] > 1 else -1) * (1 if ax else 0.7))
        A, B = split(T, best + 1)
        lo, hi = (bx[2 * best], bx[2 * best + 1])
        m = (lo + hi) / 2
        b1 = list(bx)
        b1[2 * best + 1] = m
        b2 = list(bx)
        b2[2 * best] = m
        st.append((B, tuple(b2)))
        st.append((A, tuple(b1)))
    return (True, n, (n1, n2))


def check_W0(lo, hi, d, W0, maxbox=5000):
    """W0 = (1+s){p0 e(x)X^2 + p0 e(y)Y^2 + s[x e(x)+y e(y)-2p0]XY} as an identity; e>0; W0>0 or 4p0^2 e(x)e(y) > s^2[..]^2 on every box"""
    w = hi - lo
    p0 = 1 - s
    def E(X):
        r = R(0)
        for k, (c0, c1) in enumerate(d['E']):
            r += (V.q(c0 - c1 * lo / w) + V.q(c1 / w) * s) * X ** k
        return r
    ex, ey = (1 + E(x), 1 + E(y))
    X, Y = (x - p0, y - p0)
    br = x * ex + y * ey - 2 * p0
    form = (1 + s) * (p0 * ex * X ** 2 + p0 * ey * Y ** 2 + s * br * X * Y)
    sb = lambda p: {k: v for k, v in subst3(p, lo, w).items() if v != 0}
    f = sb(form)
    W0c = {(e[0], 0, e[2], e[3]): c for e, c in W0.items()}
    assert f == W0c, 'identity for W0'
    disc = sb(4 * p0 ** 2 * ex * ey - s ** 2 * br ** 2)
    e1 = sb(ex)
    def ints(ps):
        deg = [max([e[i] for p in ps for e in p] + [0]) for i in range(4)]
        T = [bern(p, deg) for p in ps]
        from math import lcm
        L = 1
        for t in T:
            for v in t.ravel():
                L = lcm(L, v.denominator)
        return np.array([[int(v * L) for v in t.ravel()] for t in T], dtype=object).reshape([len(ps)]
            + [n + 1 for n in deg])
    def run(T, ok):
        st = [T]
        n = 0
        while st:
            T = st.pop()
            n += 1
            if n > maxbox:
                return -1
            if ok(T):
                continue
            F = np.abs(T).max()
            G = (T / F).astype(float)
            best = max(range(4), key=lambda ax: np.abs(np.diff(G, axis=ax + 1)).max()
                if G.shape[ax + 1] > 1 else -1)
            A, B = split(T, best + 1)
            st += [A, B]
        return n
    n1 = run(ints([e1]), lambda T: (T[0] > 0).all())
    n2 = run(ints([f, disc]), lambda T: (T[0] > 0).all() or (T[1] > 0).all())
    return (n1, n2)


def subst3(p, lo, w):
    # s = lo+wt only, no a in p
    out = {}
    for e, c in p.terms():
        i, j, k, l = e[:4]
        assert j == 0
        c = Fr(int(c.numerator), int(c.denominator))
        for i2 in range(i + 1):
            key = (i2, 0, k, l)
            out[key] = out.get(key, 0) + c * comb(i, i2) * lo ** (i - i2) * w ** i2
    return out


if __name__ == '__main__':
    fn = sys.argv[1]
    nodes, vals, P = V.load(fn)
    print('#', fn, 'sha256', hashlib.sha256(open(V.HERE + '/' + fn, 'rb').read()).hexdigest()[:16], 'pieces',
        len(P), flush=True)
    assert P[0][0] == 0 and all((P[i][1] == P[i + 1][0] for i in range(len(P) - 1)))
    print('# pieces cover [0, %s] without gap; nodes %s..%s strictly rising %s, values rising %s' % (P[-1][1],
        nodes[0], nodes[-1], all((p < r for p, r in zip(nodes, nodes[1:]))),
        all((p < r for p, r in zip(vals, vals[1:])))), flush=True)
    i0, i1 = (0, len(P)) if len(sys.argv) < 3 or sys.argv[2] == 'all' else (int(sys.argv[2]),
        int(sys.argv[3]))
    allok = True
    for i in range(i0, i1):
        t0 = time.time()
        lo, hi, d = P[i]
        al, be = V.mu_on(nodes, vals, lo, hi)
        T, deg, W0 = prepare(lo, hi, d, al, be)
        w0 = check_W0(lo, hi, d, W0)
        ok, n, info = check(T)
        ok = ok and min(w0) > 0
        allok &= ok
        print(i, str(lo), str(hi), 'OK' if ok else 'FAIL', 'boxes', n, info, 'deg', deg, 'W0 boxes', w0,
            '%.1fs' % (time.time() - t0), flush=True)
    print('ALL OK' if allok else 'NOT ALL OK', i0, i1, flush=True)
