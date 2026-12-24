"""Second program for Proposition 5 of proofs/enough.md, written independently.

    python from_1000_second.py

It uses its own constants for the degrees from 5 on (outer_factor_second.json, other
interpolation nodes) and the second program of part 4, with other cells and another
quadrature. Doubles with a margin.
"""

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for q in ('near', 'far'):
    sys.path.insert(0, os.path.join(HERE, '..', q))
NEAR = os.path.join(HERE, '..', 'near')
import json, math, numpy as np
import second_bound as C, second_all_orders as V
c = 0.6221
n0 = 1000
H0 = 0.444
KM = 26
D = json.load(open(os.path.join(HERE, 'outer_factor_second.json')))['D']
KD = 60


def lDbig(k):
    return math.lgamma(k + 1) + k / 2 * math.log(1.4 * math.e / k)


def lD(k):
    return min(math.log(D[k]), lDbig(k)) if k <= KD else lDbig(k)


def f(k, n):
    u = k / n
    return 1 + (1 / u - 1) * math.log1p(-u) if u < 1 else 1.0


def lcllc(k, n):
    return 0.5 * (n * math.log(n) - k * math.log(k) - ((n - k) * math.log(n - k) if n > k else 0))


def la(n, k):
    return sum((-math.log1p(-j / n) for j in range(k)))


def Lall(N, pieces=16, nod=600):
    # sup over n>=N, all m, of |e_k(u_{n,m})|, k<=KM
    x = np.cos((2 * np.arange(nod) + 1) * math.pi / (2 * nod))
    best = np.zeros(KM + 1)
    for m in range(1, 144):
        qm = min(m / N, 0.5)
        for p in range(pieces):
            lo, hi = (qm * p / pieces, qm * (p + 1) / pieces)
            q = (lo + hi) / 2 + (hi - lo) / 2 * x
            # g_k = k! G_k
            g = [np.ones(nod), np.zeros(nod)]
            for k in range(2, KM + 1):
                g.append(-(k - 1) * (1 - 2 * q) * g[k - 1] - (k - 1) * (m - (k - 2) * q) * (1 - q) * g[k - 2])
            for k in range(2, KM + 1):
                M = np.abs(g[k]).max() / math.cos(k * math.pi / (2 * nod))
                best[k] = max(best[k], M / math.factorial(k) / (m * (1 - hi)) ** (k / 2))
    e = [1.0, 0.0]
    for k in range(2, KM + 1):
        e.append(((k - 1) * e[k - 1] / 12 + e[k - 2]) / k)
    return np.maximum(best, np.array(e))


def degree_constants(N):
    """numbers c_k with |gamma_k| <= c_k v^(k/2) for all n >= N"""
    L = Lall(N)
    c = {}
    for k in range(5, 900):
        b = max(math.log(3 * math.sqrt(k)) + k / 2 * (math.log(1.4) + f(k, max(N, 1.4 * k))), lcllc(k,
            1.4 * k) if N < 1.4 * k else -1000000000.0)
        lL = k / 2 * (1 - math.log(k))
        if k <= 26:
            lL = min(lL, math.log(L[k]))
        if k <= KD and k <= N:
            b = min(b, la(N, k) + lL + lD(k))
        if b >= 600:
            break
        c[k] = math.exp(b)
    return c


def rho(y):
    return 0.5 + y / 6 + y * y / 12 if abs(y) < 0.0001 else (y + (1
        - y) * math.log1p(-y)) / y ** 2 if y < 1 else 1.0


def rinv(x):
    if x >= 1:
        return 1.0
    a, b = (-0.9, 1.0)
    for _ in range(80):
        m = (a + b) / 2
        if rho(m) < x:
            a = m
        else:
            b = m
    return b


def T5(v):
    w = v / 4
    s = sum((2 * ck[k] * w ** (k / 2) for k in ks))
    K = ks[-1] + 1
    q = 1.5203 * math.sqrt(w) * math.sqrt((K + 1) / K)
    assert q < 1
    return s + 2 * 3 * math.sqrt(K) * (1.5203 * math.sqrt(w)) ** K / (1 - q)


r = 1000 / 999
a4 = 1000 ** 4 / (1000 * 999 * 998 * 997)


def L(H, N=500):
    # v <= 2H; v must satisfy H <= r v rho(min(1, sqrt v)); below that the z bound sqrt v cannot reach H
    lo, hi = (0, 2 * H)
    for _ in range(80):
        m = (lo + hi) / 2
        if r * m * rho(min(1, math.sqrt(m))) < H:
            lo = m
        else:
            hi = m
    v = np.linspace(lo, 2 * H, N + 1)
    best = 0
    for v1, v2 in zip(v[:-1], v[1:]):
        z = min(1, math.sqrt(v2), rinv(H / v1))
        best = max(best, r * v2 / 4 + 1000 / (6 * 998) * v2 * max(z, 0) + 3 * a4 / 64 * v2 * v2 + T5(v2))
    return math.log1p(best) * (1 + 1e-09)


if __name__ == '__main__':
    pr = C.from_cert(os.path.join(HERE, '..', 'far', 'matching_bound.json'))
    U = V.Unif(pr, n0)
    need = lambda K: math.log1p(2 * math.expm1(U(K)) * (1 + 1e-05))
    def descent(K):
        """the steps in t of Proposition 4.4"""
        R = 2 * math.expm1(U(K)) * (1 + 1e-05)
        t = 0.5
        goal = min(1, math.sqrt(C.Z0 / (2 * K))) / 2
        k = 0
        while t > goal:
            t1 = math.expm1(V.Unif(pr, n0, t=t)(K)) / R
            k += 1
            if not t1 < t * (1 - 1e-06) or k > 60:
                return None
            t = t1
        return k
    ck = degree_constants(n0)
    ks = sorted(ck)
    H2 = H0
    n = 0
    w = 0
    while H2 > 0.2:
        H1 = H2 / 1.0015
        x = L(H2) / H1
        w = max(w, x)
        assert x <= c, (H2, x)
        H2 = H1
        n += 1
    print('H from .2 to %.3f: %d cells, largest L(H2)/H1 = %.6f' % (H0, n, w), flush=True)
    H1 = H0
    st = 1.0005
    cells = 0
    worst = 0
    while H1 < 1.71:
        while True:
            K = min(H1 * st, 1.7101)
            q = need(K) / H1
            if q <= c:
                break
            st = 1 + (st - 1) / 1.5
            assert st > 1 + 1e-05, H1
        k = descent(K)
        assert k is not None, K
        worst = max(worst, q)
        H1 = K
        cells += 1
        st = 1 + (st - 1) * 1.4
    print('H from %.3f to 1.71: %d cells, largest need(H2)/H1 = %.6f, the steps in t arrive in every cell' % (H0, cells, worst), flush=True)
    print('log P >= .6221 H IS ENOUGH FOR EVERY n >= 1000 AND .2 <= H <= 1.71')
