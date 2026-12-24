"""Proposition 5 of proofs/enough.md: for every n >= 1000 and .2 <= H(A) <= 1.71 the bound
log P_A(1) >= .6221 H(A) is enough.

    python from_1000.py

Below H = .4418 by Proposition 4, uniformly in n, with the constants M_k of
../near/zone_all_orders.py. Above by Proposition 4.4 with ../far/need_all_orders.py.
Doubles with a margin. The second program is from_1000_second.py.
"""

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for q in ('near', 'far'):
    sys.path.insert(0, os.path.join(HERE, '..', q))
NEAR = os.path.join(HERE, '..', 'near')
import math, numpy as np, io, contextlib
import zone as Z, zone_all_orders as W
from small_H import rho, root, vrinv
import bound_t as T, need, need_all_orders as A
c = 0.6221
N = 1000
H0 = 0.4418
TOP = 1.71
M = W.Muni(N, Z.loadD(os.path.join(NEAR, 'outer_factor.json')), 40, 5, useD=True)
ks = np.array(sorted(M))
lm = np.array([math.log(M[k]) - Z.S * math.log(2) for k in ks]) + 1e-10


def LU(H, NV=160):
    """L(H) of Proposition 4 for all n >= 1000 at once"""
    r = N / (N - 1)
    a = root(lambda v: r * v * rho(math.sqrt(v)) - H, 0, 4 * H + 1, False)
    V = np.linspace(a, 2 * H, NV + 1)
    v1, v2 = (V[:-1], V[1:])
    z = np.minimum(np.sqrt(v2), vrinv(H / v1, 0.0))
    q = 1.5203 * np.sqrt(v2 / 4) * math.sqrt(901 / 900)
    assert q.max() < 0.9
    rest = 2 * 3 * 30 * (1.5203 * np.sqrt(v2 / 4)) ** 900 / (1 - q)
    t5 = 2 * np.exp(lm[None] + ks[None] / 2 * np.log(v2 / 4)[:, None]).sum(1) + rest
    f = r * v2 / 4 + N / (6 * (N - 2)) * z * v2 + 3 * N ** 4 / math.perm(N, 4) / 64 * v2 ** 2 + t5
    return math.log1p(f.max()) * (1 + 1e-09)


def requirement(K):
    """need(n,K) of Proposition 4.4 for all n >= 1000, the steps in t included"""
    return need.crit(N, K, U=lambda t: A.BU(N, K, t))


if __name__ == '__main__':
    H2 = H0
    n = 0
    worst = 0
    while H2 > 0.2:
        H1 = H2 / 1.002
        q = LU(H2) / H1
        worst = max(worst, q)
        assert q <= c, (H2, q)
        H2 = H1
        n += 1
    print('H from .2 to %.4f: %d cells, largest L(H2)/H1 = %.6f' % (H0, n, worst), flush=True)
    H1 = H0
    n = 0
    worst = 0
    steps = 0
    while H1 < TOP:
        st = 1.002 if H1 < 0.5 else 1.01
        o, k, _ = requirement(H1 * st)
        assert o is not None, H1
        while o > c * H1:
            st = 1 + (st - 1) / 2
            assert st > 1.00001, (H1, o / H1)
            o, k, _ = requirement(H1 * st)
            assert o is not None
        worst = max(worst, o / H1)
        steps = max(steps, k)
        H1 *= st
        n += 1
    print('H from %.4f to %.2f: %d cells, largest need(H2)/H1 = %.6f, at most %d steps in t' % (H0, TOP, n,
        worst, steps), flush=True)
    print('log P >= .6221 H IS ENOUGH FOR EVERY n >= 1000 AND .2 <= H <= 1.71')
