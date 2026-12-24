"""The table of section 3 of proofs/enough.md, with fractions.

    python half.py

For n >= N and ||A-J||^2 <= V the program finds the smallest c in steps of .001 for which
the right side of Proposition 2 is negative for all x. The constants M_k for the degrees
from 5 on come from ../near/zone_all_orders.py. The printed table must not be smaller.
"""

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for q in ('near', 'far'):
    sys.path.insert(0, os.path.join(HERE, '..', q))
NEAR = os.path.join(HERE, '..', 'near')
from fractions import Fraction as F
from zone import S, loadD, sq
from zone_all_orders import Muni


def up(q):
    """rational upper bound of sqrt(q)"""
    q = F(q)
    return F(sq(q.numerator, q.denominator), 1 << S)


def constants(N):
    """upper bounds M_k with |gamma_k(B)| <= M_k v^(k/2) for every order n >= N"""
    M = Muni(N, loadD(os.path.join(NEAR, 'outer_factor.json')), 40, k0=5, useD=True)
    return {k: F(m, 1 << S) for k, m in M.items()}


def rest5(M, V):
    """D = (1/2) sum_{k>=5} M_k (sqrt(V)/2)^(k-2)"""
    x = V / 4
    r = up(x)
    KE = max(M) + 1
    p2 = F(15203, 10000)
    s = F(0)
    q = p2 * r * F(KE + 1, KE)
    assert q < 1
    for k in sorted(M, reverse=True):
        s = F(-(-((s * r + M[k]) * (1 << S)) // 1), 1 << S)
    k0 = min(M)
    assert k0 == 5
    # beyond KE: |gamma_k| <= 3 sqrt(k) 1.5203^k v^(k/2)
    end = 3 * up(KE) * p2 ** KE * x ** ((KE - 2) // 2) * (r if KE % 2 else 1) / (1 - q)
    return (s * x * r + end) / 2


def limit(N, V, M):
    """smallest c in thousandths for which the right side of Proposition 2 is negative"""
    a3 = F(N * N, (N - 1) * (N - 2))
    a4 = F(N ** 3, (N - 1) * (N - 2) * (N - 3))
    D = rest5(M, V)
    for z in range(501, 1001):
        c = F(z, 1000)
        u = (a3 - c) / 6
        # the largest value of u x - c x^2/12 on [0, sqrt V]
        x = min(up(V), 6 * u / c)
        if (F(1, 2) - c) / 2 + u * x - c * x * x / 12 + max(F(0), 3 * a4 / 64 - c * c / 8) * V + D < 0:
            return c
    return None


def table():
    """the table of proofs/enough.md, section 3"""
    out = {}
    cols = (40, 60, 80, 100, 151, 1000)
    for l in open(os.path.join(HERE, '..', '..', 'proofs', 'enough.md'), encoding='utf-8'):
        z = [q.strip() for q in l.strip().strip('|').split('|')]
        if len(z) == 7 and z[0].replace('.', '').isdigit():
            for N, q in zip(cols, z[1:]):
                out[N, F(z[0])] = None if q == 'none' else F(q)
    return out


if __name__ == '__main__':
    T = table()
    assert len(T) == 17 * 6
    good = True
    for N in (40, 60, 80, 100, 151, 1000):
        M = constants(N)
        row = []
        for (n, V), want in sorted(T.items()):
            if n != N:
                continue
            c = limit(N, V, M)
            row.append('-' if c is None else '%.3f' % float(c))
            good = good and (want is None or (c is not None and c <= want))
        print('n >=', N, *row, flush=True)
    print('EVERY PRINTED CONSTANT IS ENOUGH' if good else 'FAILURE')
