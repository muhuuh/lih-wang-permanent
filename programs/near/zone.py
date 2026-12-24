"""The orders from 41 on, one order at a time (section 5.5 of part5_near_J.md).

    python zone.py first last

For each order n the program prints the largest v = m/1000 for which the terms of degree
nine and more are smaller than the lower bound for the others. The numbers D_k come from
outer_factor.json. L_(n,k) is computed with integers for all m <= n/2. All roundings are
upward, in units of 2^-240.
"""

import sys, json, gzip
from math import isqrt, comb, factorial as fac, perm
from fractions import Fraction as F
S = 240
ONE = 1 << S
e = F(271829, 100000)


def up(p, q=1):
    return -(-p // q)


def sq(p, q):
    # upper bound of sqrt(p/q)*2^S
    return isqrt((p << 2 * S) // q) + 1


def loadD(f):
    # smaller one of the table and k!(1.4e/k)^(k/2)
    D = [F(int(d), 1 << 64) for d in json.load(open(f))['D']]
    return [d if k < 2 else min(d, F(sq(fac(k) ** 2 * (7 * e.numerator) ** k, (5 * k * e.denominator) ** k),
        ONE)) for k, d in enumerate(D)]


def Lfix(n, K1):
    K1 = min(K1, n)
    best = [0] * (K1 + 1)
    for m in range(1, n // 2 + 1):
        c0, c1 = (1, 0)
        mm = m * (n - m)
        s2 = n * mm
        p = s2
        d = n - 2 * m
        for k in range(2, K1 + 1):
            x = -((k - 1) * d * c1 + mm * (n - k + 2) * c0)
            y = x // k
            assert y * k == x
            c0, c1 = (c1, y)
            p *= s2
            if k >= 5:
                # scale 2^(S+4k): L_110 is about 1e-88, below 2^-240
                q = (y * y << 2 * S + 8 * k) // p + 1
                if q > best[k]:
                    best[k] = q
    return [isqrt(q) + 1 for q in best]


def Mfix(n, D, K1, k0=9):
    K1 = min(K1, len(D) - 1, n)
    L = Lfix(n, K1)
    M = {}
    for k in range(k0, n + 1):
        # CLLC^2=A/B  (0^0=1)
        A, B = (n ** n, k ** k * (n - k) ** (n - k))
        c = sq(A, B)
        num = n ** k * fac(k) ** 2 * A * (7 * e.numerator) ** k
        den = perm(n, k) ** 2 * B * (5 * k * e.denominator) ** k
        c = min(c, sq(num, den))
        if k <= K1:
            c = min(c, up(n ** k * L[k] * D[k].numerator, perm(n, k) * D[k].denominator << 4 * k))
        elif k < len(D):
            # a^2 L^2 <= n^k A/(B (n)_k^2) with the table D_k
            c = min(c, up(sq(n ** k * A << 8 * k, B * perm(n, k) ** 2) * D[k].numerator,
                D[k].denominator << 4 * k))
        M[k] = c
    return M


def tailf(M, v, extra=0):
    # sum M_k v^(k/2-1) , Horner upward ; v Fraction
    r = sq(v.numerator, v.denominator)
    ks = sorted(M, reverse=True)
    acc = extra
    for k in ks:
        acc = (acc * r >> S) + 1 + M[k]
    k0 = ks[-1]
    for _ in range(k0 - 2):
        acc = (acc * r >> S) + 1
    return F(acc, ONE)


def low(n):
    """L(n) from the certificates for all orders from 40 on"""
    assert n >= 40
    a = []
    for j in range(7):
        c = json.load(gzip.open('certificates/n40up_j%d.json.gz' % j, 'rt'))
        assert F(c['v0']) == F(7, 10)
        a.append(F(c['a']))
    d = [((7 - j) * (a[j] if j < 7 else 0) + F(j, 2) * (a[j - 1] if j else 0)) / 7 for j in range(8)]
    return min(d)


def best(M, l, hi=600, ex=None):
    a, b = (0, hi)
    while b - a > 1:
        m = (a + b) // 2
        v = F(m, 1000)
        if tailf(M, v, ex(v) if ex else 0) < l:
            a = m
        else:
            b = m
    return a
if __name__ == '__main__':
    limits = {int(l.split()[0]): F(l.split()[1]) for l in open('limits.txt') if l[0] not in '#\n'}
    D = loadD('outer_factor.json')
    L8 = low(40)
    for n in range(int(sys.argv[1]), int(sys.argv[2]) + 1):
        M = Mfix(n, D, 220)
        m = best(M, L8)
        assert F(m, 1000) >= limits[n]
        print('order', n, 'v up to', m / 1000, 'limits.txt', float(limits[n]), 'higher terms divided by v',
            round(float(tailf(M, F(m, 1000))), 6), 'allowed', float(L8), flush=True)
    print('ALL ORDERS HOLD')
