"""Constants for one order n (section 4 of proofs/enough.md), exact with upward rounding.

Mk(n): numbers M_k with |gamma_k(B)| <= M_k v^(k/2), the smallest of
 (i)   inequality (4) of part5_near_J.md,
 (ii)  a_(n,k) L_(n,k) D_k with D_k from ../near/outer_factor.json and
       L_(n,k) = max_m |e_k(u_m)| computed with integers,
 (iii) for larger k the bounds of L_(n,k) and D_k by the inequality of the means.
gt(n,m): the coefficients g_(k,j) of gamma_k(Q + x u_m u_m^T), exact.
"""

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for q in ('near', 'far'):
    sys.path.insert(0, os.path.join(HERE, '..', q))
NEAR = os.path.join(HERE, '..', 'near')
import math, json
from fractions import Fraction as F
from math import comb, factorial as fac, perm, isqrt
import numpy as np


def squp(q):
    # rational upper bound of sqrt(q)
    q = F(q)
    s = 1 << 120
    x = isqrt((q.numerator << 240) // q.denominator) + 1
    return F(x, s)


def squp_big(q):
    # relative precision for tiny/huge q
    q = F(q)
    if q == 0:
        return q
    e = (q.denominator.bit_length() - q.numerator.bit_length()) // 2 + 120
    if e < 0:
        e = 0
    return F(isqrt((q.numerator << 2 * e) // q.denominator) + 1, 1 << e)


DTAB = None


def Dk():
    global DTAB
    if DTAB is None:
        DTAB = [F(int(x), 1 << 64) for x in json.load(open(os.path.join(NEAR, 'outer_factor.json')))['D']]
    return DTAB


def rnd(q, bits=90):
    # upward
    q = F(q)
    if q == 0:
        return q
    e = bits - (q.numerator.bit_length() - q.denominator.bit_length())
    if e >= 0:
        return F(-(-(q.numerator << e) // q.denominator), 1 << e)
    return F(-(-q.numerator // (q.denominator << -e)) << -e)


def Lk(n, K):
    """L_(n,k)^2 rounded up, k <= K, by the integer recurrence of part5_near_J.md"""
    best = [0] * (K + 1)
    S = lambda k: 300 + 16 * k
    for m in range(1, n // 2 + 1):
        P = n - m
        q = n * m * P
        c0, c1 = (1, 0)
        pw = q
        d = n - 2 * m
        for k in range(2, K + 1):
            x = -((k - 1) * d * c1 + m * P * (n - k + 2) * c0)
            y = x // k
            assert y * k == x
            c0, c1 = (c1, y)
            pw *= q
            z = (y * y << S(k)) // pw + 1
            if z > best[k]:
                best[k] = z
    return [F(z, 1 << S(k)) for k, z in enumerate(best)]


def Mk(n, K=110, k0=5):
    D = Dk()
    K = min(K, n, len(D) - 1)
    L2 = Lk(n, K)
    M = {}
    for k in range(k0, n + 1):
        A = F(n ** n, k ** k * (n - k) ** (n - k)) if k < n else F(1)
        c = squp_big(A)
        if k <= K:
            c = min(c, F(n ** k, perm(n, k)) * squp_big(L2[k]) * D[k])
        elif k < n:
            dk = squp_big(F(fac(k) ** 2 * (14 * 271829) ** k, (10 * 100000 * k) ** k))
            if k < len(D):
                dk = min(dk, D[k])
            c = min(c, rnd(squp_big(A * F(n ** k, perm(n, k) ** 2)) * dk))
        M[k] = rnd(c)
    return M


def gt(n, m):
    """g[k][j] exact, from the sums over the sets of coordinates"""
    P = n - m
    pre = F(n ** n, fac(n))
    A = [[0] * (n + 1) for _ in range(n + 1)]
    for i in range(m + 1):
        for i2 in range(P + 1):
            q = i + i2
            w = comb(m, i) * comb(P, i2)
            for j in range(q + 1):
                s = sum((comb(i, l) * P ** l * comb(i2, j - l) * (-m) ** (j - l)
                    for l in range(max(0, j - i2), min(i, j) + 1)))
                A[j][q] += w * s * s
    C = lambda j, d: pre * fac(j) * fac(d) * A[j][j + d] / F((n * m * P) ** j * n ** d)
    Ct = [[C(j, d) for d in range(n - j + 1)] for j in range(n + 1)]
    return [[sum((Ct[j][d] * comb(d, k - n + d) * (-1) ** (k - n + d) for d in range(n - k, n - j + 1)), F(0))
        if j <= k else F(0) for j in range(n + 1)] for k in range(n + 1)]
