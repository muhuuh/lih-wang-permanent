"""The bound (3) of part5_near_J.md for the terms of degree nine and more, at one order n.

Fractions, or integers in units of 10^-18 rounded up. run(n,v,b,goal) covers all numbers
r of singular values above b and all their sums by cells, and halves a cell until the
bound is below goal.
"""

import sys
from fractions import Fraction as F
from math import comb, factorial, isqrt
from functools import lru_cache
P = 10 ** 18


def ceil(q):
    return -(-q.numerator // q.denominator)


def upP(q):
    return ceil(q * P)


def sqrt_up(q):
    # units 1/P, >= sqrt(q)
    N = ceil(q * P * P)
    s = isqrt(N)
    return s if s * s == N else s + 1


def ff(n, k):
    # n^k (n-k)!/n!
    return F(n ** k * factorial(n - k), factorial(n))


def polymul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, c in enumerate(q):
            r[i + j] += a * c
    return r


def polpow(base, e):
    r = [1]
    for _ in range(e):
        r = polymul(r, base)
    return r


def A_two(n, m):
    """A[q][j] = sum over the sets S of n-q coordinates of e_j(u_S)^2, u = two values (n-m, m times; -m, n-m times), not normalised (integers)"""
    pa = [polpow([1, n - m], i) for i in range(m + 1)]
    pb = [polpow([1, -m], i) for i in range(n - m + 1)]
    A = [[0] * (n + 1) for _ in range(n + 1)]
    for i in range(m + 1):
        for k in range(n - m + 1):
            c = comb(m, i) * comb(n - m, k)
            e = polymul(pa[i], pb[k])
            q = n - i - k
            for j, x in enumerate(e):
                A[q][j] += c * x * x
    return A


def gtab(n, m):
    """g[l][j] = [x^j] gamma_(j+l)(Q+x u u^T): inverse of a_(j+q) j! A_q = sum_l C(n-j-l,q-l) g_l"""
    A = A_two(n, m)
    g = [[F(0)] * (n + 1) for _ in range(n + 1)]
    for j in range(n + 1):
        N = n - j
        G = [ff(n, j + q) * factorial(j) * F(A[q][j], (n * m * (n - m)) ** j) for q in range(N + 1)]
        # solve from below: g_q = G_q - sum_(l<q) C(N-l,q-l) g_l
        for q in range(N + 1):
            g[q][j] = G[q] - sum((comb(N - l, q - l) * g[l][j] for l in range(q)), F(0))
    return g


_g = {}


def K(n, b, thr=8):
    if n not in _g:
        _g[n] = [gtab(n, m) for m in range(1, n)] if n <= 8 else [gtab(n, m) for m in range(1, n // 2 + 1)]
    out = []
    for j in range(n + 1):
        out.append(max((sum((b ** l * g[l][j] for l in range(max(0, thr + 1 - j), n - j + 1)), F(0))
            for g in _g[n])))
    return out


def Cj(n, b, thr=8):
    out = []
    for j in range(n + 1):
        s = F(0)
        for q in range(max(0, thr + 1 - j), n - j + 1):
            # min over R^2 of R^(-2j)(1+R^2/n)^m
            m = n - q
            mn = F(m ** m, n ** j * j ** j * (m - j) ** (m - j))
            s += b ** q * (1 - b) ** (n - j - q) * ff(n, j + q) * factorial(j) * comb(n, q) * mn
        out.append(s)
    return out


def value(n, v, b, r, a, t, KK, CC):
    """upper bound of the tail (units 1/P) for r excesses with sum in [a,t]"""
    W = v - (a + r * b) ** 2 / r
    T = upP(t)
    if r == 1:
        U, Z = (T, 0)
    else:
        U = min(T, upP(t / r) + sqrt_up(W * (r - 1) / r))
        Z = -((U - T) // (r - 1))
    # power sums and Newton, everything rounded up
    pu, pz = ([P], [P])
    for d in range(n):
        pu.append(-(-pu[-1] * U // P))
        pz.append(-(-pz[-1] * Z // P))
    ps = [None] + [pu[d] + (r - 1) * pz[d] for d in range(1, n + 1)]
    h = [P]
    for j in range(1, n + 1):
        h.append(-(-sum((ps[i] * h[j - i] for i in range(1, j + 1))) // (P * j)))
    tot = KK[0]
    tp = P
    for j in range(1, n + 1):
        tp = -(-tp * T // P)
        tot += min(-(-KK[j] * tp // P), -(-CC[j] * h[j] // P))
    return tot


def run(n, v, b, goal, maxdepth=40, tables=None):
    """goal(r,a) = budget in Fractions, valid lower bound of the allowed tail for this r and sum >= a. returns (ok, leaves, largest ratio)"""
    KK, CC = tables if tables else ([upP(x) for x in K(n, b)], [upP(x) for x in Cj(n, b)])
    assert min(KK) >= 0 and min(CC) >= 0 and (0 < b < 1)
    worst = F(KK[0], P) / goal(0, F(0))
    leaves = 1
    if worst >= 1:
        return (False, leaves, worst)
    for r in range(1, n):
        if r * b * b >= v:
            break
        end = F(sqrt_up(r * v), P) - r * b
        st = [(F(0), end, 0)]
        while st:
            a, t, dp = st.pop()
            if (a + r * b) ** 2 > r * v:
                continue
            q = F(value(n, v, b, r, a, t, KK, CC), P) / goal(r, a)
            if q >= 1:
                if dp >= maxdepth:
                    return (False, leaves, q)
                c = F(round((a + t) / 2 * 2 ** 48), 2 ** 48)
                st += [(a, c, dp + 1), (c, t, dp + 1)]
            else:
                leaves += 1
                worst = max(worst, q)
    return (True, leaves, worst)
