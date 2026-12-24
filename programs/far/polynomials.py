"""Polynomials in s, a, X, Y with rational coefficients, and an exact positivity test.

bern gives integer Bernstein coefficients on a box, check halves boxes until all
coefficients are positive. Used by matching_bound.py.
"""

import json, sys, time
from fractions import Fraction as Q
from math import comb, lcm
import numpy as np
from sympy.polys.rings import ring
from sympy import QQ
R, s, a, X, Y = ring('s,a,X,Y', QQ)
one = R(1)
p0 = 1 - s


def q(v):
    v = Q(v)
    return QQ(v.numerator, v.denominator)


# Bernstein form: Taylor shift, then b_r = sum_k C(r,k)/C(m,k) c_k ; common denominator removed
def bern(p, lo, hi):
    ax = [i for i in range(4)]
    n = [max((k[i] for k in p), default=0) for i in ax]
    T = np.full([m + 1 for m in n], Q(0), dtype=object)
    for k, v in p.items():
        T[k] = Q(int(v.numerator), int(v.denominator))
    for i in ax:
        A = np.moveaxis(T, i, 0).copy()
        m = n[i]
        for j in range(m):
            # shift by lo
            for k in range(m - 1, j - 1, -1):
                A[k] = A[k] + A[k + 1] * lo[i]
        for k in range(m + 1):
            A[k] = A[k] * (hi[i] - lo[i]) ** k * Q(1, comb(m, k))
        B = A.copy()
        for r in range(m + 1):
            B[r] = sum((A[k] * comb(r, k) for k in range(r + 1)))
        T = np.moveaxis(B, 0, i)
    L = lcm(*[v.denominator for v in T.flat])
    return np.array([v.numerator * (L // v.denominator) for v in T.flat], dtype=object).reshape(T.shape)


def halves(T, i):
    # de Casteljau at 1/2 in integers, both halves times 2^m
    A = np.moveaxis(T, i, 0)
    m = A.shape[0] - 1
    l = [A[0] * 2 ** m]
    r = [A[m] * 2 ** m]
    C = A.copy()
    for k in range(1, m + 1):
        C = C[:-1] + C[1:]
        l.append(C[0] * 2 ** (m - k))
        r.append(C[-1] * 2 ** (m - k))
    return (np.moveaxis(np.stack(l), 0, i), np.moveaxis(np.stack(r[::-1]), 0, i))


def corners(T):
    return T[np.ix_(*[[0, -1]] * 4)]


def check(tests, main, box, maxbox=20000):
    # tests: list of tuples of arrays; a box is accepted if for one tuple ALL arrays have only positive
    # coefficients.  main: index of the array whose value at the corners must not be negative.
    st = [(tests, box)]
    cnt = 0
    while st:
        t, bx = st.pop()
        cnt += 1
        if any((all((A.min() > 0 for A in g)) for g in t)):
            continue
        c = corners(t[0][main])
        if c.min() < 0:
            ix = np.unravel_index(int(np.argmin(c.astype(float)
                if False else np.array([[float(v < 0)] for v in c.flat]).reshape(c.shape) * -1)), c.shape)
            return ('REFUTED at ' + str([float(bx[k][ix[k]]) for k in range(4)]), cnt)
        if cnt > maxbox:
            return ('UNDECIDED', cnt)
        # try every axis, keep the one with the best worst coefficient
        best = None
        A = t[0][main]
        sc = max(abs(int(A.max())), abs(int(A.min())), 1)
        fA = (A / sc).astype(float)
        v = [float(np.abs(np.diff(fA, axis=i)).max()) * (fA.shape[i] - 1) if fA.shape[i] > 1 else 0
            for i in range(4)]
        for g in t[1:]:
            for B in g:
                sB = max(abs(int(B.max())), abs(int(B.min())), 1)
                fB = (B / sB).astype(float)
                for i in range(4):
                    if fB.shape[i] > 1:
                        v[i] = max(v[i], 0.5 * float(np.abs(np.diff(fB, axis=i)).max()) * (fB.shape[i] - 1))
        i = int(np.argmax(v))
        h = [[halves(B, i) if B.shape[i] > 1 else (B, B) for B in g] for g in t]
        mid = (bx[i][0] + bx[i][1]) / 2
        for sd in (0, 1):
            nb = [list(e) for e in bx]
            nb[i][1 - sd] = mid
            st.append(([tuple((pr[sd] for pr in g)) for g in h], nb))
    return ('OK', cnt)
