"""Theorem 1 of proofs/small_entries.md for every single order n <= 1000.

    python small_entries_orders.py          (everything)
    python small_entries_orders.py 0/8      (part 0 of 8: every eighth order)

For H <= .6 the coefficient must be at least c(n) of ../enough/constants.txt. For larger H
it must be at least c(n) too, or, from order 526 on, at least the number that is needed for
all n >= 500 at once. Exact hypergeometric fractions, and 80-bit intervals rounded outward.
One level is evaluated for each block of levels, because the values rise with the level.
"""

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for q in ('near', 'far', 'enough'):
    sys.path.insert(0, os.path.join(HERE, '..', q))
import sys, json, math, time
from fractions import Fraction as Fr
from math import comb
import numpy as np
from scipy.stats import hypergeom
from small_entries_large import cc, sup_hi, Iv, iv, c01


def lawx(n, l, d):
    W = [comb(l, x) * comb(n - l, d - x) if x <= l and d - x <= n - l else 0 for x in range(d + 1)]
    E = [0]
    cum = 0
    for w in W:
        cum += w
        E.append(E[-1] + cum)
    return (E, comb(n, d))


def run(n, d, C, evals):
    M = 1 / d
    x = np.arange(d + 1)
    B1 = min(Fr(n, d), Fr('2.2'))
    B2 = min(Fr(n, d), Fr('3.92'))
    b1 = float(B1)
    st = max(1, n // evals)
    bs = np.concatenate([np.geomspace(1e-06, M / 50, 40), np.geomspace(M / 50, M, 120)[1:]])
    s1 = s2 = iv.mpf(0)
    ip = 4
    prev = (0.0, 0.0)
    ls = list(range(1, n, st))
    for a, l0 in enumerate(ls):
        l1 = min(n, l0 + st)
        p = l0 / n
        cand = (0.0, 0, 0.0)
        if p * d > 4:
            P = hypergeom.pmf(x, n, l0, d)
            E = np.concatenate([[0], np.cumsum(np.cumsum(P))])
            dt = d - (n - l0)
            for i in range(max(4, ip - 1), min(d, ip + 12)):
                c0, c1 = C[i]
                if c0 <= cand[0]:
                    continue
                if i <= dt:
                    v, s = (c0, 0.0)
                else:
                    pi = min([1.0] + [(E[min(c, d + 1)] + max(0, c - d - 1)) / (c - i - 1)
                        for c in range(i + 2, i + 14)])
                    phi = M * E[i + 1]
                    if c0 * (1 - 2 * pi) <= cand[0]:
                        continue
                    c = (i + 1) * M
                    D = p - c
                    s = n * phi / b1
                    if D > 1e-09:
                        t = (D + np.sqrt(D * D + 4 * p * bs)) / (2 * p * bs)
                        s = min(s, float(np.max(np.minimum(phi, np.exp(-t * D + p * t * t * bs / 2
                            - 1) / t) / bs)))
                    v = c0 * (1 - 2 * pi) - 2 * c1 * b1 * s
                if v > cand[0]:
                    cand = (v, i, s)
        v, i, s = cand
        if i and v > prev[0]:
            ip = i
            c0, c1 = cc(i, d)
            pf = Fr(l0, n)
            if i <= dt:
                v1 = v2 = float(c0.a) * (1 - 1e-15)
            else:
                Ex, den = lawx(n, l0, d)
                e = lambda c: Fr(Ex[min(c, d + 1)] + max(0, c - d - 1) * den, den)
                c = min(range(i + 2, i + 14), key=lambda c: (E[min(c, d + 1)] + max(0, c - d - 1)) / (c - i
                    - 1))
                pi = e(c) / (c - i - 1)
                phi = e(i + 1) / d
                S1 = S2 = n * phi
                if float(S1) * float(c1.b) > 1e-05 and s * b1 < float(S1) * 0.98:
                    sh = sup_hi(phi, Fr(i + 1, d), pf, Fr(1, d), s * 1.01)
                    S1 = min(S1, B1 * sh)
                    S2 = min(S2, B2 * sh)
                y = c0 * Iv(1 - 2 * pi)
                v1 = float((y - 2 * c1 * Iv(S1)).a) * (1 - 1e-15)
                v2 = float((y - 2 * c1 * Iv(S2)).a) * (1 - 1e-15)
            prev = (max(prev[0], v1), max(prev[1], v2))
        w = Iv(Fr(l0, l0 + 1) * (l1 - l0))
        s1 += w * prev[0]
        s2 += w * prev[1]
    k = Iv(Fr(d - 1, d) / (n - 1))
    return (float((s1 * k).a) * (1 - 1e-15), float((s2 * k).a) * (1 - 1e-15))


CAPS = [(68, 100, 56), (101, 151, 60), (152, 250, 64), (251, 400, 66), (68, 1000, 67)]


def middle(n0=500):
    """for all n >= n0: the largest need(H2)/H1 over cells [H1,H2] of .6 <= H <= 1.46"""
    import need_all_orders as A
    import need
    H = 0.6
    worst = 0
    while H < 1.46:
        H2 = min(H * 1.015, 1.4601)
        q = min((need.crit(n0, H2 * a, U=lambda t: A.BU(n0, H2 * a, t))[0] or 9 for a in (1, 1.002))) / H
        worst = max(worst, q)
        H = H2
    return worst


def constants():
    with open(os.path.join(HERE, '..', 'enough', 'constants.txt')) as f:
        return {int(a): float(b) for a, b in (l.split() for l in f if l[0] != '#')}


if __name__ == '__main__':
    cs = constants()
    largest = middle()
    print('for every n >= 526 and .6 <= H <= 1.46 at most %.5f H is needed' % largest, flush=True)
    part, parts = map(int, sys.argv[1].split('/')) if len(sys.argv) > 1 else (0, 1)
    good = True
    t = time.time()
    for a, b, d in CAPS:
        C = {i: c01(i, d) for i in range(4, d)}
        w1 = w2 = 9.0
        seen = 0
        for n in range(max(a, d + 1) + part, b + 1, parts):
            v1, v2 = run(n, d, C, 1000)
            seen += 1
            w1 = min(w1, v1 - cs[n])
            if v2 < cs[n]:
                w2 = min(w2, v2)
                good = good and n >= 526
        good = good and w1 > 0 and (w2 >= largest)
        print('n = %d to %d, all entries at most 1/%d: %d orders, smallest margin over c(n) for H <= .6: %.5f%s' % (a, b, d, seen, w1, '' if w2 == 9.0 else ', smallest coefficient for H <= 1.46: %.5f' % w2), '%.0fs' % (time.time() - t), flush=True)
    print('ALL ORDERS HOLD' if good else 'FAILURE')
