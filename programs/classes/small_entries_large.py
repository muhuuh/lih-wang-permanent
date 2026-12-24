"""Theorem 1 of proofs/small_entries.md for every n >= 1000: all entries at most 1/67.

    python small_entries_large.py

With p = l/n and rho = i/d the functions f_i(p) of the page are bounded from below on a
grid. Doubles choose i. The value is then computed again: exact fractions for the binomial
numbers, 80-bit intervals rounded outward for everything else. The numbers that are needed
come from ../enough/from_1000.py (doubles with a safety margin).
"""

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for q in ('near', 'far', 'enough'):
    sys.path.insert(0, os.path.join(HERE, '..', q))
import math, sys, time, json
from fractions import Fraction as Fr
from math import comb
import numpy as np
from mpmath import iv, mp
from scipy.stats import binom
SG = 0.0001 * 1.02 ** np.arange(0, 560)


def cf(S, i, d):
    rho = i / d
    b = (1 + S) / i
    e = 1 - 3.5 * b
    with np.errstate(all='ignore'):
        g = 2 * b * np.sqrt((1 - rho) * (1 - rho + S) / (rho * e))
        w = np.sqrt(1 + g * g / 4) + g / 2
        c = 1 / (w * w / (1 - 2 / 3 * b) + (1 + 1 / i) ** 2 / d)
    return np.where(e > 0, c, 0.0)


def c01(i, d):
    c0 = float(cf(np.array(0.0), i, d))
    c = cf(SG, i, d)
    s = np.concatenate([[(c0 - c[0]) / SG[0]], (c0 - c[1:]) / SG[:-1]])
    return (c0, float(s.max()))


iv.prec = 80


def Iv(q):
    q = Fr(q)
    return iv.mpf(q.numerator) / q.denominator


S1 = 0.0001
RR = 1.02


def ci(S, i, d, full=False):
    S = Fr(S)
    rho = Fr(i, d)
    b = (1 + S) / i
    e = 1 - Fr(7, 2) * b
    if e <= 0:
        return None if full else iv.mpf(0)
    g = 2 * iv.sqrt(Iv(b * b * (1 - rho) * (1 - rho + S) / (rho * e)))
    w = iv.sqrt(1 + g * g / 4) + g / 2
    L = Iv(1 - Fr(2, 3) * b)
    if full:
        return (g, w, L, e)
    return 1 / (w * w / L + Iv((1 + Fr(1, i)) ** 2 / d))


_c = {}


def cc(i, d):
    """c0 (interval), c1 (upper bound, interval point): c(S) >= c0 - c1 S for all S >= 0"""
    if (i, d) in _c:
        return _c[i, d]
    c0 = ci(0, i, d)
    q = ci(S1, i, d, True)
    c1 = iv.mpf(0)
    if q is None:
        c1 = c0 / Iv(Fr(S1))
        raise ValueError('i too small')
    g, w, L, e = q
    dg = g * (1 + Iv(1 / (2 * (1 - Fr(i, d)))) + Iv(Fr(7, 4) / i / e))
    h1 = 2 * w * (iv.mpf(1) / 2 + g / (4 * iv.sqrt(1 + g * g / 4))) * dg / L + w * w / (L * L) * 2 / (3 * i)
    m = (c0 * c0 * h1).b
    S = S1
    while True:
        T = S * RR
        c = ci(T, i, d)
        m = max(m, ((c0 - c) / Iv(Fr(S))).b)
        S = T
        if c.b == 0:
            break
    _c[i, d] = (c0, iv.mpf(m))
    return _c[i, d]


def psi_hi(b, c, p):
    """upper bound of psi(b), b a float; valid for all p' >= p because t b <= 2"""
    D = float(p - c)
    pf = float(p)
    t = (D + math.sqrt(D * D + 4 * pf * b)) / (2 * pf * b)
    assert t * b < 1.99
    T = Fr(t)
    return (iv.exp(Iv(T * (c - p) + p * T * T * Fr(b) / 2 - 1)) / Iv(T)).b


def sup_hi(phi, c, p, M, guess):
    """certified s with min(phi,psi(b)) <= s b for all 0<b<=M: march down from b=M"""
    s = Fr(guess) * Fr(1003, 1000)
    D = p - c
    phi = Fr(phi)
    it = 0
    for _ in range(60):
        b = min(M, phi / s)
        b = Fr(float(b)) * (1 + Fr(1, 10 ** 12))
        k = 0
        ok = None
        while k < 4000:
            k += 1
            if D > 0:
                # tail: psi(x)/x <= (p/D) exp(-D^2/(2 p x)-1), rises in x (for all x)
                if (Iv(p / D) * iv.exp(Iv(-D * D / (2 * p * b) - 1))).b <= Iv(s).a:
                    ok = True
                    break
            b2 = Fr(float(psi_hi(float(b) * (1 + 1e-15), c, p))) * (1 + Fr(1, 10 ** 12)) / s
            if b2 >= b * (1 - Fr(1, 10 ** 5)):
                ok = False
                break
            b = b2
        if ok:
            return s
        s *= 1 + Fr(min(3 * 2 ** it // 2 + 3, 1000), 1000)
        it += 1
    raise RuntimeError('sup', float(phi), float(c), float(p), guess, float(s), k, float(b), float(b2))


def law(d, p):
    a, q = (p.numerator, p.denominator)
    W = [comb(d, x) * a ** x * (q - a) ** (d - x) for x in range(d + 1)]
    den = q ** d
    E = [0]
    cum = 0
    for x in range(d + 1):
        # E[c] = sum_(x<c) (c-x) W[x]
        cum += W[x]
        E.append(E[-1] + cum)
    return (E, den)


def curve(d, Bp, P, js=None):
    M = 1 / d
    C = {i: c01(i, d) for i in range(4, d)}
    bs = np.concatenate([np.geomspace(1e-07, M / 80, 100), np.geomspace(M / 80, M, 150)[1:]])
    x = np.arange(d + 1)
    F = []
    best = 0.0
    it = []
    Bf = float(Bp)
    for j in range(P):
        if j == 0:
            F.append(0.0)
            continue
        p = j / P
        pm = binom.pmf(x, d, p)
        E = np.concatenate([[0], np.cumsum(np.cumsum(pm))])
        cand = (0.0, 0, 0.0)
        for i in range(4, min(d, int(p * d) + 1)):
            c0, c1 = C[i]
            if c0 <= cand[0]:
                continue
            pi = min([1.0] + [(E[min(c, d + 1)] + max(0, c - d - 1)) / (c - i - 1)
                for c in range(i + 2, i + 14)])
            phi = M * E[i + 1]
            if c0 * (1 - 2 * pi) <= cand[0]:
                continue
            c = (i + 1) * M
            D = p - c
            if D <= 1e-09:
                continue
            t = (D + np.sqrt(D * D + 4 * p * bs)) / (2 * p * bs)
            s = float(np.max(np.minimum(phi, np.exp(-t * D + p * t * t * bs / 2 - 1) / t) / bs))
            v = c0 * (1 - 2 * pi) - 2 * c1 * Bf * s
            if v > cand[0]:
                cand = (v, i, s)
        v, i, s = cand
        if i and v > best:
            pf = Fr(j, P)
            Ex, den = law(d, pf)
            e = lambda c: Fr(Ex[min(c, d + 1)] + max(0, c - d - 1) * den, den)
            pi = min([Fr(1)] + [e(c) / (c - i - 1) for c in range(i + 2, i + 14)])
            phi = e(i + 1) / d
            c0, c1 = cc(i, d)
            sh = sup_hi(phi, Fr(i + 1, d), pf, Fr(1, d), max(s, 1e-30)) if phi > 0 else Fr(0)
            lo = (c0 * Iv(1 - 2 * pi) - 2 * c1 * Iv(Fr(Bp) * sh)).a
            best = max(best, math.nextafter(float(lo), -1))
        F.append(best)
    return F


def summ(F, P):
    I = sum((Fr(f) for f in F)) / P
    Fm = Fr(F[-1])
    lam = iv.mpf(0)
    for j in range(1, P):
        if F[j] > F[j - 1]:
            lam += Iv(Fr(F[j]) - Fr(F[j - 1])) * iv.log(Iv(Fr(P, j)))
    return (Iv(I), Iv(Fm) + lam - Iv(I))


def coef(d, Bp, P, n1s):
    """certified lower bounds of (1-1/d) A*(n), valid for all n >= n1"""
    I, E = summ(curve(d, Bp, P), P)
    return ({n: float((Iv(1 - Fr(1, d)) * (I - E / (n - 1))).a) - 1e-15 for n in n1s},
        float((Iv(1 - Fr(1, d)) * I).a))


def main(d=67, P=2000):
    """d is the cap 1/d, P the number of grid points for l/n"""
    from from_1000 import requirement
    nodes = [Fr(x) for x in ('1.9', '1.92', '1.96', '2.04', '2.2', '2.5', '3.0', '3.5', '3.92')]
    C = []
    for b in nodes:
        r, _ = coef(d, b, P, [1000])
        C.append(r[1000])
        print('H at most %.3f: coefficient %.6f' % ((float(b) - 1) / 2, r[1000]), flush=True)
    assert C[0] >= 0.6221
    print('H from .2 to .45: %.6f is above .6221' % C[0])
    H1 = 0.45
    j = 1
    r = 1.004
    cells = 0
    mm = 9
    while H1 < 1.46 and j < len(nodes):
        Hn = (float(nodes[j]) - 1) / 2
        H2 = min(H1 * r, Hn)
        o = requirement(H2)[0]
        if o is not None and o <= C[j] * H1:
            mm = min(mm, C[j] - o / H1)
            cells += 1
            H1 = H2
            r = min(1 + (r - 1) * 1.5, 1.06)
            if H1 >= Hn - 1e-12:
                j += 1
        else:
            r = 1 + (r - 1) / 2
            if r < 1.0003:
                print('FAILS at H =', H1)
                return
    print('H from .45 to %.4f: %d cells, smallest margin %.7f (the cells are chosen as wide as possible)' % (H1, cells, mm))
    print('ALL ENTRIES AT MOST 1/%d: HOLDS FOR EVERY n >= 1000' % d if H1 > 1.4545 else 'FAILURE')


if __name__ == '__main__':
    main(*map(int, sys.argv[1:]))
