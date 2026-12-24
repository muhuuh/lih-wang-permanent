"""Two rows of Theorem 1 of proofs/free_columns.md: one free column, no other condition.

    python one_free_column.py

Every other entry is at most r_i/206 for all n >= 1000, or r_i/196 for all n >= 10000.
The parameters i = rho d are the same for a whole cell of p = l/n. theta(S) is checked in
fractions, everything else is evaluated with 80-bit intervals rounded outward. The numbers
that are needed for H <= .45 come from ../enough/from_1000.py (doubles with a margin).
"""

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for q in ('near', 'far', 'enough'):
    sys.path.insert(0, os.path.join(HERE, '..', q))
import math, sys, time
from fractions import Fraction as Fr
import numpy as np
from scipy.stats import binom
from small_entries_large import Iv, iv, sup_hi, law
S1 = 0.0001
RR = 1.03


def theta_d(S, i):
    """smallest root of t(1-t)^2 = (1-t+S)/i (doubles), nan if none below 1/2"""
    f = lambda t: t * (1 - t) ** 2 - (1 - t + S) / i
    if f(1 / 3) <= 0:
        return float('nan')
    a, b = (0.0, 1 / 3)
    for _ in range(60):
        m = (a + b) / 2
        if f(m) < 0:
            a = m
        else:
            b = m
    return b


def th_ok(S, i):
    t = theta_d(S, i)
    if t != t:
        return None
    T = Fr(t * (1 + 1e-12) + 1e-15)
    assert T * (1 - T) > Fr(1, i) + Fr(S) / i / (1 - T) and T < Fr(1, 2)
    return T


def cu_d(S, i, d, t):
    rho = i / d
    q = 1 - t
    rp = rho * q
    Sp = S * q
    e = 1 - 3.5 * t
    g = 2 * t * math.sqrt((1 - rp) * (1 - rp + Sp) / (rp * e))
    w = math.sqrt(1 + g * g / 4) + g / 2
    K = 2 * (1 - rp + Sp) / (rp * e)
    Vb = (1 - q) ** 2 / (4 * q)
    L = 1 - 2 / 3 * (1 + S) / i
    return (1 / ((1 + Vb) * w * w / L + (1 + 1 / i) ** 2 / d), t * K / (2 * q * (1 - t))) if L > 0 else (0.0,
        0.0)


def cu_i(S, i, d, T):
    S = Fr(S)
    rho = Fr(i, d)
    q = 1 - T
    rp = rho * q
    Sp = S * q
    e = 1 - Fr(7, 2) * T
    g = 2 * Iv(T) * iv.sqrt(Iv((1 - rp) * (1 - rp + Sp) / (rp * e)))
    w = iv.sqrt(1 + g * g / 4) + g / 2
    L = 1 - Fr(2, 3) * (1 + S) / i
    assert L > 0
    return (1 / (Iv((1 + (1 - q) ** 2 / (4 * q)) / L) * w * w + Iv((1 + Fr(1, i)) ** 2 / d)),
        Iv(T * 2 * (1 - rp + Sp) / (rp * e) / (2 * q * (1 - T))))


_d = {}
_i = {}


def par(i, d, mode):
    """c0', c1, U0', U1 (doubles or certified ends)"""
    D = _d if mode == 'd' else _i
    if (i, d) in D:
        return D[i, d]
    get = (lambda S: theta_d(S, i)) if mode == 'd' else lambda S: th_ok(S, i)
    r = None
    S = S1
    t = get(S)
    bad = lambda t: t is None or t != t or 1 - 3.5 * float(t) < 0.1
    if bad(t):
        D[i, d] = None
        return None
    f = (lambda S, t: cu_d(S, i, d, t)) if mode == 'd' else lambda S, t: cu_i(S, i, d, t)
    c0, U0 = f(S, t)
    c0 = c0 if mode == 'd' else c0.a
    U0 = U0 if mode == 'd' else U0.b
    c1 = U1 = 0
    while True:
        T = S * RR
        t = get(T)
        if mode == 'd':
            if bad(t):
                c1 = max(c1, c0 / S)
                break
            c, U = f(T, t)
            c1 = max(c1, (c0 - c) / S)
            U1 = max(U1, (U - U0) / S)
        else:
            Q = Iv(Fr(S))
            if bad(t):
                c1 = max(c1, (iv.mpf(c0) / Q).b)
                break
            c, U = f(T, t)
            c1 = max(c1, ((iv.mpf(c0) - c) / Q).b)
            U1 = max(U1, ((U - iv.mpf(U0)) / Q).b)
        S = T
    D[i, d] = (c0, c1, U0, U1) if mode == 'd' else tuple((iv.mpf(x) for x in (c0, c1, U0, U1)))
    return D[i, d]


def coefs(d, Bp, H, P, eps, n1s, certify):
    """levels chosen for the design value H; returns for every n1 (A* lower, Loss upper)"""
    M = 1 / d
    Bf = float(Bp)
    bs = np.concatenate([np.geomspace(1e-07, M / 80, 60), np.geomspace(M / 80, M, 120)[1:]])
    x = np.arange(d + 1)
    J = int(round(P * (1 - eps)))
    F = [0.0] * J
    U = [0.0] * J
    prev = None
    ip = 10
    for j in range(1, J):
        p = j / P
        pm = binom.pmf(x, d, p)
        E = np.concatenate([[0], np.cumsum(np.cumsum(pm))])
        cand = None
        bv = 0.0
        for i in range(5, min(d, int(p * d) + 1)) if prev is None else range(max(5, ip - 2), min(d,
            int(p * d) + 1, ip + 16)):
            z = par(i, d, 'd')
            if z is None:
                continue
            c0, c1, U0, U1 = z
            pi = min([1.0] + [(E[min(c, d + 1)] + max(0, c - d - 1)) / (c - i - 1)
                for c in range(i + 2, i + 14)])
            phi = M * E[i + 1]
            c = (i + 1) * M
            D = p - c
            if D <= 1e-09:
                continue
            t = (D + np.sqrt(D * D + 4 * p * bs)) / (2 * p * bs)
            s = float(np.max(np.minimum(phi, np.exp(-t * D + p * t * t * bs / 2 - 1) / t) / bs)) * Bf
            f = c0 * (1 - 2 * pi) - 2 * c1 * s
            u = U0 + U1 * s
            v = (1 - M) * H * f - u / (2 * (1 - p))
            if v > bv and (prev is None or (f >= prev[0] and u <= prev[1])):
                bv = v
                cand = (f, u, i, s / Bf)
        pv = (1 - M) * H * prev[0] - prev[1] / (2 * (1 - p)) if prev else 0.0
        if cand and bv > pv:
            f, u, i, s = cand
            ip = i
            if certify:
                pf = Fr(j, P)
                Ex, den = law(d, pf)
                e = lambda c: Fr(Ex[min(c, d + 1)] + max(0, c - d - 1) * den, den)
                c = min(range(i + 2, i + 14), key=lambda c: (E[min(c, d + 1)] + max(0, c - d - 1)) / (c - i
                    - 1))
                pi = e(c) / (c - i - 1)
                phi = e(i + 1) / d
                sg = Iv(Fr(Bp) * sup_hi(phi, Fr(i + 1, d), pf, Fr(1, d), max(s, 1e-30)))
                c0, c1, U0, U1 = par(i, d, 'i')
                f = float((c0 * Iv(1 - 2 * pi) - 2 * c1 * sg).a)
                f -= abs(f) * 1e-15
                u = float((U0 + U1 * sg).b) * (1 + 1e-15)
            if prev is None or (f >= prev[0] and u <= prev[1]):
                prev = (f, u)
        if prev:
            F[j], U[j] = prev
            if F[j - 1] == 0:
                # start cell extended back by one cell
                U[j - 1] = U[j]
    I = Iv(sum((Fr(f) for f in F)) / P)
    lam = iv.mpf(0)
    Ls = iv.mpf(0)
    for j in range(1, J):
        if F[j] > F[j - 1]:
            lam += Iv(Fr(F[j]) - Fr(F[j - 1])) * iv.log(Iv(Fr(P, j)))
    assert all((U[j + 1] <= U[j] for j in range(1, J - 1) if U[j] > 0))
    for j in range(J):
        if U[j]:
            Ls += Iv(Fr(U[j])) * iv.log(Iv(Fr(P - j, P - j - 1))) / 2
    e = Fr(P - J, P)
    r = {}
    for n in n1s:
        N = n - 1
        assert P <= N
        r[n] = (float((I - (Iv(Fr(F[-1])) + lam) / (N - 1)).a) - 1e-15,
            float((Ls * (1 + Iv(1 / (e * N)))).b) * (1 + 1e-15))
    return r


def Bk(H, d):
    """B' = min over r0 of (1+2H)/r0^2 + M/(1-r0), rounded up"""
    b = min(((1 + 2 * Fr(H)) / Fr(r, 100) ** 2 + Fr(100, d * (100 - r)) for r in range(50, 100)), key=float)
    return Fr(math.ceil(b * 1000), 1000)


NODES = [(0.2, 0.21), (0.21, 0.225), (0.23, 0.26), (0.27, 0.32), (0.33, 0.45), (0.45, 0.7), (0.8, 1.46)]


def check(d, n1, P, eps):
    """every n >= n1, one free column, all other entries at most r_i/d"""
    lo = 0.204
    wm = 9
    t = time.time()
    for Hd, Hb in NODES:
        A, L = coefs(d, Bk(str(Hb), d), Hd, P, eps, [n1], True)[n1]
        a = (1 - 1 / d) * A
        assert A * (1 / (n1 - 1) + 1) < 1
        m = (9, 0)
        if Hb <= 0.45:
            k0, k1 = (round((lo - 0.2035) / 0.0005), round((Hb - 0.2035) / 0.0005))
            for k in range(k0, k1):
                H1 = round(0.2035 + 0.0005 * k, 4)
                H2 = round(H1 + 0.0005, 4)
                m = min(m, (a * H1 - L - LU(H2), H1))
        else:
            m = min(((a * H - L - 0.6221 * H, H) for H in (lo, Hb)))
        print('   H from %.3f to %.3f: smallest margin %.6f' % (lo, Hb, m[0]), '%.0fs' % (time.time() - t),
            flush=True)
        lo = Hb
        wm = min(wm, m[0])
    print('every n >= %d: one free column, d = %d: smallest margin %.5f' % (n1, d, wm), 'HOLDS'
        if wm > 0 else 'FAILS', flush=True)
    return wm > 0


if __name__ == '__main__':
    from from_1000 import LU
    good = [check(206, 1000, 999, 0.01), check(196, 10 ** 4, 1000, 0.01)]
    print('BOTH ROWS HOLD' if all(good) else 'FAILURE')
