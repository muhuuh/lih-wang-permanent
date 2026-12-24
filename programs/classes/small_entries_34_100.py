"""Theorem 2 of proofs/small_entries.md: larger entries at the orders 34 to 100.

    python small_entries_34_100.py             (all 67 orders, about 15 minutes)
    python small_entries_34_100.py 34 50       (the orders 34 to 49)

For every order and every level doubles choose a rational tau. Then A* is computed again:
the hypergeometric numbers of Lemma 6 as fractions, c(S) and its slope with 100-bit
intervals. The program compares A* v with 2 log(1+F(v)) of Lemma 7 on the whole range of v
between V_1(n) (../near/limits.txt) and n/d - 1 by bisection. The constants M_k come from
../near/outer_factor.json.
"""

import json, math, os, sys, time
from fractions import Fraction as Q
from math import comb, perm, isqrt, floor
import numpy as np
from mpmath import iv, mpf, mp
iv.prec = 100
mp.prec = 200


def J(q):
    q = Q(q)
    return iv.mpf(q.numerator) / iv.mpf(q.denominator)


def up_sqrt(q, bits=160):
    # rational >= sqrt(q), relative precision
    q = Q(q)
    if q == 0:
        return q
    e = max(0, bits + (q.denominator.bit_length() - q.numerator.bit_length()) // 2)
    return Q(isqrt((q.numerator << 2 * e) // q.denominator) + 1, 1 << e)


NEAR = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'near')
with open(os.path.join(NEAR, 'outer_factor.json')) as f_:
    D = [Q(int(x), 1 << 64) for x in json.load(f_)['D']]
with open(os.path.join(NEAR, 'limits.txt')) as f_:
    ZONE = {int(a): Q(b) for a, b in (l.split() for l in f_ if l[0] != '#')}


# ---------- M_k, own ----------
def Mk(n):
    best = [Q(0)] * (n + 1)
    for m in range(1, n // 2 + 1):
        p = n - m
        a = [comb(m, j) * p ** j for j in range(m + 1)]
        b = [comb(p, j) * (-m) ** j for j in range(p + 1)]
        q = n * m * p
        for k in range(7, n + 1):
            s = sum((a[j] * b[k - j] for j in range(max(0, k - p), min(m, k) + 1)))
            y = Q(s * s, q ** k)
            if y > best[k]:
                best[k] = y
    out = {}
    for k in range(7, n + 1):
        A = Q(n ** n, k ** k * (n - k) ** (n - k)) if k < n else Q(1)
        out[k] = min(up_sqrt(A), Q(n ** k, perm(n, k)) * up_sqrt(best[k]) * D[k])
    return out


# ---------- F ----------
class Req:
    def __init__(s, n, d):
        s.n = n
        V = s.V = Q(n, d) - 1
        u = Q(1, n)
        m = Q(1, d) - u
        b = max(u, m)
        a = {k: Q(n ** k, perm(n, k)) for k in (3, 4, 5, 6)}
        # coefficients [v, v^2, v^3] of the bounds of sigma_4, sigma_5, sigma_6 and of S_3, as I
        # derived them
        s3 = [m, -Q(1) / (n * V), Q(0)]
        s4 = [Q(3, 2) * b * b + V * V / 4, -Q(3, 2) / n + Q(1, 8), Q(0)]
        s5 = [Q(576, 120) * m ** 3 + Q(480, 120) * 2 * u * m + 2 * b * V * V + V * m, Q(40, 120) * m - V / n,
            -Q(40, 120) / (n * V)]
        s6 = [14400 * b ** 4 + 1800 * 2 * m * m + 540 * (8 * b * b * V * V + 6 * m * m)
            + 360 * (4 * 2 * V * b * m + 6 * 2 * V * V * b * b) + 160 * 9 * V * V * b * b
            + 40 * 6 * 2 * m * V * V + 15 * 8 * V ** 4, 540 * b * b + 160 * b * b + 15 * 6 * V * V, Q(15)
            - Q(90 * 3 * 2, n)]
        s6 = [x / 720 for x in s6]
        s.t = [([Q(n, 4 * (n - 1)) + a[3] * s3[0] / 6, a[3] * s3[1] / 6, Q(0)], False),
            ([a[4] * x / 8 for x in s4], True), ([a[5] * x / 16 for x in s5], True),
            ([a[6] * x / 32 for x in s6], True)]
        s.M = {k: J(x) for k, x in Mk(n).items()}
    def Fup(s, v1, v2):
        # upper bound of F on [v1, v2]
        tot = Q(0)
        for c, pos in s.t:
            x = sum((c[i] * (v2 if c[i] > 0 else v1) ** (i + 1) for i in range(3)), Q(0))
            tot += max(x, Q(0)) if pos else x
        y = iv.sqrt(J(v2) / 4)
        acc = iv.mpf(0)
        for k in range(s.n, 6, -1):
            acc = acc * y + s.M[k]
        return J(tot) + 2 * acc * y ** 7
    def need(s, v):
        # requirement at one point
        return 2 * iv.log(1 + s.Fup(v, v)) / J(v)
    def prove(s, A, v0):
        # A rational: is 2 log(1+F(v)) < A v on [v0, V]?
        st = [(v0, s.V)]
        cells = 0
        small = None
        while st:
            a, b = st.pop()
            cells += 1
            g = J(A * a) - 2 * iv.log(1 + s.Fup(a, b))
            if g.a > 0:
                continue
            if b - a < Q(1, 10 ** 7) or cells > 20000:
                return (False, cells, float(a))
            c = Q(floor((a + b) / 2 * 10 ** 12), 10 ** 12)
            st += [(c, b), (a, c)]
        return (True, cells, None)


# ---------- hypergeometric part ----------
def pmf(N, K, s):
    den = comb(N, K)
    return [(x, Q(comb(s, x) * comb(N - s, K - x), den)) for x in range(max(0, s + K - N), min(K, s) + 1)]


_law = {}


def Eplus(N, K, s, c):
    if (N, K, s) not in _law:
        _law[N, K, s] = pmf(N, K, s)
    return sum((w * (c - x) for x, w in _law[N, K, s] if x < c), Q(0))


def e_exact(n, d, l, c):
    r = [Eplus(n - 2, d - 2, l - 1, c - 1)]
    if d - 1 <= n - 2:
        r.append((Eplus(n - 2, d - 1, l - 1, c) + Eplus(n - 2, d - 1, l - 1, c - 1)) / 2)
    if d <= n - 2:
        r.append(Eplus(n - 2, d, l - 1, c))
    return max(r)


def pi_sigma(n, d, l, tau):
    if tau <= d - (n - l):
        return (Q(0), Q(0))
    f = floor(tau)
    return (min([Q(1)] + [e_exact(n, d, l, Q(c)) / (c - tau) for c in range(f + 1, f + 13)]), Q(n,
        d) * e_exact(n, d, l, tau))


# ---------- c(S) in intervals ----------
def twoL(x):
    # x interval, x >= 0
    # t rational-like mpf point
    def at(t):
        T = iv.mpf(t)
        if t < mpf('0.02'):
            s = iv.mpf(0)
            p = iv.mpf(1)
            for k in range(12):
                s += 2 * p / (k + 2)
                p = -p * T
            # alternating rest, first omitted term (p = +T^12)
            return s + iv.mpf([0, 1]) * 2 * p / 14
        return 2 * (T - iv.log(1 + T)) / (T * T)
    lo, hi = (mpf(x.a.a if hasattr(x.a, 'a') else x.a), mpf(x.b.b if hasattr(x.b, 'b') else x.b))
    lo = max(lo, mpf(0))
    return iv.mpf([at(hi).a, at(lo).b])


def cS(S, tau, d, u, der=False):
    # S interval; value and derivative of c
    rho = J(tau / d)
    q = 1 - rho
    it = J(1 / tau)
    be = (1 + S) * it
    E = 1 - J(Q(7, 2)) * be
    if E.a <= 0:
        return (iv.mpf(0), None) if not der else None
    R = q * (q + S) / (rho * E)
    sr = iv.sqrt(R)
    g = 2 * be * sr
    r = iv.sqrt(1 + g * g / 4)
    w = r + g / 2
    x = be - J(u)
    xp = iv.mpf([max(x.a, 0), max(x.b, 0)])
    L = twoL(xp)
    h = w * w / L + J((1 + 1 / tau) ** 2 / d)
    c = 1 / h
    if not der:
        return (c, None)
    R1 = R * (1 / (q + S) + J(Q(7, 2)) * it / E)
    g1 = 2 * it * sr + be * R1 / sr
    w1 = g1 / 2 + g * g1 / (4 * r)
    L1 = iv.mpf([-1, 0]) * J(Q(2, 3)) * it if xp.b > 0 else iv.mpf(0)
    h1 = 2 * w * w1 / L - w * w * L1 / (L * L)
    return (c, -h1 / (h * h))


_c1 = {}


def slope(tau, d, u, ratio):
    key = (tau, d, u, ratio)
    if key in _c1:
        return _c1[key]
    c0 = cS(iv.mpf(0), tau, d, u)[0]
    S = Q(1, 1000)
    dd = cS(iv.mpf([0, J(S).b]), tau, d, u, True)[1]
    m = (-dd).b
    while True:
        T = Q(floor(S * ratio * 10 ** 9) + 1, 10 ** 9)
        c = cS(J(T), tau, d, u)[0]
        m = max(m, ((c0 - c) / J(S)).b)
        S = T
        if c.b == 0 or (c0 / J(S)).b <= m:
            break
    _c1[key] = m
    return m


def level(n, d, l, tau, ratio):
    # interval, its lower end is a proved lower bound
    al = Q(l, l + 1)
    u = Q(1, l + 1)
    assert 1 < tau < d
    pi, sg = pi_sigma(n, d, l, tau)
    c0 = cS(iv.mpf(0), tau, d, u)[0]
    y = c0 * J(1 - 2 * al * pi)
    if sg:
        y = y - J(2 * al * sg) * iv.mpf(slope(tau, d, u, ratio))
    return J(al) * y


# ---------- search for tau in doubles ----------
def search(n, d, den=24):
    ta = np.arange(den * 7 // 2 + 1, den * d) / den
    S = np.concatenate([[0.0], 0.001 * 1.02 ** np.arange(0, 420)])
    rho = (ta / d)[:, None]
    be = (1 + S[None, :]) / ta[:, None]
    E = 1 - 3.5 * be
    ok = E > 1e-12
    Es = np.where(ok, E, 1.0)
    g = 2 * be * np.sqrt((1 - rho) * (1 - rho + S) / (rho * Es))
    w2 = (np.sqrt(1 + g * g / 4) + g / 2) ** 2
    B = ((1 + 1 / ta) ** 2 / d)[:, None]
    out = []
    for l in range(1, n):
        u = 1 / (l + 1)
        al = l / (l + 1)
        x = np.maximum(be - u, 0)
        xs = np.maximum(x, 0.001)
        L = np.where(x < 0.001, 1 - 2 * x / 3, 2 * (xs - np.log1p(xs)) / xs ** 2)
        c = np.where(ok, 1 / (w2 / L + B), 0.0)
        c0 = c[:, 0]
        c1 = np.max((c0[:, None] - c[:, 1:]) / np.concatenate([[S[1]], S[1:-1]]), axis=1)
        C = np.arange(0, d + 16)
        def tab(K):
            if K > n - 2:
                return None
            pr = np.zeros(d + 16)
            for xx, ww in ((xx, comb(l - 1, xx) * comb(n - 1 - l, K - xx) / comb(n - 2, K))
                for xx in range(max(0, l - 1 + K - n + 2), min(K, l - 1) + 1)):
                pr[xx] = ww
            return np.array([(np.maximum(cc - C, 0) * pr).sum() for cc in C])
        t0, t1, t2 = (tab(d), tab(d - 1), tab(d - 2))
        grid = C.astype(float)
        def ee(c_):
            z = lambda t, y: np.interp(y, grid, t)
            r = z(t2, np.maximum(c_ - 1, 0))
            if t1 is not None:
                r = np.maximum(r, (z(t1, c_) + z(t1, np.maximum(c_ - 1, 0))) / 2)
            if t0 is not None:
                r = np.maximum(r, z(t0, c_))
            return r
        f = np.floor(ta + 1e-09)
        pi = np.ones(len(ta))
        for k in range(1, 13):
            cc = np.minimum(f + k, d + 15)
            pi = np.minimum(pi, np.where(cc > ta, ee(cc) / np.maximum(cc - ta, 1e-09), 1.0))
        sg = n / d * ee(ta)
        det = ta <= d - (n - l) + 1e-09
        pi = np.where(det, 0, pi)
        sg = np.where(det, 0, sg)
        y = al * (c0 * (1 - 2 * al * pi) - 2 * al * c1 * sg)
        i = int(np.argmax(y))
        out.append((float(y[i]), Q(den * 7 // 2 + 1 + i, den)) if y[i] > 1e-06 else (0.0, None))
    return out


def run(n, d, ratio=Q(101, 100), den=24):
    t0 = time.time()
    R = search(n, d, den)
    s = iv.mpf(0)
    for l, (_, t) in enumerate(R, 1):
        if t is None:
            continue
        y = level(n, d, l, t, ratio).a
        if y > 0:
            s = s + iv.mpf(y)
    # rational, one to two units of 1e-9 below
    A = (s / (n - 1)).a
    Af = Q(floor(Q(*float(mpf(A)).as_integer_ratio()) * 10 ** 9) - 1, 10 ** 9)
    N = Req(n, d)
    z = ZONE[n]
    ok, cells, bad = N.prove(Af, z) if N.V > z else (True, 0, None)
    nz = float(mpf(N.need(z).b))
    nV = float(mpf(N.need(N.V).b))
    print('n = %d, all entries at most 1/%d: A* >= %.6f, needed at most %.6f, %d cells' % (n, d, float(Af),
        max(nz, nV), cells), 'HOLDS' if ok else 'FAILS', '%.0fs' % (time.time() - t0), flush=True)
    return ok


CAPS = ((34, 34, 25), (35, 37, 26), (38, 40, 27), (41, 43, 28), (44, 46, 29), (47, 49, 30), (50, 52, 31), (53,
    55, 32), (56, 58, 33), (59, 61, 34), (62, 64, 35), (65, 66, 36), (67, 69, 37), (70, 72, 38), (73, 75,
    39), (76, 78, 40), (79, 81, 41), (82, 84, 42), (85, 87, 43), (88, 90, 44), (91, 92, 45), (93, 95, 46),
    (96, 98, 47), (99, 100, 48))


if __name__ == '__main__':
    cap = {n: d for a, b, d in CAPS for n in range(a, b + 1)}
    assert sorted(cap) == list(range(34, 101))
    good = True
    for n in range(*(map(int, sys.argv[1:3]) if len(sys.argv) > 2 else (34, 101))):
        fine = n in (37, 40, 43, 46, 64)
        good = run(n, cap[n], Q(101 if fine else 102, 100), 24 if fine else 12) and good
    print('ALL ORDERS HOLD' if good else 'FAILURE')
