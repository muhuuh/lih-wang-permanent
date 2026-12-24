"""Convexity close to J: Proposition 5.11 of part5_near_J.md, exact.

    python small_ball.py

Degrees 2 to 6: the identity is checked at the orders 10 to 29. Multiplied by the common
denominator D(x) = (1-x)^2 (1-2x)(1-3x)(1-4x)(1-5x), x = 1/n, both sides are polynomials
in x of degree at most 14, so these 20 orders prove it for every n >= 10. All coefficient
matrices are positive definite. Degrees from 7 on: the bounds of [Lavi, Lemmas 3.1, 3.2]
and inequality (4), rational numbers with every root rounded up.
"""

import json, math
from fractions import Fraction as F
from functools import lru_cache
from graph_sums import *
G = 10 ** 24


def up(q):
    """rational >= sqrt(q), relative error about 1e-24"""
    if q == 0:
        return F(0)
    s = 0
    while q * 4 ** s < 1:
        s += 1
    x = q * 4 ** s * G * G
    r = math.isqrt(x.numerator // x.denominator) + 1
    assert F(r * r) > x
    return F(r, G * 2 ** s)


def parts(k, lo=2):
    if k == 0:
        yield ()
        return
    for h in range(lo, k + 1):
        if h == k or k - h >= h:
            for r in parts(k - h, h):
                yield ((h,) + r)


@lru_cache(None)
def E(h):
    """square of the bound of [Lavi, (3.8)], recursion over the block sizes"""
    if len(h) <= 1:
        return F(1)
    k = sum(h)
    best = F(1)
    for x in set(h):
        if x > 2:
            r = list(h)
            r.remove(x)
            v = E(tuple(r)) * F(x - 2, k - 2) ** (x - 2) * F(k - x, k - 2) ** (k - x)
            best = min(best, v)
    return best


def W(h):
    k = sum(h)
    d = 1
    z = math.factorial(k)
    for x in h:
        z *= x - 1
        d *= math.factorial(x)
    for x in set(h):
        d *= math.factorial(h.count(x))
    return F(z, d)


def M31(k):
    """the bound of [Lavi, Lemma 3.1]: (1/k!) sum_{h,g} W(h) W(g) min(b(h), b(g)), b >= sqrt E"""
    L = [(up(E(h)), W(h)) for h in parts(k)]
    # pairs: min = smaller b; go from large b to small b
    L.sort(reverse=True)
    tot = F(0)
    acc = F(0)
    for b, w in L:
        tot += b * (2 * w * acc + w * w)
        acc += w
    return tot / math.factorial(k)


def M32(k):
    """a slightly sharper form of [Lavi, Lemma 3.2]"""
    return up(F(k + 1) * F(k + 1, k) ** k) * 2 ** (k - 1)


def Mk(k):
    return min(M31(k), M32(k)) if k <= 30 else M32(k)


def a(n, k):
    return F(n ** k, math.perm(n, k))


def L2(n, k):
    return F(n ** n, k ** k * (n - k) ** (n - k)) if n > k else F(1)


KK = 40
MM = {k: Mk(k) for k in range(5, 130)}


@lru_cache(None)
def S(N0, k):
    """sup over all n >= max(N0, k) of min(a M, L): stop at the first n with a M <= L (then a M decreases)"""
    n = max(N0, k)
    best = F(0)
    while True:
        x, y = (a(n, k) * MM[k], up(L2(n, k)))
        best = max(best, min(x, y))
        if x <= y:
            return (best, n)
        n += 1


wi = lambda k: F(k * (k - 1), 2 ** (k - 2))
Q = F(64, 25)
# the two numbers behind the closed bound, by rationals only:  e < E1
E1 = sum((F(1, math.factorial(i)) for i in range(20))) + F(1, math.factorial(19))
assert E1 > F(2718281828, 10 ** 9)
# L_k(n) <= (12 e/5)^(k/2) for k <= n <= 12k/5
assert F(12, 5) * E1 < Q * Q
# 2 exp((12/5) h(5/12)) = 2 e (7/12)^(7/5) < 64/25
assert E1 ** 5 * F(7, 12) ** 7 * 2 ** 5 < Q ** 5


def tail(w, r, K):
    """sum_{k>=K} w_k (k+1)/2 Q^k r^(k-2), bounded by a geometric series"""
    t = lambda k: w(k) * F(k + 1, 2) * Q ** k * r ** (k - 2)
    q = F((K + 1) * K, K * (K - 1)) * F(K + 2, K + 1) * Q * r / 2
    first = t(K)
    # 10^9: no bound from this series
    return first / (1 - q) if q < 1 else F(10 ** 9)


def T(w, N0, v, K=KK):
    r = up(v)
    return sum((w(k) * S(N0, k)[0] * r ** (k - 2) for k in range(7, K))) + tail(w, r, K)


def pairing(e, g, h, i, j):
    """sum_c (1+X_c) sum_(S,T) (P g)(P h) as a combination of graph sums"""
    cr, cc = (jcoef(e.n - 1, i), jcoef(e.n - 1, j))
    out = {}
    def places(a, b, i):
        return [(sum((1 for y, x in enumerate(m) if x is not None and y < i and (x < i))), (0,)
            + tuple((None if x is None else x + 1 for x in m))) for m in matchings(a, b)]
    for p, mr in places(len(g) - 1, len(h) - 1, i):
        for q, mc in places(len(g[0]) - 1, len(h[0]) - 1, j):
            G = overlay(g, h, mr, mc)
            addto(out, e.red(G), cr[p] * cc[q])
            G[0][0] += 1
            addto(out, e.red(G), cr[p] * cc[q])
    return out


def identity(c, n):
    """number of graph sums whose coefficients differ at order n"""
    e = Eng(n)
    x = F(1, n)
    u = x * c['n0']
    dl = c['dl']
    D = sum((F(z) * x ** k for k, z in enumerate(c['D'])))
    be = [comb(dl, j) * u ** j * (1 - u) ** (dl - j) for j in range(dl + 1)]
    Q = [{} for _ in c['blocks']]
    for b, j, s, t, z in c['B']:
        B = c['blocks'][b]
        w = F(z) * be[j] * (1 - x) ** (B['i'] + B['j']) / D * x ** ((B['orders'][s] + B['orders'][t]) // 2)
        Q[b][s, t] = Q[b].get((s, t), 0) + w * (1 if s == t else 2)
    diff = {}
    memo = {}
    for B, q in zip(c['blocks'], Q):
        for (s, t), w in q.items():
            for g, y in B['flags'][s]:
                for h, z in B['flags'][t]:
                    g_, h_ = (tuple(map(tuple, g)), tuple(map(tuple, h)))
                    key = (g_, h_, B['i'], B['j'])
                    if key not in memo:
                        memo[key] = pairing(e, g_, h_, B['i'], B['j'])
                    addto(diff, memo[key], -w * F(y) * F(z) / n ** 2)
    for k in range(2, 7):
        addto(diff, e.red([[int(p == q) for q in range(k)] for p in range(k)]),
            wi(k) / (factorial(k) * math.perm(n, k)))
    addto(diff, e.red([[2]]), -F(c['eps']) / n ** 2)
    return (sum((1 for z in diff.values() if z)), len(diff))


def definite(c):
    ok = True
    parts_ = {}
    for b, j, s, t, z in c['B']:
        parts_.setdefault((b, j), {})[s, t] = F(z)
    for q in parts_.values():
        use = sorted({s for k in q for s in k})
        den = math.lcm(*(z.denominator for z in q.values()))
        ok = ok and pd([[int(q.get((min(s, t), max(s, t)), 0) * den) for t in use] for s in use])
    return (ok, len(parts_))


if __name__ == '__main__':
    c = json.load(open('certificates/small_ball.json'))
    good = definite(c)
    print('coefficient matrices positive definite:', good)
    ok = good[0] and c['eps'] == '4/5'
    for n in range(10, 30):
        bad, number = identity(c, n)
        ok = ok and bad == 0
        print('order', n, 'graph sums', number, 'different coefficients', bad, flush=True)
    for k in range(KK, 129):
        assert S(8, k)[0] <= F(k + 1, 2) * Q ** k
    t = T(wi, 10, F(1058, 10 ** 4))
    print('degrees from 7 on, v = .1058, all n >= 10: at most', float(t), 'times v, allowed .8')
    print('PROPOSITION 5.11 HOLDS' if ok and t < F(4, 5) else 'FAILURE')
