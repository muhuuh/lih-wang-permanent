"""Matrices of order n >= 5 10^11: all comparisons of sections 4, 6 and 7 of
part6_large_orders.md and the five numbers of Proposition 7.

    python cuts.py > cuts.txt

Decimal numbers with 50 digits, every operation rounded outward (class R is a closed
interval). Middle range .204 < H < 1.455. Part 1: the stopping test. Part 2: the five
cuts. Part 3: the numbers b of the score.
"""

import sys, math
from decimal import Decimal as D, getcontext, localcontext, ROUND_FLOOR, ROUND_CEILING
P = 50
getcontext().prec = P


def dn(f):
    with localcontext() as c:
        c.prec = P
        c.rounding = ROUND_FLOOR
        return f()


def up(f):
    with localcontext() as c:
        c.prec = P
        c.rounding = ROUND_CEILING
        return f()


class R:
    __slots__ = ('a', 'b')
    def __init__(s, a, b=None):
        s.a = D(a)
        s.b = D(a if b is None else b)
        assert s.a <= s.b
    def __add__(s, o):
        o = r(o)
        return R(dn(lambda: s.a + o.a), up(lambda: s.b + o.b))
    __radd__ = __add__
    def __neg__(s):
        return R(s.b.copy_negate(), s.a.copy_negate())
    def __sub__(s, o):
        return s + -r(o)
    def __rsub__(s, o):
        return r(o) + -s
    def __mul__(s, o):
        o = r(o)
        q = [(x, y) for x in (s.a, s.b) for y in (o.a, o.b)]
        return R(min((dn(lambda: x * y) for x, y in q)), max((up(lambda: x * y) for x, y in q)))
    __rmul__ = __mul__
    def inv(s):
        assert s.a > 0 or s.b < 0
        return R(dn(lambda: 1 / s.b), up(lambda: 1 / s.a))
    def __truediv__(s, o):
        return s * r(o).inv()
    def __rtruediv__(s, o):
        return r(o) * s.inv()
    def __pow__(s, k):
        x = R(1)
        for _ in range(k):
            x = x * s
        return x
    # ln, exp, sqrt of decimal are correctly rounded to nearest in the current precision: widen by one
    # unit
    def ln(s):
        return R(wid(s.a.ln(), -1), wid(s.b.ln(), 1))
    def exp(s):
        return R(wid(s.a.exp(), -1), wid(s.b.exp(), 1))
    def sqrt(s):
        return R(wid(s.a.sqrt(), -1), wid(s.b.sqrt(), 1))


def wid(x, g):
    return x.next_minus().next_minus() if g < 0 else x.next_plus().next_plus()


def r(x):
    return x if isinstance(x, R) else R(x)


bad = []


def need(name, ok, val=None):
    if not ok:
        bad.append(name)
    print(('  ok   ' if ok else '  FAIL ') + name + ('' if val is None else '   %.10g' % float(val)))


n = R('5e11')
H0 = R('.204')
H1 = R('1.455')
rho = R('.592')
lam = R('.0625')
eta = R('.00002')
req = R('.6221')
rows = [(810, '.9054', '.0184', '.0578', '.0313'), (9800, '.9833', '.0311', '.0603', '.0511'), (28000,
    '.9914', '.0414', '.0774', '.0709'), (36000, '.9926', '.0532', '.1051', '.0984'), (25000, '.9907',
    '.0777', '.1890', '.1777')]


def stopping():
    for l, h, x, c in [('.204', '.225', '.060', '.599'), ('.225', '.25', '.064', '.607'), ('.25', '.275',
        '.100', '.615'), ('.275', '1.455', '.182', '.6221')]:
        x = R(x)
        need('list %s*H < x-1/n at H=%s' % ('.0625', h), (lam * R(h)).b < (x - 1 / n).a)
        for H in (l, h):
            s = rho + (1 - rho) * (x - 1 / n - lam * R(H)) - x * x / (4 * (1 - x) * R(H))
            need('coefficient at H=%s, x=%s, needed %s' % (H, x.a, c), s.a > D(c), s.a)


def cuts():
    k = R(0)
    T = R(0)
    tab = []
    for t, (d, b, de, p, q) in enumerate(rows):
        print('cut', t)
        b, de, p, q = map(R, (b, de, p, q))
        M = (1 - de) ** 2 / d
        m = 2 / (M - 1 / n) ** 2
        A = k + 2 * m * M * rho
        f = R('.95') * p * p
        mass = k + m + m * M
        need('m < .0625 n', m.b < (lam * n).a, (m / n).b)
        need('delta < q < p', de.b < q.a and q.b < p.a)
        need('(k+m+mM) H1 <= f n', (mass * H1).b <= (f * n).a, (mass * H1 / (f * n)).b)
        need('f n - k H1 > d', (f * n - k * H1).a > d)
        N0 = 1 - H1 * (k + m) / n
        need('N0 >= .98 n >= 10^6', N0.a >= D('.98') and (N0 * n).a >= 10 ** 6, N0.a)
        need('1/(2 N0) <= .52/n', (1 / (2 * N0)).b <= D('.52'))
        S = 4 / (1 - de) ** 4 + 3
        need('squared norm < 10', S.b < 10, S.b)
        g = p * p * (1 - k * H1 / n) - f
        need('sample intersection: failure < eta', g.a > 0
            and ((2 * p ** 3 / n + 4 * p * p / n ** 2) / (g * g)).b < eta.a,
            ((2 * p ** 3 / n + 4 * p * p / n ** 2) / (g * g)).b)
        ep = (-(1 - de) * (p - q + q * (q / p).ln()) / M).exp()
        ep = R(ep.b)
        l = (q - de) / (1 - de)
        B = (q - l + l * (l / q).ln()) / ((q - l) ** 2 * (1 - de) ** 3)
        C = b * ((1 - p) ** 2 - 2 * ep - eta)
        D1 = (1 - eta - C) / 2
        D2 = 1 - p - ep - eta - C
        Dd = R(min(D1.a, D2.a)) if t >= 2 else R(0)
        need('D >= 0 (also at cuts where it is replaced by 0)', min(D1.a, D2.a) >= 0, min(D1.a, D2.a))
        need('2 delta B_* < C', (2 * de * B).b < C.a, (C - 2 * de * B).a)
        Ls = A / n * (B + 1 / (2 * f) + R('.52')) + (1 - b) * k / n + 1 / (H0 * n)
        be = (C - req + Dd * T - Ls) / (C + Dd)
        T = R((T + R(be.a)).a)
        k = k + A / de + 1 / H0
        tab.append((t, M, m / n, ep, B, C, Dd, Ls, be, T, k / n))
    need('k_5/n <= .0625', (k / n).b <= lam.a, (k / n).b)
    need('sum of the lower bounds > 2 rho = 1.184', T.a > (2 * rho).b, T.a)
    print('\n| t | M_t | m_t/n <= | eps_t <= | B_t^* <= | C_t >= | D_t | loss_t <= | share_t > | sum > | k_(t+1)/n <= |\n|---|---|---|---|---|---|---|---|---|---|---|')
    for t, M, m, ep, B, C, Dd, Ls, be, T, kk in tab:
        print('| %d | %.6e | %.4e | %.4e | %.5f | %.6f | %.6f | %.4e | %.6f | %.6f | %.5e |' % (t, M.a, m.b,
            ep.b, B.b, C.a, Dd.a, Ls.b, be.a, T.a, kk.b))


def score(d, N=10 ** 6, BB=10, J=400):
    """b of Proposition 7; the integer r is proposed in doubles, its value is recomputed in intervals"""
    def ff(j):
        p = j / J
        best = (0, None)
        lo = 4
        hi = min(d - 2, int(p * d) - 2)
        cand = range(lo, hi + 1) if hi - lo < 400 else sorted(set(range(lo, hi + 1, max(1, (hi
            - lo) // 400))))
        def val(k):
            q = (k + 1) / d
            if q >= p:
                return -1
            a = d * (q * math.log(q / p) + (1 - q) * math.log((1 - q) / (1 - p)))
            if a <= 1:
                return -1
            rh = k / d
            g = 2 * (1 - rh) / k / math.sqrt(rh * (1 - 3.5 / k))
            la = (math.sqrt(1 + g * g / 4) - g / 2) ** 2
            return (1 - 4 * p * BB / (p - q) ** 2 * a * math.exp(-a)) / (1 / (la * (1 - 2 / (3 * k))) + (1
                + 1 / k) ** 2 / d)
        c = [(val(k), k) for k in cand]
        if not c:
            return None
        v, k = max(c)
        if hi - lo >= 400:
            s = max(1, (hi - lo) // 400)
            v, k = max(((val(i), i) for i in range(max(lo, k - s), min(hi, k + s) + 1)))
        return k if v > 0 else None
    run = D(0)
    tot = D(0)
    for j in range(1, J):
        k = ff(j)
        if k:
            p = R(j) / J
            q = R(k + 1) / d
            assert q.b < p.a and 4 <= k <= d - 2
            a = d * (q * (q / p).ln() + (1 - q) * ((1 - q) / (1 - p)).ln())
            assert a.a >= 1
            e = 2 * p * BB / (p - q) ** 2 * a * (-a).exp()
            rh = R(k) / d
            g = 2 * (1 - rh) / k / (rh * (1 - R(7) / (2 * k))).sqrt()
            la = ((1 + g * g / 4).sqrt() - g / 2) ** 2
            c = 1 / (1 / (la * (1 - R(2) / (3 * k))) + (1 + R(1) / k) ** 2 / d)
            v = c * (N * p / (1 + N * p)) * (1 - 2 * e)
            run = max(run, v.a)
        tot = dn(lambda: tot + run)
    I = R(tot) / J
    return ((1 - R(1) / d) * (N * I - 1) / (N - 1)).a


if __name__ == '__main__':
    stopping()
    cuts()
    for d, b, *_ in rows:
        v = score(d)
        need('score estimate d=%d, needed b=%s' % (d, b), v > D(b), v)
        sys.stdout.flush()
    print('ALL CHECKS PASSED' if not bad else 'FAILED: %s' % bad)
