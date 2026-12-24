"""Many free columns and a spread rest: all numbers of proofs/spread_rest.md.

Everything is computed with fractions.
"""

from fractions import Fraction as Q
from common import certificate


def bad(p, q):
    # d = 800 and qd is an integer. The sum of the squared row norms is at most 5.
    X = (p / q) ** int(800 * q) * ((1 - p) / (1 - q)) ** int(800 * (1 - q))
    assert 800 * q == int(800 * q) and p > q and (X < Q(1, 3))
    h = X.denominator.bit_length() - X.numerator.bit_length() + 1
    assert X.numerator << h >= X.denominator
    return 10 * p / (p - q) ** 2 * X * Q(7 * h, 10)


if __name__ == '__main__':
    d = 800
    B = Q(46, 10)
    z = Q(6, 100)
    f = Q(12, 100)
    assert f + Q(1, 999) < Q(122, 1000)
    low = bad(f, z)
    high = bad(Q(878, 1000), Q(77, 100))
    fail = low + high + Q(122, 1000) / Q(125, 1000)
    print('failure bounds', float(low), float(high), 'total', float(fail))
    assert fail < 1
    L = Q(13, 10000)
    T = (1 + L) / (1 - L)
    assert Q(1, d) * T <= L and T - 1 < Q(3, 1000)
    assert 1 / T > Q(997, 1000)
    assert T / Q(d) < Q(1, 500)
    assert (Q(23, 100) + Q(3, 1000)) / (999 * f) < Q(1, 500)
    assert B + Q(2, d) < 5 and T * T * (B + Q(2, d)) + 1 < 6
    cs = certificate(500, Q(6), 999, 1000, True)
    c = Q(867, 1000)
    assert cs > c
    Dv = (1 + L) ** 2 / (1 - L) ** 2 * (1 + Q(1, d)) * T * T / d
    KL = (1 + 1 / z) * Dv / (2 * Q(95, 100))
    E = Q(1, 4 * 999 * 1000)
    print('Dv <=', float(Dv), 'KL <=', float(KL), 'E <=', float(E))
    assert KL < Q(12, 1000)
    slope = c * (1 - Q(1, d)) * Q(875, 1000)
    loss = KL + E + c / 2000
    print('slope', float(slope), 'loss', float(loss))
    for H, w in [(Q(315, 2000), Q(637, 1000)), (Q(3, 10), Q(704, 1000))]:
        gap = (slope - w) * H - loss
        print('H >=', float(H), 'target', float(w), 'gap', float(gap))
        assert gap > 0
    print('ALL CHECKS PASSED')
