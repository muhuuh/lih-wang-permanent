"""Exact check of the scalar comparisons in proofs/spectral.md.

For every order the program bounds the terms of the expansion of P_A(t) that
have a high degree, and compares them with the lower bound for the terms of
low degree. All numbers are fractions. Upper bounds are rounded up to 40
decimal places after each step, so that the fractions stay short.
"""
from fractions import Fraction as R
from math import isqrt

SCALE = 10**40


def up(x):
    return R(-((-x.numerator * SCALE) // x.denominator), SCALE)


def upper_root(N, D):
    """Rational number that is at least D/sqrt(N)."""
    q = 10**12
    s = R(isqrt(int(D * D * q * q / N)) + 1, q)
    assert s * s * N >= D * D
    return s


def tail(N, D, fixed):
    """Upper bounds for the sum of the terms from degree 5 and from degree 9 on."""
    s = upper_root(N, D)
    h = [R(0), R(0), R(N, 2 * N - 2)]
    end = N if fixed else 50
    for k in range(2, end):
        b = R(N + 1 - k, N) * D**2 if fixed else D**2
        h.append(up((2 * k * s * h[-1] + b * h[-2]) / (k + 1)))
    rest = 0
    if not fixed:                      # all orders from N on, geometric tail
        a = 2 * s
        b = D**2 / (end + 1)
        assert a + b < 1
        rest = up(((a + b) * h[-1] + b * h[-2]) / (1 - a - b))
    return sum(h[5:]) + rest, sum(h[9:]) + rest


def direct(N, D, V, fixed):
    """Lower bound for the terms of degree 2, 3 and 4, divided by v."""
    a = R(N, N - 1)
    b = a * N / (N - 2)
    c = b * N / (N - 3)
    r = D**2 / N
    if fixed:
        r *= R(N - 1, N)
    four = V / 8 - (R(5, 4) - (R(3, 2 * N) if fixed else R(0))) * r
    lo = a / 4 if fixed else R(1, 4)
    return lo + b * (V - 1) / (2 * N) + min(c * four, (c if fixed else 1) * 7 * four / 8)


def check(N, E, x, y, V, low):
    X, Y = R(x, 100), R(y, 100)
    margins = []
    for n in range(N, E + 1):
        fixed = E != N or N == 12
        margins.append((low - tail(n, X, fixed)[1],
                        direct(n, Y, V, fixed) - tail(n, Y, fixed)[0]))
    first = min(m[0] for m in margins)
    second = min(m[1] for m in margins)
    assert min(first, second) > 0
    print('orders %3d to %-9s limits %.2f and %.2f, margins %.6f and %.6f'
          % (N, E if fixed else 'infinity', x / 100, y / 100, first, second), flush=True)


if __name__ == '__main__':
    check(12, 12, 124, 93, R(3, 5), R(2206, 10000))
    for N, E, x, y in [(13, 15, 124, 97), (16, 19, 129, 102), (20, 29, 134, 107),
                       (30, 39, 144, 116), (40, 59, 151, 121), (60, 99, 160, 129),
                       (100, 149, 169, 138), (150, 150, 170, 140)]:
        check(N, E, x, y, R(7, 10), R(222, 1000))
    print('ALL CHECKS PASSED')
