"""Tools for the programs in this folder.

log_low and root_up are rational bounds. certificate(d, B, N) computes with
fractions a number b such that G(D) >= b H(D) for every doubly stochastic D of
order at least N with entries at most 1/d and sum of squares at most B, where G
is the entropy score. See proofs/small_entries_score.md, section 3. Floating
point numbers are used only to choose integers r, never in a bound.
"""

import math
from fractions import Fraction
import numpy as np
SCALE = 10 ** 14


def down(x):
    return Fraction((x * SCALE).__floor__(), SCALE)


def root_up(x):
    """Upper bound for the square root of a number x >= 0."""
    assert x >= 0
    y = Fraction(math.isqrt((x * SCALE ** 2).__floor__()) + 1, SCALE)
    assert y * y >= x
    return y


def _down13(x):
    return Fraction(int(x * 10 ** 13), 10 ** 13)


def _log_basic(z):
    assert 1 <= z <= 2
    w = (z - 1) / (z + 1)
    return _down13(2 * sum((w ** (2 * i + 1) / (2 * i + 1) for i in range(18))))


def log_low(x):
    """Lower bound for log x, x > 0."""
    assert x > 0
    z = x
    k = 0
    while z >= 2:
        z /= 2
        k += 1
    while z < 1:
        z *= 2
        k -= 1
    # for k < 0 an upper bound for log 2 is needed
    return _log_basic(z) + k * (_log_basic(Fraction(2)) + (Fraction(1, 10 ** 12) if k < 0 else 0))


def factor(rho, beta, u=Fraction(0), sharp=False):
    # 1/sqrt(lambda) = sqrt(1+g^2/4) + g/2
    g2 = 4 * beta ** 2 * (1 - rho) ** 2 / (rho * (1 - Fraction(7, 2) * beta))
    inv = (root_up(1 + g2 / 4) + root_up(g2) / 2) ** 2
    penalty = beta * rho if sharp else beta
    return down(1 / (inv / (1 - Fraction(2, 3) * max(0, beta - u)) + penalty * (1 + beta) ** 2))


def pick(d, B, N, J):
    # This search only suggests the integers r. Every bound is computed exactly below.
    p = np.arange(1, J) / J
    best = np.zeros(J - 1)
    choice = np.zeros(J - 1, dtype=int)
    for r in range(4, d - 1):
        q = (r + 1) / d
        A = d * (q * np.log(q / p) + (1 - q) * np.log((1 - q) / (1 - p)))
        eps = np.where((p > q) & (A > 1), B * A * np.exp(-A) * 2 * p / np.maximum((p - q) ** 2, 1e-14), 1)
        val = float(factor(Fraction(r, d), Fraction(1, r))) * np.maximum(1 - 2 * eps, 0)
        choice[val > best] = r
        best = np.maximum(val, best)
    return choice


def certificate(d, B, N, J=1000, sharp=False):
    """Lower bound for b in G(D) >= b H(D), section 3 of proofs/small_entries_score.md."""
    assert N >= d
    total = Fraction(0)
    prev = Fraction(0)
    used = 0
    co = {r: factor(Fraction(r, d), Fraction(1, r), sharp=sharp) for r in range(4, d - 1)}
    for j, r in enumerate(pick(d, float(B), N, J), 1):
        r = int(r)
        p = Fraction(j, J)
        if r:
            q = Fraction(r + 1, d)
            assert 0 < q < p < 1
            X = (p / q) ** (r + 1) * ((1 - p) / (1 - q)) ** (d - r - 1)
            assert 0 < X < Fraction(1, 3)
            # -log X <= b log 2 <= .694 b
            a = X.numerator
            b = X.denominator
            bits = b.bit_length() - a.bit_length() + 1
            if a << bits - 1 >= b:
                bits -= 1
            assert bits >= 1 and a << bits >= b
            eps = B * X * Fraction(694 * bits, 1000) * 2 * p / (p - q) ** 2
            val = co[r] * N * p / (1 + N * p) * max(0, 1 - 2 * eps)
            prev = max(prev, down(val))
            used += 1
        total += prev
    integral = total / J
    result = (1 - Fraction(1, d)) * (N * integral - 1) / (N - 1)
    print('d', d, 'N', N, 'B', B, 'grid', J, 'sharp', sharp, 'nonzero choices', used, 'integral >=',
        float(down(integral)), 'c >=', float(down(result)))
    return result
