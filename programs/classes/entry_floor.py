"""Matrices without small entries: the scalar comparison of proofs/entry_floor.md.

For every order n >= 11 and the smallest entry given in the table, formula (F) gives
log(per A/per J) >= c(n) H(A) as soon as ||A-J||_F^2 >= V_1(n).
All numbers are fractions; logarithms are rounded down.
"""
import pathlib
from fractions import Fraction as R

HERE = pathlib.Path(__file__).resolve().parent.parent


def read(name):
    rows = (HERE / name).read_text().splitlines()
    return {int(a): R(b) for a, b in (r.split() for r in rows if r and r[0] != "#")}


def log_low(x, terms=60):
    """Lower bound for log x, x > 0, by the series of artanh."""
    if x < 1:
        # log x = -log(1/x); upper bound for log(1/x): partial sum plus geometric rest
        z = (1 - x) / (1 + x)
        s = sum(z ** (2 * k + 1) / (2 * k + 1) for k in range(terms))
        return -2 * (s + z ** (2 * terms + 1) / ((2 * terms + 1) * (1 - z * z)))
    z = (x - 1) / (x + 1)
    return 2 * sum(z ** (2 * k + 1) / (2 * k + 1) for k in range(terms))


def floor_entry(n):
    """n times the smallest entry allowed at order n."""
    for top, f in [(11, 52), (12, 51), (39, 50), (59, 44), (79, 41), (99, 39), (150, 38)]:
        if n <= top:
            return R(f, 100)
    return R(36, 100)


def times(p, q):
    out = [R(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i + j] += a * b
    return out


def excess(n, V, c, every=False):
    s = 1 - floor_entry(n)
    r = (1 - s) / (n * (1 + s))
    q = s**2 / (1 - s**2) ** 2
    Z = V + s**2
    poly = times([R(1), Z], [R(1), -(R(1, 8) + 2 * q), -(q / 2 + 8 * q**2), -4 * q**2, -(q**2) / 2])
    if every:  # all larger orders: drop a positive linear term, the other terms must be negative
        poly[1] = min(poly[1], R(0))
        assert all(a <= 0 for a in poly[1:]) and s**3 / 6 < R(1, 12)
    T, odd = R(0), 1
    for j, a in enumerate(poly):
        T += a * odd * r**j
        odd *= 2 * j + 1
    assert T > 0 and 1 - R(1, n) > c
    return ((1 - R(1, n) - c) * V / 2 + (s**2 + log_low(1 - s**2)) / 2
            + s**3 / (6 * n) - R(1, 12 * n) + log_low(T))


if __name__ == "__main__":
    near, const = read("near/limits.txt"), read("enough/constants.txt")
    margins = {n: excess(n, near[n], const[n]) for n in range(11, 1001)}
    n = min(margins, key=margins.get)
    print("orders 11 to 1000: smallest excess %.6f at order %d" % (float(margins[n]), n))
    last = excess(1000, R(408, 1000), R(6221, 10000), every=True)
    print("all orders from 1000 on: excess at least %.6f" % float(last))
    assert min(margins.values()) > 0 and last > 0
    print("ALL COMPARISONS HOLD")
