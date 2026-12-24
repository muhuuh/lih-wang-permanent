"""A free square with constant cross rectangles: the numbers of proofs/free_square.md,
sections 1 to 4. Everything is computed with fractions.
"""

from fractions import Fraction as F
from pathlib import Path
import math
from common import certificate
root = Path(__file__).resolve().parents[1]
rows = [r.split() for r in (root / 'enough' / 'constants.txt').read_text().splitlines() if r and r[0] != '#']
table = {int(r[0]): F(r[1]) for r in rows}
# proofs/enough.md: these constants are enough for the orders 151 to 1000
assert max((table[n] for n in range(151, 1001))) < F('.627')
for n0, p, d, c0 in [(160, F(1, 10), 140, 675), (200, F(1, 7), 160, 702), (250, F(1, 6), 200, 743), (310,
    F('.18'), 250, 779), (375, F('.19'), 300, 805), (1000, F('.2'), 300, 805)]:
    c = F(c0, 1000)
    x = p / (1 - p)
    N = math.ceil(n0 * (1 - p))
    assert N >= d and x <= F(1, 4)
    assert F('4.62') / (1 - x) ** 2 + 2 * x < 10
    assert certificate(d, F(10), d, 1500, True) > c
    z = c - 1 / (2 * (1 - x))
    a = x * (F(1, 2) - z)
    b = (1 - c) / 2 - x * z
    assert 0 < z < F(1, 2) and b > 0
    loss = a * a / (4 * b) + c * x / (6 * (N - 1))
    start, target = (F('.204'), F('.623')) if n0 >= 1000 else (F('.1575'), F('.627'))
    margin = (c - target) * start - loss
    print('n >=', n0, 'p', p, 'N >=', N, 'loss <=', float(loss), 'margin >=', float(margin))
    assert margin > F(6, 10000)
    print('ALL CHECKS PASSED')
