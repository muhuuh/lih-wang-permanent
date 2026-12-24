"""Order 12 up to v = .457: the last paragraph of section 5.4 of part5_near_J.md.

    python order12_wide.py
"""

from fractions import Fraction as F
from tail import *
from orders12to40 import low
n = 12
lo, vm, a, dd = low(12)
print('d_j at order 12, j = 0..7:', [float(x) for x in dd], 'valid to', vm)
assert min(dd[:7]) > F(26, 100)
import gzip, json
d = json.load(gzip.open('certificates/n12_wide_j6.json.gz', 'rt'))
ca = F(d['a'])
c4, c6, c8, cv = map(F, d['b'])
print('line', ca, c4, c6, c8, cv, 'v0', d['v0'])


def test(v, b, maxdepth=40):
    def goal(r, x):
        s4 = v * v / (n - 1)
        if r:
            s4 = max(s4, (x + r * b) ** 4 / r ** 3)
        return min(F(26, 100) * v, (ca * v + c4 * s4 + cv * v * v) / 2)
    return run(n, v, b, goal, maxdepth)


r = test(F(457, 1000), F(171, 1000))
print('v = .457, b = .171:', r[0], 'cells', r[1], 'largest ratio', float(r[2]))
assert r[0] and min(c4, c6, c8, cv) >= 0
print('ORDER 12 UP TO .457 HOLDS')
