"""Two inequalities used for large degrees (section 5.5 of part5_near_J.md), with integers:

G(x) = 2 + (x-1) e^x <= exp(.7 x^2) for x >= 0, and the base 1.5203.
"""

from fractions import Fraction as F
from math import factorial as fac
S = 120
ONE = 1 << S


def elow(y):
    # y Fraction>=0 -> lower bound of e^y, scaled
    a, b = (y.numerator, y.denominator)
    t = ONE
    s = 0
    for i in range(1, 80):
        s += t
        t = t * a // (b * i)
    return s


def eup(y):
    a, b = (y.numerator, y.denominator)
    t = ONE
    s = 0
    for i in range(1, 80):
        s += t
        t = t * a // (b * i) + 1
    # y<=10 : terms from i=80 on have ratio <1/2
    return s + 2 * t


# [0,x0]: G<=exp(phi), phi/x^2 = sum_{j>=2}(j-1)x^(j-2)/j! <= .7
x0 = F(46, 100)
s = sum((F(j - 1, fac(j)) * x0 ** (j - 2) for j in range(2, 20))) + 2 * F(19, fac(20)) * x0 ** 18
assert s <= F(7, 10)
print('phi/x^2 at', float(x0), float(s))
h = 4000
worst = None
for i in range(int(x0 * h), 3 * h):
    a, b = (F(i, h), F(i + 1, h))
    e = eup(b)
    # G increasing: value at the right end
    G = 2 * ONE + (((b - 1) * e).__ceil__() if b >= 1 else ((b - 1) * elow(b)).__ceil__())
    R = elow(F(7, 10) * a * a)
    assert G <= R, float(a)
    d = (R - G) / R
    if worst is None or d < worst[0]:
        worst = (d, float(a))
print('cells of [.46,3] fine, smallest relative room', worst)
# x>=3: G<=x e^x (as e^x>=2), x+log x<=.7x^2 : at 3: 3 e^3 <= e^6.3 ; derivative 1+1/x <= 4/3 <= 1.4x
assert 3 * eup(F(3)) <= elow(F(63, 10))
e = F(271829, 100000)
assert F(eup(F(1)), ONE) < e
c = F(15203, 10000)
p1 = F(15185, 10000)
# sqrt(1.4 e^f) at n=1.4k : f=1+.4 log(2/7)
assert (F(7, 5) * e) ** 5 * F(2, 7) ** 2 <= p1 ** 10
# CLLC at n=1.4k
assert F(7, 5) ** 7 / F(2, 5) ** 2 <= c ** 10
assert p1 < c and e < 3
print('BOTH INEQUALITIES HOLD; the true bases are', float((F(7, 5) * e) ** 5 * F(2, 7) ** 2) ** 0.1,
    float(F(7, 5) ** 7 / F(2, 5) ** 2) ** 0.1)
