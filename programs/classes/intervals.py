"""Interval arithmetic on numpy arrays: every elementary operation on doubles is widened by
one step outward. exp and log are computed by series with a bound for the remainder.
"""

import numpy as np
dn = lambda x: np.nextafter(x, -np.inf)
upw = lambda x: np.nextafter(x, np.inf)


class Iv:
    __slots__ = ('lo', 'hi')
    def __init__(s, lo, hi=None):
        s.lo = np.asarray(lo, float)
        s.hi = s.lo if hi is None else np.asarray(hi, float)
    def __add__(a, b):
        b = _(b)
        return Iv(dn(a.lo + b.lo), upw(a.hi + b.hi))
    __radd__ = __add__
    def __neg__(a):
        return Iv(-a.hi, -a.lo)
    def __sub__(a, b):
        b = _(b)
        return Iv(dn(a.lo - b.hi), upw(a.hi - b.lo))
    def __rsub__(a, b):
        return _(b) - a
    def __mul__(a, b):
        b = _(b)
        q = [a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi]
        return Iv(dn(np.minimum(np.minimum(q[0], q[1]), np.minimum(q[2], q[3]))),
            upw(np.maximum(np.maximum(q[0], q[1]), np.maximum(q[2], q[3]))))
    __rmul__ = __mul__
    def __truediv__(a, b):
        b = _(b)
        assert np.all(b.lo > 0)
        q = [a.lo / b.lo, a.lo / b.hi, a.hi / b.lo, a.hi / b.hi]
        return Iv(dn(np.minimum(np.minimum(q[0], q[1]), np.minimum(q[2], q[3]))),
            upw(np.maximum(np.maximum(q[0], q[1]), np.maximum(q[2], q[3]))))
    def __rtruediv__(a, b):
        return _(b) / a
    def sqrt(a):
        assert np.all(a.lo >= 0)
        return Iv(np.maximum(dn(np.sqrt(a.lo)), 0), upw(np.sqrt(a.hi)))
    def __pow__(a, k):
        r = Iv(np.ones_like(a.lo))
        for _i in range(k):
            r = r * a
        return r


def _(x):
    return x if isinstance(x, Iv) else Iv(x)


def exp_up(x):
    """upper bound of exp(x) for doubles x<=600 (values below -600 are raised to -600, allowed for an upper bound)"""
    x = np.maximum(np.asarray(x, float), -600.0)
    assert np.all(x <= 600)
    # |y|<6e-4 exact scaling; Horner for sum_{m<=6} y^m/m!
    y = Iv(np.ldexp(x, -20))
    r = Iv(np.ones_like(x))
    for m in range(6, 0, -1):
        r = 1.0 + y * r / float(m)
    # remainder <= |y|^7/5040*e^{|y|} < 1e-26
    h = upw(r.hi + 1e-25)
    for _k in range(20):
        h = upw(h * h)
    return h


def logratio(j, J):
    """interval for log((j+1)/j), j>=1 integer array: 2 atanh(1/(2j+1))"""
    z = 1.0 / Iv(2.0 * np.asarray(j, float) + 1)
    z2 = z * z
    s = z * (1.0 + z2 / 3.0 + z2 * z2 / 5.0)
    lo = 2.0 * s
    rem = z * z2 * z2 * z2 / (7.0 * (1.0 - z2))
    return Iv(lo.lo, (lo + 2.0 * rem).hi)


def sumlo(x):
    """lower bound of the sum of the doubles x (standard error bound of floating summation)"""
    x = np.asarray(x, float)
    n = x.shape[-1]
    return dn(dn(x.sum(-1)) - upw(upw(np.abs(x).sum(-1)) * (n * 2.3e-16)))


def sumup(x):
    return -sumlo(-np.asarray(x, float))
