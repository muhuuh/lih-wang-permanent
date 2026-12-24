"""Second program: the polynomial W of section 4.2 of part4_far_from_J.md.

It is built again from the probabilities of the local states, with the sums of squares
and cubes of the other entries of the row and of the column as variables.
"""

import json, os
from fractions import Fraction as Fr
from sympy import ring, QQ
HERE = os.path.dirname(os.path.abspath(__file__))
R, s, a, x, y, u2, u3, c2, c3, v2, v3, d2, d3 = ring('s,a,x,y,u2,u3,c2,c3,v2,v3,d2,d3', QQ)
# u2,u3: sums of squares/cubes of the other FREE entries of the row; c2,c3: of the other COVERED entries of
# the row; v2,v3,d2,d3: the same in the column
NAMES = ['E', 'F2', 'F3', 'H2', 'H3', 'P2', 'P3', 'Q2', 'Q3']


def q(z):
    z = Fr(str(z)) if not isinstance(z, Fr) else z
    return QQ(z.numerator, z.denominator)


def load(fn):
    c = json.load(open(os.path.join(HERE, fn)))
    nodes = [Fr(z) for z in c['mu_nodes_s']]
    vals = [Fr(z) for z in c['mu_nodes']]
    out = []
    for lo, hi, co in c['pieces']:
        lo = Fr(str(lo))
        hi = Fr(str(hi))
        co = [Fr(str(z)) for z in co]
        d = {n: [(Fr(0), Fr(0))] * 4 for n in NAMES}
        if len(co) == 25:
            # first form (last number = LP margin, not used)
            ns = ['E', 'F2', 'P2']
            co = co[:24]
        else:
            assert len(co) == 72
            ns = NAMES
        for i, n in enumerate(ns):
            d[n] = [(co[8 * i + 2 * k], co[8 * i + 2 * k + 1]) for k in range(4)]
        out.append((lo, hi, d))
    return (nodes, vals, out)


def mu_on(nodes, vals, lo, hi):
    """mu = al + be s^2 on [lo,hi]; the piece must lie between two neighbouring nodes"""
    for i in range(len(nodes) - 1):
        if nodes[i] <= lo and hi <= nodes[i + 1]:
            be = (vals[i + 1] - vals[i]) / (nodes[i + 1] ** 2 - nodes[i] ** 2)
            return (vals[i] - be * nodes[i] ** 2, be)
    raise ValueError('piece crosses a node of mu')


def build(lo, hi, d, al, be, drop=None):
    """returns (Wb, [(A'_i, B'_i)]*4) in Q[s,a,x,y]: W = Wb - sum(A'_i m2_i + B'_i m3_i), W = p0^4 (1+s)^2/(s^2 a) Z (right - left)"""
    w = hi - lo
    p0 = 1 - s
    N = lambda X: p0 ** 2 + s * X
    def pol(n, X):
        r = R(0)
        for k, (c0, c1) in enumerate(d[n]):
            r += (q(c0 - c1 * lo / w) + q(c1 / w) * s) * X ** k
        return r
    os2 = (1 + s) ** 2
    # everything times (1+s)^2 N(X):
    # G = sX/N(X)
    GN = lambda X: os2 * s * X
    def DN(X, m):
        return s * (1 + s) * N(X) + s ** 2 * (1 + s) * (X - p0) * pol('E', X) + s ** 2 * (m[0] * pol('F2', X)
            + m[1] * pol('F3', X) + m[2] * pol('H2', X) + m[3] * pol('H3', X))
    def TN(X, m):
        return s ** 2 * (m[0] * pol('P2', X) + m[1] * pol('P3', X) + m[2] * pol('Q2', X) + m[3] * pol('Q3',
            X))
    # p0^4 (1+s)^2 Z E[psi_row+psi_col]/a
    left = R(0)
    for X0, Y0, m in ((x, y, (u2, u3, c2, c3)), (y, x, (v2, v3, d2, d3))):
        # j in S: weight N(x+a)/p0^2
        X = X0 + a
        mm = (m[0] + a ** 2, m[1] + a ** 3, m[2], m[3])
        left += p0 ** 2 * (GN(X) + (1 - X) * DN(X, mm) + s ** 2 * (a * pol('P2', X) + a ** 2 * pol('P3', X))
            - TN(X, mm))
        # j in C: weight s y N(x)/p0^4
        X = X0
        mm = (m[0], m[1], m[2] + a ** 2, m[3] + a ** 3)
        left += s * Y0 * (GN(X) - X * DN(X, mm) + s ** 2 * (a * pol('Q2', X) + a ** 2 * pol('Q3', X)) - TN(X,
            mm))
    # p0^4 Z
    Z4 = p0 ** 2 * s * a + N(x) * N(y)
    eta = R(0)
    for k in range(2, 9):
        eta += QQ(1, k * (k - 1)) * a ** (k - 1)
    right = Z4 * (2 * s * os2 + 4 * (q(al) + q(be) * s ** 2) * s ** 2 * eta)
    W = right - left
    # divide by s^2
    W2 = {}
    for e, c in W.terms():
        assert e[0] >= 2, 'not divisible by s^2'
        W2[(e[0] - 2,) + tuple(e[1:])] = c
    # split into moments
    parts = {None: {}}
    for e, c in W2.items():
        mom = e[4:]
        assert sum(mom) <= 1, 'mixed moment term'
        key = None if sum(mom) == 0 else mom.index(1)
        parts.setdefault(key, {})[e[:4]] = c if key is None else -c
    return (parts[None], [(parts.get(2 * i, {}), parts.get(2 * i + 1, {})) for i in range(4)])


def ev(P, S, A, X, Y):
    return sum((Fr(int(c.numerator), int(c.denominator)) * S ** e[0] * A ** e[1] * X ** e[2] * Y ** e[3]
        for e, c in P.items()), Fr(0))
