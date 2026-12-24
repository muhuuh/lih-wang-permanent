"""The function Lambda(s), the integral of mu(u) 2u/(1-u^2) from 0 to s, for the mu of mu.py.

On [S_i, S_(i+1)] mu = al + be u^2, so Lambda = C_i + (al+be) L - be s^2 with L = -log(1-s^2).
"""

from fractions import Fraction as Q
import mu
S, M = (mu.S, mu.M)
AB = []
for i in range(len(S) - 1):
    be = (M[i + 1] - M[i]) / (S[i + 1] ** 2 - S[i] ** 2)
    AB.append((M[i] - be * S[i] ** 2, be))
assert all((M[i] <= M[i + 1] for i in range(len(M) - 1)))
SMAX = float(S[-1])


def Lam(s, ctx, idx=None):
    # ctx = mpmath mp or iv (intervals), s of that type, idx = number of the piece
    f = lambda q: ctx.mpf(q.numerator) / q.denominator
    L = lambda v: -ctx.log(1 - v * v)
    x = float(ctx.mpf(s).mid if hasattr(ctx.mpf(s), 'mid') else s)
    i = max((k for k in range(len(AB)) if x >= float(S[k]))) if idx is None else idx
    C = ctx.mpf(0)
    for k in range(i):
        al, be = AB[k]
        C += f(al + be) * (L(f(S[k + 1])) - L(f(S[k]))) - f(be) * (f(S[k + 1]) ** 2 - f(S[k]) ** 2)
    al, be = AB[i]
    return C + f(al + be) * (L(s) - L(f(S[i]))) - f(be) * (s * s - f(S[i]) ** 2)
