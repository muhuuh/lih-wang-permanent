"""Second program for Proposition 7 of part6_large_orders.md, written from the text only.

    python score_second.py

The integers r are proposed with doubles, the values are computed in intervals.
"""

import numpy as np
from mpmath import iv, mp, mpf
iv.prec = 170
mp.prec = 170
N = 10 ** 6


def cand(d, p):
    r = np.arange(4, d - 1, dtype=float)
    qh = (r + 1) / d
    ok = qh < p
    r = r[ok]
    qh = qh[ok]
    if len(r) == 0:
        return None
    be = 1 / r
    rho = r / d
    g = 2 * (1 - rho) * be / np.sqrt(rho * (1 - 3.5 * be))
    lam = (np.sqrt(1 + g * g / 4) - g / 2) ** 2
    c = 1 / (1 / (lam * (1 - 2 * be / 3)) + (1 + be) ** 2 / d)
    tau = d * (qh * np.log(qh / p) + (1 - qh) * np.log((1 - qh) / (1 - p)))
    e = 20 * p / (p - qh) ** 2 * tau * np.exp(-tau)
    v = np.where(tau >= 1.0001, c * N * p / (1 + N * p) * (1 - 2 * e), 0)
    k = int(np.argmax(v))
    return (int(r[k]), float(v[k])) if v[k] > 0 else None


def ev(d, i, G, r):
    p = iv.mpf(i) / G
    qh = iv.mpf(r + 1) / d
    rho = iv.mpf(r) / d
    be = iv.mpf(1) / r
    assert qh.b < p.a and 4 <= r <= d - 2
    g = 2 * (1 - rho) * be / iv.sqrt(rho * (1 - 7 * be / 2))
    lam = (iv.sqrt(1 + g * g / 4) - g / 2) ** 2
    c = 1 / (1 / (lam * (1 - 2 * be / 3)) + (1 + be) ** 2 / d)
    tau = d * (qh * iv.log(qh / p) + (1 - qh) * iv.log((1 - qh) / (1 - p)))
    assert tau.a >= 1
    e = 20 * p / (p - qh) ** 2 * tau * iv.exp(-tau)
    return mpf((c * N * p / (1 + N * p) * (1 - 2 * e)).a)


for G in (400, 1000):
    for d, b, pr in [(810, '.9054', '.90565'), (9800, '.9833', '.98348'), (28000, '.9914', '.99159'), (36000,
        '.9926', '.99281'), (25000, '.9907', '.99098')]:
        best = mpf(0)
        s = iv.mpf(0)
        for i in range(1, G):
            z = cand(d, i / G)
            if z:
                best = max(best, ev(d, i, G, z[0]))
            # left end of [i/G,(i+1)/G]
            s += iv.mpf(best) / G
        res = (1 - iv.mpf(1) / d) * (N * s - 1) / (N - 1)
        print(G, d, 'b lower', mp.nstr(mpf(res.a), 9), 'needed', b, mpf(res.a) >= mpf(b), 'printed', pr,
            mpf(res.a) >= mpf(pr) if G == 400 else '')
        assert mpf(res.a) >= mpf(b)
print('ALL CHECKS PASSED')
