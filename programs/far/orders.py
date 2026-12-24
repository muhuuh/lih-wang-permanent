"""First program, single orders: prints H_1(n) for the orders lo, lo+step, ... < hi.

    python orders.py lo:hi:step

For a cell [a,b] of H = H(A) one has P_A(u/2) <= exp X(n, u b) and P_A(1)-1 >= R with
R = exp low(n,a) - 1. If u' = 2 (exp X(n, u b) - 1)/R < u, then (LW) holds on [u'/2, u/2].
Start at u = 1 and stop at u <= sqrt(Z/(2b)). There the curvature takes over: by
Proposition 5.11 P_A is convex on [0,1/2] if v(A) <= Z = .1058.
"""

import sys, math, time, json
import bound as c
# Proposition 5.11
ZONE = lambda n: 0.1058
cnt = [0]


def whole(n, a, b, Z, X=c.X, low=c.low):
    R = (math.exp(min(600.0, low(n, a))) - 1) * (1 - 1e-12)
    u = 1.0
    k = 0
    if R <= 0:
        return (False, 0)
    u0 = min(1.0, math.sqrt(Z / (2 * b)) * (1 - 1e-12))
    while True:
        k += 1
        cnt[0] += 1
        w = 2 * math.expm1(X(n, u * b * (1 + 1e-15))) / R * (1 + 1e-12)
        if w <= u0:
            return (True, k)
        if w >= u * (1 - 1e-06) or k > 400:
            return (False, k)
        u = w


def descend(n, top, Z, X=c.X, low=c.low, tol=2e-05, stop=0.0, w=0.5):
    cells = 0
    kmax = 0
    while top > stop:
        a = max(stop, top - w)
        ok, k = whole(n, a, top, Z, X, low)
        if ok:
            top = a
            w *= 2
            cells += 1
            kmax = max(kmax, k)
        elif w < tol:
            break
        else:
            w /= 2
    return (top, cells, kmax)


if __name__ == '__main__':
    lo, hi, st = [int(v) for v in sys.argv[1].split(':')]
    for n in range(lo, hi, st):
        t = time.time()
        cnt[0] = 0
        hm = n - c.en[n] + 1e-09
        h, m, k = descend(n, hm, ZONE(n))
        print(json.dumps(dict(n=n, H1=math.ceil(h * 1000) / 1000, raw=h, Hmax=round(float(hm), 4), cells=m,
            steps=k, evals=cnt[0], sec=round(time.time() - t, 1))), flush=True)
