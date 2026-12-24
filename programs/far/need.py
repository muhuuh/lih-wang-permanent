"""First program: need(n,K) of Proposition 4.4 for K = .05, .10, ..., 2.30.

    python need.py lo:hi:step

With R = 2 (exp Ut(n,K,1/2) - 1)(1+1e-5): if P_A(1) - 1 >= R, then (LW) holds for A and all
t in [0,1/2]. The step t -> (exp Ut(n,K,t) - 1)/R is repeated from t = 1/2 until the
curvature close to J takes over. The values are written in ../enough/need.txt.
"""

import sys, math, time, json
import bound as c, bound_t as T
Ks = [round(0.05 * i, 2) for i in range(1, 47)]
SL = 1e-05


def crit(n, K, U=None):
    U = U or (lambda t: T.Ut(n, K, t))
    R = 2 * math.expm1(U(0.5)) * (1 + SL)
    t = 0.5
    k = 0
    t0 = 0.5 * min(1.0, math.sqrt(0.1058 / (2 * K)) * (1 - 1e-12))
    far = 9
    if t0 >= 0.5:
        return (math.log1p(R), 0, far)
    while k < 3000:
        w = math.expm1(U(t)) / R * (1 + 1e-12)
        k += 1
        if t < 0.45:
            far = min(far, 1 - w / t)
        if w <= t0:
            return (math.log1p(R), k, far)
        if w >= t * (1 - 1e-07):
            return (None, k, (t, w))
        t = w
    return (None, k, (t, w))


if __name__ == '__main__':
    lo, hi, st = map(int, sys.argv[1].split(':'))
    for n in range(lo, hi, st):
        a = time.time()
        r = [crit(n, K) for K in Ks]
        bad = [K for K, x in zip(Ks, r) if x[0] is None]
        print(json.dumps(dict(n=n, need=[None if x[0] is None else math.ceil(100000.0 * x[0]) / 100000.0
            for x in r], bad=bad, steps=max((x[1] for x in r)),
            room=round(min((x[2] for x in r if x[0] is not None)), 4), sec=round(time.time() - a, 1))),
            flush=True)
