"""First program: need(n,K) for all orders n >= n0 at once.

    python need_all_orders.py 1000

BU(n0,K,t) >= log P_A(t) for every n >= n0 and H(A) <= K. The scheme is that of
all_orders.py, now for every t: E_t = -u^2/2 and D_t = dy/du rises in y.
"""

import sys, math, json, numpy as np, numba as nb
import bound as c, bound_t as T
import need
from need import crit, Ks
# a larger allowance than for single orders
need.SL = 0.0002
w0 = 0.0001
UM = 2.2
NB = int(round(UM / w0))
from all_orders import weights


def fine():
    # grid in s with the ratio 4e-5
    import os, pickle
    fn = os.path.join(os.path.dirname(os.path.abspath(T.__file__)), 'table_fine.pkl')
    if os.path.exists(fn):
        return pickle.load(open(fn, 'rb'))
    r = T.grid(3200, 0.004)
    pickle.dump(r, open(fn, 'wb'))
    return r


N1, S, Y, LS, LAM = fine()


@nb.njit(cache=True)
def core(n, Ht, q, t, i1, W, S, Y, LS, LAM, w, NB, UM):
    N = len(S) - 1
    tau = t / (1 - t)
    lt = math.log(t)
    Rt = np.zeros(NB)
    Lf = np.zeros(NB)
    e = 1e-07
    def_E = 1 - tau * Y[i1] - S[i1] + lt - LS[i1]
    if def_E > -1 / (2 * n) or S[i1] <= t:
        return np.inf
    a0 = -math.sqrt(-2 * def_E)
    k = i1
    tail = -1.0
    while k < N:
        # cell [Y_k,Y_{k+1}]; phi*D <= exp(Ht LAM[k]) D(Y_{k+1})
        j = k + 1
        s = S[j]
        while abs(s - t) < 0.0001 * t:
            # D rises: a later node is allowed; keeps the rounding error of E_t below 1e-7 of its
            # size
            j += 1
            s = S[j]
        x = 1 - tau * Y[j] - s + lt - LS[j]
        D = math.sqrt(max(0.0, -2 * x)) / abs(tau - s / (1 - s))
        x = 1 - tau * Y[k + 1] - S[k + 1] + lt - LS[k + 1]
        a1 = math.copysign(math.sqrt(max(0.0, -2 * x)), t - S[k + 1])
        A = math.exp(Ht * LAM[k]) * D * (1 + 1e-06)
        if a1 > 0:
            i = max(0, int((max(a0, 0.0) - e) / w))
            jj = min(NB - 1, int((a1 + e) / w))
            for b in range(i, jj + 1):
                Rt[b] = max(Rt[b], A)
        if a0 < 0:
            i = max(0, int((max(-a1, 0.0) - e) / w))
            jj = min(NB - 1, int((-a0 + e) / w))
            for b in range(i, jj + 1):
                Lf[b] = max(Lf[b], A)
        a0 = a1
        k += 1
        if a1 > 0.97 * UM:
            # E_t concave, Lam falls
            tail = math.exp(-n * a1 * a1 / 2 + Ht * LAM[k]) / (n * (tau - S[k] / (1 - S[k])))
            break
    if tail < 0:
        return np.inf
    rn = math.sqrt(n)
    jc = int(1 / rn / w) + 1
    mx = 0.0
    I = 0.0
    for b in range(jc):
        mx = max(mx, Rt[b] + Lf[b])
        I += mx * W[b]
    I += mx * (0.5 * math.erfc(rn * w * jc / math.sqrt(2)) + 1e-15)
    for b in range(jc, NB):
        d = Rt[b] + Lf[b] - mx
        if d > 0:
            I += d * W[b]
    c0 = rn / math.sqrt(2 * math.pi)
    I += c0 * tail
    C = 0.0
    base = n * def_E + Ht * LAM[i1]
    for k in range(i1 - 1, -1, -1):
        z = 1 / Y[k + 1]
        g = z * (1 + 2 * z) / (1 + 3 * z + (1 + q) * z * z) - tau
        if g <= 0:
            return np.inf
        I += c0 * (Y[k + 1] - Y[k]) * math.exp(base - n * C)
        C += (Y[k + 1] - Y[k]) * g
        if n * C > 60:
            I += c0 * Y[k] * math.exp(base - n * C)
            break
    return math.log(tau * I)


WT = {}


def BU(n, K, t):
    Ht = K + c.en[n]
    q = c.qmax(Ht / n)
    if n not in WT:
        WT[n] = weights(n, w0, NB)
    best = 1000000000.0
    for f in (1.12, 1.25, 1.4):
        # three starts of the monomer part, each valid for all n >= n0
        s1 = min(0.64, max(t * f, t + 1.7 * t / math.sqrt(n)))
        i1 = max(N1, int(np.searchsorted(-S, -s1)))
        best = min(best, core(n, Ht, q, t, i1, WT[n], S, Y, LS, LAM, w0, NB, UM))
    return best + c.MG


if __name__ == '__main__':
    print('BU against U at n0:', [(n, K, t, round(BU(n, K, t), 5), round(T.Ut(n, K, t), 5)) for n in (100,
        1000) for K in (0.1, 1.0) for t in (0.5, 0.3, 0.15)], flush=True)
    for n0 in map(int, sys.argv[1].split(',')):
        r = [crit(n0, K, U=lambda t: BU(n0, K, t)) for K in Ks]
        print(json.dumps(dict(n0=n0, need=[None if x[0] is None else math.ceil(100000.0 * x[0]) / 100000.0
            for x in r], bad=[(K, x[2]) for K, x in zip(Ks, r) if x[0] is None],
            steps=max((x[1] for x in r)), room=min([x[2] for x in r if x[0] is not None] + [9]))),
            flush=True)
