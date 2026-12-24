"""First program, all orders n >= n0 at once (section 4.7 of part4_far_from_J.md).

    python all_orders.py 1000

B(n0,K) bounds log P_A(1/2) for every n >= n0 and every doubly stochastic A of order n
with H(A) <= K. For very large H the bound P_A(1/2) <= max e^n L is enough.
"""

import sys, math, numpy as np, numba as nb
import bound as c
from orders import whole, descend
W_ = 0.0001
UM = 2.2
NB = int(round(UM / W_))
D, U, Y = (c.D, c.U, c.Y)
assert (np.diff(D) > 0).all() and (np.diff(U) > 0).all()


@nb.njit(cache=True)
def Ph(x):
    return 0.5 * math.erfc(-x / math.sqrt(2))


@nb.njit(cache=True)
def weights(n, w, NB):
    r = math.sqrt(n)
    o = np.empty(NB)
    for j in range(NB):
        o[j] = 0.5 * (math.erfc(r * w * j / math.sqrt(2)) - math.erfc(r * w * (j + 1) / math.sqrt(2))) + 1e-15
    return o


@nb.njit(cache=True)
def core(n, Ht, q, i1, kt, W, LA, D, U, Y, E, T, w, NB):
    Rt = np.zeros(NB)
    Lf = np.zeros(NB)
    e = 1e-09
    for k in range(i1, len(Y) - 1):
        # cell [Y_k,Y_{k+1}]: phi*D <= exp(Ht LA[k]) D[k+1]
        A = math.exp(Ht * LA[k]) * D[k + 1]
        a0 = U[k]
        a1 = U[k + 1]
        if a0 >= 0:
            l = a0
            r = a1
            S = Rt
        else:
            l = -a1
            r = -a0
            S = Lf
        i = max(0, int((l - e) / w)) if l > e else 0
        j = min(NB - 1, int((r + e) / w))
        for b in range(i, j + 1):
            if A > S[b]:
                S[b] = A
    # running maximum up to |u| = n0^(-1/2), constant from there on, plus the excess
    rn = math.sqrt(n)
    jc = int(1 / rn / w) + 1
    mx = 0.0
    I = 0.0
    for j in range(jc):
        mx = max(mx, Rt[j] + Lf[j])
        I += mx * W[j]
    I += mx * (0.5 * math.erfc(rn * w * jc / math.sqrt(2)) + 1e-15)
    for j in range(jc, NB):
        d = Rt[j] + Lf[j] - mx
        if d > 0:
            I += d * W[j]
    # column tail
    c0 = rn / math.sqrt(2 * math.pi)
    y = Y[kt]
    I += c0 * math.exp(n * T[kt]) / (n * y / (1 + y))
    # monomer part on [0,Y_{i1}]
    C = 0.0
    base = n * E[i1] + Ht * LA[i1]
    for k in range(i1 - 1, -1, -1):
        I += c0 * (Y[k + 1] - Y[k]) * math.exp(base - n * C)
        z = 1 / Y[k + 1]
        g = z * (1 + 2 * z) / (1 + 3 * z + (1 + q) * z * z) - 1
        if g <= 0:
            return np.inf
        C += (Y[k + 1] - Y[k]) * g
    return math.log(I)


kt = int(np.argmax(U >= UM)) - 1
WT = {}


def B(n, K, i1):
    Ht = K + c.en[n]
    assert np.isfinite(c.LA[i1]) and c.E[i1] <= -1 / (2 * n) and (U[kt] < UM) and (c.T[kt] < 0)
    if n not in WT:
        WT[n] = weights(n, W_, NB)
    return core(n, Ht, c.qmax(Ht / n), i1, kt, WT[n], c.LA, D, U, Y, c.E, c.T, W_, NB) + c.MG


def lowu(n, h):
    # rises in n and in h
    v = (1 + 2 * h) / n
    return h - 0.5 * math.log(1 + 2 * h) - 0.5 * (v - math.log1p(v)) - c.MG


def slope(emin=0.002, r=1.002):
    cm = max((c.Emax[c.i0:] / emin + c.LA[c.i0:-1]).max(), 0)
    q = c.qmax(emin)
    y1 = Y[c.i0]
    z = 1 / y1
    # eta <= emin: (E/eta+Lam) rises in eta; left of y1 negative
    assert c.E[c.i0] + emin * c.LA[c.i0] < 0 and z * (1 + 2 * z) / (1 + 3 * z + (1 + q) * z * z) > 1
    e = emin
    best = (cm, 0.0)
    while e < 1:
        f = min(1.0, e * r)
        g = (c.Gmax(f) + 1e-09) / e
        best = max(best, (g, f))
        e = f
    return (best, cm)


if __name__ == '__main__':
    (cs, at), cm = slope()
    cs = math.ceil(cs * 10000.0) / 10000.0
    print('c = sup Gmax(eta)/eta <= %.4f (at eta %.3f); for eta <= 0.002: %.4f' % (cs, at, cm))
    for n0 in [int(v) for v in sys.argv[1].split(',')]:
        e = c.en[n0]
        Hs = None
        for h in np.arange(3, 30, 0.05):
            l = h - 0.5 * math.log(1 + 2 * h) - 0.5 * (2 - math.log(3)) - 1e-09
            u0 = math.sqrt(0.1058 / (2 * h))
            one = l - math.log(2) - cs * (h + e)
            two = math.log(u0 / 2) + math.log(math.expm1(l)) - cs * (u0 * h + e)
            mono = 1 - cs - 1 / (1 + 2 * h) > 0 and -1 / (2 * h) + 1 - 1 / (1
                + 2 * h) > cs * math.sqrt(0.1058 / 2) / (2 * math.sqrt(h))
            if one > 0.01 and two > 0.01 and mono:
                Hs = float(h)
                break
        print('n >= %d: the simple bound covers H >= %.2f (margins %.3f, %.3f)' % (n0, Hs, one, two))
        cand = [i for i in range(c.i0, c.ih, 400) if c.E[i] <= -1 / (2 * n0)]
        i1 = min(((B(n0, 1.7, i), i) for i in cand))[1]
        h, m, k = descend(n0, Hs, 0.1058, X=lambda n, K: B(n, K, i1), low=lowu)
        print('all n >= %d: (LW) for every H in [%.6f, %.2f] (cells %d, steps %d), start y1 = %.4f; B(1.7) = %.6f, X(n0,1.7) = %.6f' % (n0, h, Hs, m, k, Y[i1], B(n0, 1.7, i1), c.X(n0, 1.7)), flush=True)
