"""First program, every t: an upper bound Ut(n,K,t) for log P_A(t), for every doubly
stochastic A of order n with H(A) <= K (section 4.8 of part4_far_from_J.md).

The three pointwise bounds of bound.py for general t, on a grid in s. On a cell the
logarithm is replaced by a linear function plus h^2/8 max |f''|, and the exponential of a
linear function is integrated exactly. Doubles, with the margin 1e-8.
"""

import numpy as np, numba as nb, math
from mpmath import mp
import bound as c
from profile import Lam
mp.prec = 90


def grid(N1=320, smin=0.001):
    d = -mp.log(mp.mpf(0.88)) / N1
    N = int(-math.log(smin) / float(d)) + 1
    s = np.array([float(mp.exp(-i * d)) for i in range(N + 1)])
    s[0] = 1.0
    s[N1] = 0.88
    f = lambda g: np.array([float(g(mp.mpf(float(v)))) for v in s])
    L = lambda v: -mp.log(1 - v * v)
    lam = np.full(N + 1, np.inf)
    lam[N1:] = [float(Lam(v, mp)) for v in map(mp.mpf, map(float, s[N1:]))]
    return (N1, s, f(lambda v: (1 - v) ** 2 / v), f(mp.log), lam)


N1, S, YS, LS, LAM = grid()
PP = 1 / (1 + YS)
PSI = PP - np.log1p(PP)
L1Y = np.log1p(YS)


@nb.njit(cache=True)
def ea(a, b):
    # mean of exp over the segment from a to b
    m = max(a, b)
    d = abs(a - b)
    if d < 1e-05:
        return math.exp(m) * (1 - d / 2 + d * d / 6)
    return math.exp(m) * -math.expm1(-d) / d


@nb.njit(cache=True)
def Uraw(n, Ht, q, ld, t, N1, S, Y, LS, LAM, PP, PSI, L1Y):
    tau = t / (1 - t)
    lt = math.log(t)
    N = len(S) - 1
    i = N1
    while i < N and (S[i] >= t * (1 - 1e-06) or n * (1 - tau * Y[i] - S[i] + lt - LS[i])
        + Ht * LAM[i] > -45.0):
        i += 1
    if S[i] >= 0.999 * t:
        return np.inf
    fm1 = n * (1 - tau * Y[i] - S[i] + lt - LS[i]) + Ht * LAM[i]
    fc1 = n * (1 - tau * Y[i] + lt + L1Y[i] - (1 - q) * PSI[i])
    u = min(fm1, fc1)
    # tail: E_t concave, Lam falls in y
    I = math.exp(fm1) / (n * (tau - S[i] / (1 - S[i])))
    while i > 0:
        i -= 1
        h = Y[i + 1] - Y[i]
        s = S[i]
        p = PP[i]
        z = 1 / Y[i + 1]
        g = z * (1 + 2 * z) / (1 + 3 * z + (1 + q) * z * z) - tau
        st = u - n * g * h
        J = ea(u, st)
        fc = n * (1 - tau * Y[i] + lt + L1Y[i] - (1 - q) * PSI[i])
        J = min(J, ea(fc, fc1) * math.exp(n * h * h / 8 * (p * p + (1 - q) * p ** 4 * (3 + 2 * p) / (1
            + p) ** 2)))
        u = min(st, fc)
        fc1 = fc
        if i >= N1:
            fm = n * (1 - tau * Y[i] - s + lt - LS[i]) + Ht * LAM[i]
            J = min(J, ea(fm, fm1) * math.exp(n * h * h / 8 * s * s / ((1 - s) ** 3 * (1 + s))))
            u = min(u, fm)
            fm1 = fm
        I += h * J
    return math.log(n) - n - ld + math.log(tau * I)


def Ut(n, K, t):
    Ht = K + c.en[n]
    return Uraw(n, Ht, c.qmax(Ht / n), c.lgd[n], t, N1, S, YS, LS, LAM, PP, PSI, L1Y) + c.MG
