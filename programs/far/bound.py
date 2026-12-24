"""First program: an upper bound X(n,K) for log P_A(1/2), for every doubly stochastic
A of order n with H(A) <= K (sections 4.3 to 4.5 of part4_far_from_J.md).

P_A(1/2) = c_n int_0^oo e^n L(y) dy with y = s + 1/s - 2. Three pointwise bounds are
used for (1/n) log(e^n L), with eta = (H+e_n)/n:
  (m) E(s) + eta Lambda(s) for s <= .88,
  (c) T(y) - (1-q) PSI(y),
  (o) the value at y' minus int_y^y' g.
The table entries are computed with intervals of 90 bits and rounded outward to
doubles. Sums and exponentials are doubles, and the margin 1e-8 is added.
"""

import numba as nb, numpy as np, math, os, pickle
from mpmath import mp, iv
from profile import Lam
iv.prec = 90
mp.prec = 90
MG = 1e-08
Y = np.concatenate([np.arange(0, 40960) / 32768.0, 1.25 + np.arange(0, 11265) / 4096.0])
K = len(Y)


def up(x):
    return float(np.nextafter(float(mp.mpf(x.b)), np.inf))


def dn(x):
    return float(np.nextafter(float(mp.mpf(x.a)), -np.inf))


def build():
    E, T, PS, LA, D, U = ([], [], [], [], [], [])
    for v in Y:
        y = iv.mpf(float(v))
        s = 1 + y / 2 - iv.sqrt(y + y * y / 4)
        e = 1 - y - s - iv.log(2 * s)
        p = 1 / (1 + y)
        E.append(up(e))
        T.append(up(1 - y + iv.log((1 + y) / 2)))
        PS.append(dn(p - iv.log(1 + p)))
        if up(s) <= 0.88:
            LA.append(up(Lam(s, iv)))
        else:
            LA.append(np.inf)
        if v == 0.5:
            D.append(math.sqrt(3) / 2 * (1 + 1e-14))
            U.append(0.0)
        elif v == 0:
            D.append(0.0)
            U.append(-float(mp.sqrt(-2 * mp.mpf(e.b))))
        else:
            w = iv.sqrt(-2 * e)
            D.append(up(w * (1 - s) / abs(1 - 2 * s)))
            U.append(math.copysign(float(mp.mpf(w.mid)), v - 0.5))
    return tuple((np.array(a) for a in (E, T, PS, LA, D, U)))


fn = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'table_half.pkl')
if os.path.exists(fn):
    E, T, PS, LA, D, U = pickle.load(open(fn, 'rb'))
else:
    E, T, PS, LA, D, U = build()
    pickle.dump((E, T, PS, LA, D, U), open(fn, 'wb'))
ih = int(np.searchsorted(Y, 0.5))
assert Y[ih] == 0.5
# first node with s <= .88
i0 = int(np.argmax(np.isfinite(LA)))
assert (np.diff(E[:ih + 1]) > 0).all() and (np.diff(E[ih:]) < 0).all() and (np.diff(T) < 0).all() and (np.diff(PS) < 0).all() and (np.diff(LA[i0:]) < 0).all()
Emax = np.maximum(E[:-1], E[1:])
hh = np.diff(Y)
NM = 3000
# log d_m
lgd = np.array([0.0] + [float(mp.loggamma(m + 1) - m * mp.log(m)) for m in range(1, NM + 1)])
# e_n = n^2 h(1/n)
en = np.array([0.0, 1.0] + [float(n + n * (n - 1) * mp.log(1 - mp.mpf(1) / n)) for n in range(2, NM + 1)])


@nb.njit(cache=True)
def qmax(eta):
    # largest q in (0,1] with k(q) <= eta, k(q)=1+(1-q)log(1-q)/q, rounded up
    if eta >= 1:
        return 1.0
    a = 1e-12
    b = 1.0
    for _ in range(45):
        m = 0.5 * (a + b)
        if 1 + (1 - m) * math.log1p(-m) / m < eta:
            a = m
        else:
            b = m
    return min(1.0, b + 1e-09)


@nb.njit(cache=True)
def cells(n, Ht, q, E, Emax, T, PS, LA, Y, hh, out):
    # out[i] = upper bound of log(e^n L) on [Y_i,Y_{i+1}]
    m = len(Y)
    u = min(n * E[m - 1] + Ht * LA[m - 1], n * (T[m - 1] - (1 - q) * PS[m - 1]))
    mx = -1e+300
    for i in range(m - 2, -1, -1):
        # smallest g on the cell (right end)
        y1 = Y[i + 1]
        z = 1 / y1
        g = z * (1 + 2 * z) / (1 + 3 * z + (1 + q) * z * z) - 1
        # bound at the left node by the monomer inequality
        step = u - n * hh[i] * g
        c = min(n * Emax[i] + Ht * LA[i], n * (T[i] - (1 - q) * PS[i + 1]), max(u, step))
        out[i] = c
        if c > mx:
            mx = c
        u = min(step, n * E[i] + Ht * LA[i], n * (T[i] - (1 - q) * PS[i]))
    return mx


@nb.njit(cache=True)
def Xraw(n, Ht, ld, E, Emax, T, PS, LA, Y, hh, out):
    q = qmax(Ht / n)
    mx = cells(n, Ht, q, E, Emax, T, PS, LA, Y, hh, out)
    S = 0.0
    for i in range(len(hh)):
        d = out[i] - mx
        if d > -45:
            S += hh[i] * math.exp(d)
        else:
            S += hh[i] * 3e-20
    # tail: T concave, T'(y) = -y/(1+y)
    y = Y[-1]
    S += math.exp(n * T[-1] - mx) / (n * y / (1 + y))
    return math.log(n) - n - ld + mx + math.log(S)


buf = np.empty(K - 1)


def X(n, k):
    return Xraw(n, k + en[n], lgd[n], E, Emax, T, PS, LA, Y, hh, buf) + MG


def Gmax(eta):
    # sup over y in [0,4] of the pointwise bound of (1/n)log(e^n L); n-free
    return cells(1.0, eta, qmax(eta), E, Emax, T, PS, LA, Y, hh, buf)


def low(n, h):
    # corollary of Proposition 0.3: lower bound of log P_A(1) for H(A) >= h
    k = np.arange(n + 1)
    return max(0.0, float((k * ((h + en[n]) / n - 1) + lgd[n - k] - lgd[n]).max())) - MG
