"""Second program, written independently of bound.py: an upper bound for log P_A(t), and
H_1(n) for single orders.

    python second_bound.py matching_bound.json 8,9,10

Other nodes and another quadrature: where the logarithm of the integrand is concave a
tangent is used, Lambda is replaced by chords, and the exponential of a linear function
is integrated exactly. Doubles, with the margin 1e-8.
"""

import sys, json, os, math
import numpy as np, numba as nb
HERE = os.path.dirname(os.path.abspath(__file__))
Z0 = 0.1058
MARG = 1e-08


class Prof:
    """profile: smax and Lam(s) from the nodes of mu (mu = al + be s^2 on each interval)"""
    def __init__(P, S, M):
        P.S = np.array(S, float)
        P.M = np.array(M, float)
        P.smax = P.S[-1]
        P.be = np.diff(P.M) / np.diff(P.S ** 2)
        P.al = P.M[:-1] - P.be * P.S[:-1] ** 2
        L = -np.log1p(-P.S ** 2)
        P.L = L
        P.cum = np.concatenate([[0], np.cumsum((P.al + P.be) * np.diff(L) - P.be * np.diff(P.S ** 2))])
    def lam(P, s):
        i = np.clip(np.searchsorted(P.S, s, side='right') - 1, 0, len(P.al) - 1)
        return P.cum[i] + (P.al[i] + P.be[i]) * (-np.log1p(-s * s) - P.L[i]) - P.be[i] * (s * s - P.S[i] ** 2)


def from_cert(fn):
    from fractions import Fraction as Fr
    c = json.load(open(os.path.join(HERE, fn)))
    return Prof([float(Fr(z)) for z in c['mu_nodes_s']], [float(Fr(z)) for z in c['mu_nodes']])


def hh(a):
    return a + (1 - a) * math.log1p(-a) if a < 1 else 1.0


def e_n(n):
    return n * n * hh(1 / n) if n < 200 else 0.5 + sum((n ** (-k) / ((k + 1) * (k + 2)) for k in range(1,
        12)))


def qmax(eta):
    if eta >= 1:
        return 1.0
    lo, hi = (0.0, 1.0)
    for _ in range(60):
        m = (lo + hi) / 2
        if m > 0 and hh(m) / m < eta:
            lo = m
        else:
            hi = m
    return min(1.0, hi + 1e-12)


def logd(m):
    return 0.0 if m == 0 else math.lgamma(m + 1) - m * math.log(m)


def low(n, H):
    Ht = H + e_n(n)
    return max((k * (Ht / n - 1) + logd(n - k) - logd(n) for k in range(n + 1))) - MARG


@nb.njit(cache=True)
def _int(n, Ht, q, tau, lt, y, s, Lam, ok, ms):
    N = len(y)
    tot = 0.0
    u = 1e+300
    # tail beyond the last node: E_t concave, Lam falls
    sl = s[N - 1]
    El = 1 - tau * y[N - 1] - sl + lt - np.log(sl)
    slope = tau - sl / (1 - sl)
    node = n * El + Ht * Lam[N - 1]
    tot = np.exp(node) / (n * slope)
    u = node
    tail = tot
    for i in range(N - 2, -1, -1):
        h = y[i + 1] - y[i]
        ym = (y[i] + y[i + 1]) / 2
        best = 1e+300
        # bound (o)
        zr = 1 / y[i + 1]
        g = zr * (1 + 2 * zr) / (1 + 3 * zr + (1 + q) * zr * zr) - tau
        a = u - n * g * h / 2
        b = n * g * h / 2
        v = a + (np.log(np.sinh(b) / b) if abs(b) > 0.0001 else b * b / 6)
        best = v
        uo = u - n * g * h
        # bound (c), concave: tangent
        w = 1 + ym
        p = 1 / w
        psi = p - np.log1p(p)
        T = 1 - tau * ym + lt + np.log(w) - (1 - q) * psi
        Tp = -tau + p + (1 - q) * p * p / (w + 1)
        b = n * Tp * h / 2
        v = n * T + (np.log(np.sinh(b) / b) if abs(b) > 0.0001 else b * b / 6)
        best = min(best, v)
        w = 1 + y[i]
        p = 1 / w
        un = n * (1 - tau * y[i] + lt + np.log(w) - (1 - q) * (p - np.log1p(p)))
        if ok[i]:
            # bound (m)
            sm = ms[i]
            E = 1 - tau * ym - sm + lt - np.log(sm)
            b = (n * (sm / (1 - sm) - tau) * h + Ht * (Lam[i + 1] - Lam[i])) / 2
            v = n * E + Ht * (Lam[i] + Lam[i + 1]) / 2 + (np.log(np.sinh(b) / b)
                if abs(b) > 0.0001 else b * b / 6)
            best = min(best, v)
            un = min(un, n * (1 - tau * y[i] - s[i] + lt - np.log(s[i])) + Ht * Lam[i])
        tot += h * np.exp(best)
        u = min(un, uo)
    return (tot, tail)


def sy(y):
    return 2 / (2 + y + np.sqrt(y * y + 4 * y))


class Upper:
    def __init__(U, prof, step=0.0002, top=1000.0):
        y = np.expm1(step * np.arange(int(math.log1p(top) / step) + 2))
        ys = (1 - prof.smax) ** 2 / prof.smax * (1 + 1e-13)
        U.y = np.unique(np.concatenate([y, [ys]]))
        U.s = sy(U.y)
        U.s[0] = 1.0
        U.ok = U.y >= ys
        U.lam = np.where(U.ok, prof.lam(np.minimum(U.s, prof.smax)), 1e+300)
        U.ms = sy((U.y[1:] + U.y[:-1]) / 2)
    def __call__(U, n, K, t=0.5):
        """>= log P_A(t) for every A of order n with H(A) <= K"""
        Ht = min(K + e_n(n), n) * (1 + 1e-14)
        q = qmax(Ht / n)
        tau = t / (1 - t)
        # nodes up to 60 times the scale 1/t are enough; the tail is added exactly
        m = len(U.y) if t < 0.4 else np.searchsorted(U.y, 60.0)
        tot, tail = _int(n, Ht, q, tau, math.log(t), U.y[:m], U.s[:m], U.lam[:m], U.ok[:m], U.ms[:m - 1])
        lc = math.log(n) - n - logd(n)
        return math.log(tot * tau) + lc + MARG


def cell_ok(U, n, a, b, Z=Z0):
    lo = low(n, a)
    if lo <= 0:
        return (False, 0)
    u = 1.0
    goal = math.sqrt(Z / (2 * b))
    k = 0
    while u > goal:
        X = U(n, u * b)
        k += 1
        # e^X-1 <= e^X, e^lo-1 = e^lo(1-e^-lo)
        u1 = 2 * math.expm1(X) / math.expm1(lo) if lo < 300 else 2 * math.exp(X - lo) * (1
            + 1e-12) if X - lo < 0 else 9.0
        if not u1 < u * (1 - 1e-09) or k > 400:
            return (False, k)
        u = u1
    return (True, k)


def H1(U, n, wmin=0.0005):
    """smallest H from which on (up to n - e_n) all cells pass; from the top down"""
    b = n - e_n(n)
    w = b / 8
    cells = 0
    mx = 0
    while True:
        while True:
            a = max(b - w, 1e-06)
            ok, k = cell_ok(U, n, a, b)
            if ok:
                break
            w /= 2
            if w < wmin:
                return (b, cells, mx)
        cells += 1
        mx = max(mx, k)
        b = a
        w = min(w * 1.5, b / 4)


def need(U, n, K, t=0.5):
    return math.log1p(2 * math.expm1(U(n, K, t)) * (1 + 1e-05))


def descent(U, n, K, Z=Z0):
    """Proposition 4.4: from t = 1/2 down to sqrt(Z/(2K))/2; True if it arrives"""
    R = 2 * math.expm1(U(n, K)) * (1 + 1e-05)
    t = 0.5
    k = 0
    goal = math.sqrt(Z / (2 * K)) / 2
    while t > goal:
        t1 = math.expm1(U(n, K, t)) / R
        k += 1
        if not t1 < t * (1 - 1e-07) or k > 500:
            return (False, k, t)
        t = t1
    return (True, k, t)


if __name__ == '__main__':
    import time
    which = sys.argv[1]
    pr = from_cert(which)
    U = Upper(pr)
    ns = [int(z) for z in sys.argv[2].split(',')]
    for n in ns:
        t0 = time.time()
        r = H1(U, n)
        print(which, 'n', n, 'H1 = %.4f' % r[0], 'cells', r[1], 'max steps', r[2],
            '%.1fs' % (time.time() - t0), flush=True)
    if len(sys.argv) > 3:
        for n in [int(z) for z in sys.argv[3].split(',')]:
            for K in [float(z) for z in sys.argv[4].split(',')]:
                nd = need(U, n, K)
                print(which, 'n', n, 'H', K, 'need %.6f' % nd, 'c = %.4f' % (nd / K), 'descent', descent(U, n,
                    K), flush=True)
