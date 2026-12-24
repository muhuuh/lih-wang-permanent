"""Second program, all orders n >= n0 at once.

    python second_all_orders.py matching_bound.json 1000 [K1,K2,...]

It prints the smallest H from which on (LW) holds for every n >= n0. With a list of
numbers K it also prints need(n,K) for every n >= n0.
"""

import sys, math, numpy as np
import second_bound as C


def ell(n, H):
    Y = (1 + 2 * H) / n
    return H - 0.5 * math.log(1 + 2 * H) - 0.5 * (Y - math.log1p(Y)) - C.MARG


class Unif:
    def __init__(U, prof, n0, step=5e-05, top=6.0, t=0.5):
        U.n0 = n0
        U.t = t
        U.tau = tau = t / (1 - t)
        yt = (1 - t) ** 2 / t
        U.yt = yt
        step = step * 0.5 / t
        top = yt + 5.5 * 0.5 / t
        zone = 0.0003 * 0.5 / t
        ys = (1 - prof.smax) ** 2 / prof.smax * (1 + 1e-13)
        y = np.unique(np.concatenate([np.arange(0, yt, step), yt + np.arange(0, (top - yt) / step + 1) * step,
            [ys]]))
        s = C.sy(y)
        s[0] = 1
        U.y, U.s, U.ok = (y, s, y >= ys)
        U.lam = np.where(U.ok, prof.lam(np.minimum(s, prof.smax)), 1e+300)
        with np.errstate(all='ignore'):
            U.E = np.minimum(1 - tau * y - s - np.log(s / t), 0.0)
            u = np.sqrt(-2 * U.E)
            m = np.abs(tau - s / (1 - s))
            D = u / m
        i0 = int(np.argmin(np.abs(y - yt)))
        U.i0 = i0
        near = np.abs(y - yt) < zone
        # near y = 1/2: D rises in y, so bound D from above by the value at the first node beyond the
        # zone; D is used at right ends only
        jr = np.nonzero(near)[0][-1] + 1
        D[near] = D[jr]
        U.D = D * (1 + 1e-07)
        U.u = u
        U.u[i0] = 0.0
    def __call__(U, K):
        n0 = U.n0
        Ht = K + C.e_n(n0)
        q = C.qmax(Ht / n0)
        y, E = (U.y, U.E)
        z = 1 / np.maximum(y, 1e-300)
        with np.errstate(all='ignore'):
            g = z * (1 + 2 * z) / (1 + 3 * z + (1 + q) * z * z) - U.tau
        g[0] = 2 / (1 + q) - U.tau
        best = 1e+300
        phi = np.exp(np.minimum(Ht * U.lam, 700.0))
        ok1 = np.nonzero(U.ok & (y < U.yt * (1 - 1e-09)) & (E <= -1 / (2 * n0)) & (g > 0))[0]
        # left part from a node y1; take the best of several nodes y1
        W = 0.0001
        nb = int(6 / W)
        for i1 in ok1[np.linspace(0, len(ok1) - 1, 12).astype(int)]:
            # left: sqrt(n/2pi) e^(nE(y1)+Ht Lam(y1)) int_0^y1 exp(-n int_y^y1 g) dy ; g falls:
            # cellwise value at the right end
            h = np.diff(y[:i1 + 1])
            gr = g[1:i1 + 1]
            cum = np.concatenate([np.cumsum((h * gr)[::-1])[::-1], [0.0]])
            L = np.exp(-n0 * cum[1:])
            left = (L * -np.expm1(-n0 * gr * h) / (n0 * gr)).sum()
            left *= math.exp(n0 * E[i1] + Ht * U.lam[i1])
            # right part: value phi(left)D(right) on the u-interval of each cell, put on bins of
            # |u|, maximum per bin, both signs added
            a = phi[i1:-1] * U.D[i1 + 1:]
            sgn = y[i1:-1] >= U.yt * (1 - 1e-12)
            ua, ub = (U.u[i1:-1], U.u[i1 + 1:])
            lo = np.minimum(ua, ub)
            hi = np.maximum(ua, ub)
            S = np.zeros(nb)
            for sg in (True, False):
                B = np.zeros(nb)
                sel = sgn == sg
                l = np.maximum(((lo[sel] - 1e-09) / W).astype(int), 0)
                r = np.minimum(((hi[sel] + 1e-09) / W).astype(int), nb - 1)
                v = a[sel]
                for d in range(int((r - l).max()) + 1):
                    k = np.minimum(l + d, r)
                    np.maximum.at(B, k, v)
                S += B
            umax = U.u[-1]
            r0 = 1 / math.sqrt(n0)
            e = np.arange(nb + 1) * W
            k0 = int(r0 / W) + 1
            # running maximum, constant beyond, plus the excess
            run = np.maximum.accumulate(S[:k0])
            cst = run[-1]
            Sn = np.concatenate([run, np.maximum(S[k0:], cst)])
            from math import erf
            cdf = np.array([erf(z * math.sqrt(n0 / 2)) for z in e]) if not hasattr(U, 'cdf') else U.cdf
            U.cdf = cdf
            tot = (Sn * np.diff(cdf)).sum() / 2 + cst * (1 - cdf[-1]) / 2
            tail = math.sqrt(n0 / (2 * math.pi)) * math.exp(n0 * E[-1] + Ht * U.lam[-1]) / (n0 * (U.tau
                - U.s[-1] / (1 - U.s[-1])))
            best = min(best, tot + left * math.sqrt(n0 / (2 * math.pi)) + tail)
        return math.log(best * U.tau) + C.MARG


def cell(U, a, b):
    lo = ell(U.n0, a)
    if lo <= 0:
        return False
    u = 1.0
    goal = math.sqrt(C.Z0 / (2 * b))
    k = 0
    while u > goal:
        u1 = 2 * math.expm1(U(u * b)) / math.expm1(lo)
        k += 1
        if not u1 < u * (1 - 1e-09) or k > 200:
            return False
        u = u1
    return True


if __name__ == '__main__':
    pr = C.from_cert(sys.argv[1])
    for n0 in [int(z) for z in sys.argv[2].split(',')]:
        U = Unif(pr, n0)
        X = C.Upper(pr)
        print(sys.argv[1], 'n0', n0, 'B(1.6) = %.6f' % U(1.6), 'X(n0,1.6) = %.6f' % X(n0, 1.6), flush=True)
        b = 5.15
        w = 0.3
        cells = 0
        while True:
            a = b - w
            if a > 0 and cell(U, a, b):
                b = a
                cells += 1
                w *= 1.3
                continue
            w /= 2
            if w < 0.0004:
                break
        print(sys.argv[1], 'every n >=', n0, ': H from %.4f to 5.15,' % b, cells, 'cells', flush=True)
        if len(sys.argv) > 3:
            # Proposition 4.4 for all n >= n0
            for K in [float(z) for z in sys.argv[3].split(',')]:
                R = 2 * math.expm1(U(K)) * (1 + 1e-05)
                t = 0.5
                goal = math.sqrt(C.Z0 / (2 * K)) / 2
                k = 0
                ok = True
                while t > goal:
                    t1 = math.expm1(Unif(pr, n0, t=t)(K)) / R
                    k += 1
                    if not t1 < t * (1 - 1e-06) or k > 60:
                        ok = False
                        break
                    t = t1
                print(sys.argv[1], 'every n >=', n0, 'H <=', K, 'need %.6f c = %.4f' % (math.log1p(R),
                    math.log1p(R) / K), 'descent arrives', ok, k, '%.4f' % t, flush=True)
