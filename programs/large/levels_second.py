"""Second program for Theorem 1 (every order n >= 10400). Another agent wrote the calculation of
the number R from the formulas, before it had seen the first program. Double precision: +, -, *,
/ and the square root are rounded correctly, and after every operation the result is moved one
step in the safe direction. The program does not read thresholds.txt. It uses other intervals of
H and other cells, and it finds its own numbers tau_k before it checks them with Lemma 12 of
part6_large_orders.md.

    python levels_second.py                 all intervals of H
    python levels_second.py PART PARTS      only every PARTS-th interval, PART = 0, 1, ...
"""
import math
import sys
from fractions import Fraction as Fr
import numpy as np

n = 10400
ROOM = .0003                            # more than what Proposition 3 needs
INF = np.inf


def up(x): return np.nextafter(x, INF)
def dn(x): return np.nextafter(x, -INF)
def au(a, b): return up(a + b)          # names: a add, s subtract, m multiply, d divide, r root
def ad(a, b): return dn(a + b)          # u rounded up, d rounded down
def su(a, b): return up(a - b)
def sd(a, b): return dn(a - b)
def mu(a, b): return up(a*b)            # nonnegative arguments
def md(a, b): return dn(a*b)
def du(a, b): return up(a/b)
def dd(a, b): return dn(a/b)
def ru(a): return up(np.sqrt(a))


def fd(p, q=1):                         # largest double that is not above p/q (up to one step)
    x = p/q
    return x if Fr(x) <= Fr(p, q) else float(dn(x))


def fu(p, q=1):
    x = p/q
    return x if Fr(x) >= Fr(p, q) else float(up(x))


GAMMA = float(up(up(4.0/dn(3.0*dn(math.sqrt(3.0))))))       # >= 4/(3 sqrt 3)
C0 = 0.6137                                                 # <= 2(1 - log 2) = .613705...
assert C0 < 2*(1 - math.log(2)) - 1e-9 and GAMMA > 0.7698003589195010


def lam(y):
    """lower bound for lambda(y) of (8.2), 0 <= y < 1"""
    pos, neg, pu, pl = np.ones_like(y), np.zeros_like(y), np.ones_like(y), np.ones_like(y)
    for i in range(1, 10):
        pu, pl = mu(pu, y), np.maximum(0.0, md(pl, y))
        if i % 2:
            neg = au(neg, du(2*pu, float(i + 2)))
        else:
            pos = ad(pos, dd(2*pl, float(i + 2)))
    return sd(pos, neg)


def kappa(u):
    s, p = np.ones_like(u), np.ones_like(u)
    for i in range(1, 8):
        p = mu(p, u)
        s = au(s, du(2*p, float((i + 1)*(i + 2))))
    return mu(du(float(n), float(n - 1)), au(s, du(2*mu(p, u), 9.0)))


def grid(cells, store={}):
    """t0, 1 - t0 and 1 - t1 for the cells number 1, 2, ... These are exact doubles."""
    if cells not in store:
        assert cells & (cells - 1) == 0
        j = np.arange(1, cells)
        store[cells] = ((j/cells)[None, :], ((cells - j)/cells)[None, :], ((cells - j - 1)/cells)[None, :])
    return store[cells]


def box(k, h, H, b, c, e, cells):
    """Lower bound for the number R of (8.3), for arrays b = b_-, c = b_+ and e"""
    b, c, e = (np.atleast_1d(np.asarray(x, float)) for x in (b, c, e))
    N, kf = float(n - k), float(k)
    iV = float(du(1.0, 2*h))
    pen = float(du(kf*kf, dn(dn(4.0*n*N)*h)))
    a = ru(mu(2*H, e))
    u = du(mu(float(n), a), float(n - 1))
    ok = (a < 0.999) & (u < 0.999)
    a, u = np.where(ok, a, 0.5), np.where(ok, u, 0.5)
    kb = mu(kf, c)
    Om = au(c, float(du(mu(kf, iV), float(n))))
    y = np.maximum(0.0, sd(dd(dn(1.0 - b), kappa(u)), du(kb, N)))[:, None]
    a, kb, Om = a[:, None], kb[:, None], Om[:, None]
    t, w, w1 = grid(cells)
    l = dn(t*N)
    ip = du(float(n), l)                                    # 1/p
    ql = du(up(1.0 - dn(l/n)), l)                           # (1-p)/l
    tV = du(iV, t)
    t2N = dn(dn(t*t)*N)
    nN = float(du(float(n), N))
    ap = au(a, np.minimum(a, ru(ql)))
    good = (ap < 0.999) & (y > 0) & (w1 > 0)
    ap = np.where(good, ap, 0.5)
    L = lam(ap)
    Ph = mu(up(nN*nN), au(kb, mu(y, du(w, t))))
    K = np.minimum(float(mu(kf, iV)), au(mu(Om, ip), ru(mu(mu(kf, Om), Ph))))
    if k == 0:
        K = np.zeros_like(Ph)
    W = au(K, mu(w, au(tV, du(mu(L, y), C0))))
    ze = mu(mu(up(ip - 1.0), GAMMA), ru(du(mu(mu(8*W, w), y), l)))
    g = du(2*Ph, l)
    M = 0.5*au(au(g, 2*ze), ru(mu(g, au(g, 4*ze))))
    D = au(du(2*au(tV, y), l), mu(au(up(ap*ap), du(2.0, l)), y))
    D = au(au(D, du(iV, t2N)), au(du(4*W, t2N), du(M, np.where(w1 > 0, w1, 1.0))))
    f = np.where(good, np.maximum(0.0, md(L, np.maximum(0.0, sd(y, D)))), 0.0)
    # sums of less than 2^13 nonnegative doubles have a relative error far below 1e-11
    mean = dn(dn(f.sum(axis=1)*(1 - 1e-11))/cells)
    df = np.diff(f, axis=1, prepend=0.0)
    rise = up(up(np.where(df > 0, up(df), 0.0).sum(axis=1)*(1 + 1e-11))/N)
    start = sd(b, pen)
    return np.maximum(start, np.where(ok, sd(ad(start, mean), rise), start))


def intervals():
    """[h, H] from .204 to 1.455 with the cuts .225, .25, .275"""
    ends = [fd(204, 1000)]
    for z, ratio in ((fd(225, 1000), 1.02), (fd(250, 1000), 1.02), (fd(275, 1000), 1.02), (1.2, 1.02), (1.35, 1.006),
                     (1.42, 1.003), (fu(1455, 1000), 1.001)):
        s = ends[-1]
        m = max(1, math.ceil(math.log(z/s)/math.log(ratio) - 1e-9))
        ends += [s*(z/s)**(j/m) for j in range(1, m)] + [z]
    return list(zip(ends, ends[1:]))


def needed(H):
    """Proposition 3, with v <= 2H"""
    for z, x in ((225, 5990), (250, 6070), (275, 6150), (1455, 6221)):
        if H <= fu(z, 1000):
            return fu(x, 10**4)


def propose(h, H, goal, cells, parts):
    """The numbers tau_k. This is only a search, nothing in it has to be proved."""
    tau = [0.0]
    for k in range(400):
        x, top = tau[-1], goal + k*k/(4.0*n*(n - k)*h)
        if x >= top:
            return tau
        g = np.zeros(2) if k == 0 else x + (top - x)*np.linspace(0, 1, parts + 1)**2.5
        b, c = g[:-1], g[1:]
        cap = np.minimum(1.0 - b, c/k) if k else 1.0 - b
        left = box(k, h, H, b, c, cap, cells) < goal    # the parts where the next share matters
        if not left.any():
            return tau
        b, c, hi = b[left], c[left], np.minimum(cap, 0.45/H)[left]
        lo = np.zeros_like(b)
        for _ in range(20):                             # only parts that can give the smallest b + lo stay
            m = (lo + hi)/2
            ok = box(k, h, H, b, c, m, cells) >= goal
            lo, hi = np.where(ok, m, lo), np.where(ok, hi, m)
            stay = b + lo <= (b + hi).min()
            b, c, lo, hi = b[stay], c[stay], lo[stay], hi[stay]
        nxt = float((b + lo).min()) - 1e-7
        if nxt <= x + 1e-9:
            return None
        tau.append(nxt)
    return None


def check(h, H, goal, cells, tau):
    """Lemma 12. Returns the number of boxes and the smallest R - goal, or None."""
    assert tau[0] == 0.0 and all(x <= y for x, y in zip(tau, tau[1:]))
    boxes, room = 0, INF
    for k, x in enumerate(tau):
        last = k == len(tau) - 1
        top = float(au(goal, du(float(k*k), dn(dn(4.0*n*(n - k))*h))))
        if x >= top:
            break
        if k == 0:
            b = c = np.array([0.0])
        else:
            g = np.linspace(x, top if last else min(top, tau[k + 1]), 9)
            b, c = g[:-1], g[1:]
        while len(b):
            e = up(1.0 - b)
            if k:
                e = np.minimum(e, du(c, float(k)))
            if not last:
                e = np.minimum(e, np.maximum(0.0, su(tau[k + 1], b)))
            R = box(k, h, H, b, c, e, cells)
            boxes += len(b)
            bad = ~(R >= goal)
            if (~bad).any():
                room = min(room, float((R[~bad] - goal).min()))
            b, c = b[bad], c[bad]
            if len(b):
                if k == 0 or (c - b).min() < 2e-7:
                    return None
                m = (b + c)/2
                b, c = np.concatenate([b, m]), np.concatenate([m, c])
    return boxes, room


def main():
    part, parts = (int(x) for x in sys.argv[1:3]) if len(sys.argv) > 2 else (0, 1)
    print(f'n >= {n}. log P(A) >= (needed + {ROOM}) H(A) on every interval of H')
    ok = True
    for z, (h, H) in enumerate(intervals()):
        if z % parts != part:
            continue
        goal, result = float(up(needed(H) + ROOM)), None
        first = 512 if H < 1.39 else 1024 if H < 1.42 else 2048
        for cells, cut in ((first, 24), (2*first, 48), (4*first, 96)):
            tau = propose(h, H, goal, cells, cut)
            result = tau and check(h, H, goal, cells, tau)
            if result:
                break
        print(f'H from {h:.6f} to {H:.6f}  needed {needed(H):.4f}  '
              + (f'k up to {len(tau) - 1:3d}  cells {cells:4d}  boxes {result[0]:5d}  ok' if result else 'NOT ENOUGH'), flush=True)
        ok = ok and bool(result)
    print('ALL CHECKS PASSED' if ok else 'NOT ENOUGH')


if __name__ == '__main__':
    main()
