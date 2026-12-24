"""Second program for Theorem 1 (every order n >= 28000), written by another agent from the
formulas alone, without levels.py. Double precision; after every operation (+, -, *, /
and the square root are rounded correctly) the result is moved one step in the safe direction.
Other cells and another choice of B than in levels.py.

    python levels_second.py
"""
from fractions import Fraction as Fr
import numpy as np

n = 28000
GRIDS = ((200, 768), (400, 1536), (800, 4096))     # intervals for the share b and for t. The next grid
ROOM = .004                                         # is used where the room is below .004
TOP = Fr(64, 100)                                   # larger shares are enough by Lemma 5 alone

INF = np.inf
up = lambda x: np.nextafter(x, INF)
dn = lambda x: np.nextafter(x, -INF)
au = lambda a, b: up(a + b)                 # names: a add, s subtract, m multiply, d divide, r root; u up, d down
ad = lambda a, b: dn(a + b)
sd = lambda a, b: dn(a - b)
mu = lambda a, b: up(a*b)                   # nonnegative arguments
du = lambda a, b: up(a/b)
dd = lambda a, b: dn(a/b)
ru = lambda a: up(np.sqrt(a))


def fu(f):                                  # smallest double that is not below the fraction
    x = float(f)
    return x if Fr(x) >= f else float(np.nextafter(x, INF))


def fd(f):
    x = float(f)
    return x if Fr(x) <= f else float(np.nextafter(x, -INF))


def needed(H):
    """Proposition 3, with v <= 2H"""
    for end, c in ((225, 5990), (250, 6070), (275, 6150), (1710, 6221)):
        if H <= Fr(end, 1000):
            return Fr(c, 10000)


def loss(B, d0, d1, d2, d3, q, FN, N):
    """Upper bound for D(t, B) of (7.3), B >= 2"""
    S = au(au(q, du(mu(mu(2.0, B), q), float(N - 1))), mu(up(B*B), FN))
    return au(au(d0, mu(d1, B)), au(mu(d2, up(B*B)), du(mu(d3, S), dn(B - 1.0))))


def band(k, Hlo, Hhi, mb, mt):
    """Lower bound for G(A)/H(A) on Hlo <= H <= Hhi, the smallest value over all shares, and the largest a"""
    N = n - k
    hl, hh = fd(Hlo), fu(Hhi)
    Vl = 2*hl
    pen = fu(Fr(k*k, 4*n*N)/Fr(hl))
    b0f = [Fr(i, mb) for i in range(mb) if Fr(i, mb) <= TOP]
    b0 = np.array([fd(x) for x in b0f])
    b1 = np.array([fu(x + Fr(1, mb)) for x in b0f])
    q = up(1.0 - b0)
    a = ru(du(mu(mu(2.0, b1), hh), float(k)))
    u = du(mu(float(n), a), float(n - 1))
    assert (a < 1).all() and (u < 1).all()
    lam = sd(ad(1.0, dd(dn(a*a), 2.0)), au(du(2*a, 3.0), du(2*up(up(a*a)*a), 5.0)))
    kap = mu(du(float(n), float(n - 1)), au(au(1.0, du(u, 3.0)), au(du(up(u*u), 6.0), du(up(up(u*u)*u), 2.0))))
    gain = dd(dn(1.0 - b0), kap)
    t = np.array([fd(Fr(j, mt)) for j in range(1, mt)])[None, :]     # the first interval counts as 0
    b1, q = b1[:, None], q[:, None]
    r = up(1.0 - t)
    F = au(mu(float(k), b1), mu(q, du(mu(du(float(N), float(N - 1)), r), t)))
    T = au(du(1.0, dn(t*Vl)), du(up(5*q), 3.0))
    p = dd(dn(t*float(N)), float(n))
    p1 = up(1.0 - p)
    iV = float(up(1.0/Vl))
    Om = au(b1, float(up(up(k/float(n))*iV)))
    A = du(Om, p)
    M = mu(float(up(n/float(N))), ru(mu(up(float(k)*Om), F)))
    K = np.minimum(up(au(ru(A), ru(au(A, 4*M)))**2)*(1 + 2**-50)/4, float(up(k*iV)))
    Nt = dn(float(N)*t)
    d0 = au(2*ru(du(mu(F, au(iV, q)), float(N))), du(mu(2*p1, T), Nt))
    d1 = du(2*T, Nt)
    d2 = du(au(K, mu(r, T)), dn(Nt*t))
    d3 = du(mu(p1, float(n)), 2*Nt)
    FN = du(F, float(N))
    # B by golden section. Every B >= 2 is allowed, so the rounding does not matter in the search
    f = lambda z: loss(np.exp(z), d0, d1, d2, d3, q, FN, N)
    shape = np.broadcast(d0, FN).shape
    lo, hi = np.full(shape, np.log(2.0)), np.full(shape, np.log(3000.0))
    g = (np.sqrt(5) - 1)/2
    x1, x2 = hi - g*(hi - lo), lo + g*(hi - lo)
    f1, f2 = f(x1), f(x2)
    for _ in range(26):
        c = f1 < f2
        hi, lo = np.where(c, x2, hi), np.where(c, lo, x1)
        y1, y2 = np.where(c, hi - g*(hi - lo), x2), np.where(c, x1, lo + g*(hi - lo))
        fn = f(np.where(c, y1, y2))
        f1, f2 = np.where(c, fn, f2), np.where(c, f1, fn)
        x1, x2 = y1, y2
    B = np.maximum(np.exp((lo + hi)/2), 2.0)
    D = loss(B, d0, d1, d2, d3, q, FN, N)
    # the sum of at most 4096 nonnegative doubles has a relative error far below 1e-12
    mean = dn(dn(np.maximum(0.0, sd(gain[:, None], D)).sum(axis=1)*(1 - 1e-12))/mt)
    val = dn(dn(b0 - pen) + dn(dn(lam*mean) - fu(Fr(1, N))))
    val = np.maximum(val, dn(b0 - pen))     # Lemma 5 alone is always allowed
    j = int(np.argmin(val))
    return float(val[j]), float(b0[j]), float(a[j])


def main():
    # intervals of H, in units of 10^-6. The ends of the ranges of Proposition 3 are among the ends
    ends = [204000]
    for e, ratio in ((225000, 1.035), (250000, 1.035), (275000, 1.035), (1200000, 1.035), (1455000, 1.02)):
        while ends[-1] < e:
            g = min(e, int(ends[-1]*ratio))
            ends.append(e if e - g < (g - ends[-1])//4 else g)
    room, k = None, 10
    print(f'n >= {n}. Lower bounds for G(A)/H(A) and what is needed')
    for lo, hi in zip(ends, ends[1:]):
        h, H = Fr(lo, 10**6), Fr(hi, 10**6)
        c = needed(H)
        k = max(range(max(2, k - 6), k + 9), key=lambda k: band(k, h, H, 40, 128)[0])
        assert TOP - Fr(k*k, 4*n*(n - k))/h > c + Fr(1, 100)
        for grid in GRIDS:
            x, b, a = band(k, h, H, *grid)
            d = float(Fr(x) - c)
            if d > ROOM:
                break
        print(f'H from {float(h):.6f} to {float(H):.6f}  k = {k:2d}  G/H >= {x - 5e-7:.6f} (at the share {b:.4f}, a = {a:.4f})  '
              f'needed {float(c):.4f}  {"ok" if d > 0 else "TOO SMALL"}', flush=True)
        room = d if room is None else min(room, d)
    print(f'smallest room {room - 5e-7:.6f}')
    print('ALL CHECKS PASSED' if room > 0 else 'NOT ENOUGH')


if __name__ == '__main__':
    main()
