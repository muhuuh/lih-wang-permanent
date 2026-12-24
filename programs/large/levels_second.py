"""Second program for Theorem 1 (every order n >= 100000), written from the formulas of
part6_large_orders.md only: decimal numbers with 30 digits, every operation rounded up or down,
other cells and another choice of B than in levels.py.

    python levels_second.py
"""
from decimal import Decimal as D, Context, ROUND_CEILING, ROUND_FLOOR, getcontext

getcontext().prec = 80      # +, - and * between numbers of 30 digits are exact, all other steps use U or L
U = Context(prec=30, rounding=ROUND_CEILING)
L = Context(prec=30, rounding=ROUND_FLOOR)
n = D(100000)
PARTS = 300
ONE = D(1)


def su(*x):                 # sum, rounded up
    s = D(0)
    for y in x:
        s = U.add(s, y)
    return s


def pu(*x):                 # product of nonnegative numbers, rounded up
    s = ONE
    for y in x:
        s = U.multiply(s, y)
    return s


def pl(*x):                 # the same, rounded down
    s = ONE
    for y in x:
        s = L.multiply(s, y)
    return s


def share(k, h, H, b, c):
    """Lower bound for G(A)/H(A) on the cell h <= H(A) <= H, b <= share <= c."""
    N = n - k
    q = ONE - b
    a = U.sqrt(U.divide(pu(D(2), c, H), k))
    a = U.next_plus(a)                                  # sqrt rounds to the nearest number
    u = U.divide(pu(n, a), n - 1)
    assert u < 1
    lam = L.subtract(L.add(L.subtract(ONE, U.divide(2*a, D(3))), L.divide(pl(a, a), D(2))),
                     U.divide(pu(D(2), a, a, a), D(5)))
    C = pu(U.divide(n, n - 1), su(ONE, U.divide(u, D(3)), U.divide(pu(u, u), D(6)), U.divide(pu(u, u, u), D(2))))
    gain = L.divide(q, C)
    iV = U.divide(ONE, 2*h)
    total = D(0)
    B = D(2)
    for i in range(1, PARTS):
        t0, t1 = L.divide(D(i), D(PARTS)), U.divide(D(i), D(PARTS))     # t between t0 and t1
        r = U.subtract(ONE, t0)                                         # 1 - t
        p1 = U.subtract(ONE, L.divide(pl(t0, N), n))                    # 1 - p
        F = su(pu(k, c), U.divide(pu(q, N, r), pl(N - 1, t0)))
        T = su(U.divide(iV, t0), U.divide(5*q, D(3)))
        Nt = pl(N, t0)
        fix = su(pu(D(2), U.next_plus(U.sqrt(U.divide(pu(F, su(iV, q)), N)))), U.divide(pu(D(2), p1, T), Nt))
        c1 = U.divide(pu(D(2), T), Nt)
        # K(t) of (7.1)
        share_first = su(c, U.divide(pu(k, iV), n))
        A = U.divide(share_first, L.divide(pl(t0, N), n))
        M = pu(U.divide(n, N), U.next_plus(U.sqrt(pu(k, share_first, F))))
        y = U.divide(su(U.next_plus(U.sqrt(A)), U.next_plus(U.sqrt(su(A, pu(D(4), M))))), D(2))
        K = min(pu(k, iV), pu(y, y))
        c2 = U.divide(pu(D(4), su(K, pu(r, T))), pl(Nt, t0))
        c3 = U.divide(pu(p1, n), 2*Nt)

        def loss(B):
            S = su(q, U.divide(pu(D(2), B, q), N - 1), U.divide(pu(B, B, F), N))
            return su(fix, pu(c1, B), pu(c2, B, B - 1), U.divide(pu(c3, S), B - 1))
        # B is increased in steps of 3 percent as long as this lowers the loss
        if i == 1:
            B = D(2)
        best = loss(B)
        while True:
            B2 = (B*D('1.03')).quantize(D('.001'))
            v = loss(B2)
            if v >= best:
                break
            B, best = B2, v
        if best < gain:
            total = L.add(total, L.subtract(gain, best))
    mean = L.subtract(L.divide(total, D(PARTS)), U.divide(ONE, N))
    start = U.divide(D(k*k), pl(D(4), n, N, h))
    x = pl(lam, mean) if mean > 0 else pu(lam, -mean)*-1
    return L.subtract(L.add(b, x), start)


NEED = [(D('.225'), D('.599')), (D('.25'), D('.607')), (D('.275'), D('.615')), (D('1.71'), D('.6221'))]
# The cells for H, with the ends of the ranges of Proposition 3 among them
ends = [D(x) for x in ('.204 .2145 .225 .2375 .25 .2625 .275 .29 .305 .32 .34 .36 .385 .41 .44 .47 .505 .54 .58 '
                       '.62 .665 .71 .76 .815 .87 .93 1 1.07 1.145 1.225 1.31 1.4 1.455').split()]
ok = True
room = None
for h, H in zip(ends, ends[1:]):
    need = next(c for v, c in NEED if H <= v)
    k = int(17*h + D('1.5'))
    assert D('.73') - U.divide(D(k*k), pl(D(4), n, n - k, h)) > need
    x = min(share(D(k), h, H, D(j)/50, D(j + 1)/50) for j in range(37))
    print(f'H from {h} to {H}  k = {k}  G/H >= {x.quantize(D("1e-6"), rounding=ROUND_FLOOR)}  needed {need}', flush=True)
    ok = ok and x > need
    room = x - need if room is None else min(room, x - need)
print('smallest room', room.quantize(D('1e-6'), rounding=ROUND_FLOOR))
print('ALL CHECKS PASSED' if ok else 'NOT ENOUGH')
