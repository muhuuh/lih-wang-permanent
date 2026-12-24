"""Theorem 1 (every order n >= 100000): the comparisons of sections 9 and 10 of
part6_large_orders.md, with whole numbers only.

    python levels.py

A number x is stored as an integer close to 10^9 x. Every step is rounded in the safe
direction. Floating point numbers only propose the integer B at which a bound is evaluated.
"""
from math import isqrt

n0 = 100000
Q = 10**9
PARTS = 256                 # intervals for t
STEP = 20*Q//1000           # width of the intervals for the share b


def up(x, y):               # x/y rounded up
    return -(-x // y)


def mul(a, b):              # a*b rounded up
    return up(a*b, Q)


def div(a, b):              # a/b rounded up
    return up(a*Q, b)


def root(a):                # square root, rounded up
    return isqrt(a*Q) + 1


def first(n, N, k, iV, c, p, F):
    """Upper bound for the number K(t) of (7.1), which bounds the first columns."""
    U = c + up(k*iV, n)
    A = div(U, p)
    M = up(n*root(k*mul(U, F)), N)
    y = root(A) + root(A + 4*M)
    return min(k*iV, up(mul(y, y), 4))


def cell(n, k, h, H, b, c):
    """Lower bound for G(A)/H(A), if h <= H(A) <= H and the first k columns carry a share
    between b and c."""
    N = n - k
    q = Q - b                                           # upper bound for 1 - share
    a = root(up(mul(2*H, c), k))                        # (8.1)
    u = up(n*a, n - 1)
    assert u < Q
    iV = up(Q*Q, 2*h)                                   # 1/V with V = 2H
    lam = Q - up(2*a, 3) + (a*a//Q)//2 - up(2*mul(a, mul(a, a)), 5)              # lambda(a), down
    C = up(n*(Q + up(u, 3) + up(mul(u, u), 6) + up(mul(u, mul(u, u)), 2)), n - 1)  # C(a), up
    gain = q*Q//C
    total = 0
    for i in range(1, PARTS):                           # the first interval counts as 0
        t = i*Q//PARTS
        p = t*N//n
        F = k*c + up(N*div(mul(q, Q - t), t), N - 1)
        T = div(iV, t) + up(5*q, 3)
        d0 = 2*root(up(mul(F, iV + q), N)) + up(2*(Q - p)*T, N*t)
        d1 = up(2*Q*T, N*t)
        d2 = up(4*Q*Q*(first(n, N, k, iV, c, p, F) + mul(Q - t, T)), N*t*t)
        d3 = up((Q - p)*n*Q, 2*N*t)
        x = max(Q, int(Q*(float(d3*q)/(2*d2*Q))**(1/3)))
        B = Q + x                                       # any B >= 2 is allowed
        S = q + up(2*mul(B, q), N - 1) + up(mul(mul(B, B), F), N)
        loss = d0 + mul(d1, B) + mul(d2, mul(x, B)) + div(mul(d3, S), x)
        total += max(0, gain - loss)
    mean = total//PARTS - up(Q, N)
    return b + lam*mean//Q - up(Q*Q*k*k, 4*n*N*h)


def main():
    ok = True
    least = None
    print(f'n >= {n0}. Lower bounds for G(A)/H(A) and what is needed')
    h = 204*Q//1000
    while h < 1455*Q//1000:
        H = min(1455*Q//1000, h*110//100)
        k = (17*h + Q//2)//Q + 1
        need = next(c for v, c in ((225, 5990), (250, 6070), (275, 6150), (1710, 6221)) if H <= v*Q//1000)*Q//10000
        # A share of at least .73 is enough by itself
        assert 730*Q//1000 - up(Q*Q*k*k, 4*n0*(n0 - k)*h) > need
        x, b = min((cell(n0, k, h, H, b, b + STEP), b) for b in range(0, 730*Q//1000, STEP))
        print(f'H from {h/Q:.4f} to {H/Q:.4f}  k = {k:2d}  G/H >= {x//1000/10**6:.6f} (at the share {b/Q:.2f})  '
              f'needed {need/Q:.4f}  {"ok" if x > need else "TOO SMALL"}')
        ok = ok and x > need
        least = x - need if least is None else min(least, x - need)
        h = H
    print(f'smallest room {least//1000/10**6:.6f}')
    print('ALL CHECKS PASSED' if ok else 'NOT ENOUGH')


if __name__ == '__main__':
    main()
