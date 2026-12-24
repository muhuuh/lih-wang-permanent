"""Theorem 1 (every order n >= 28000): the comparisons of sections 9 and 10 of
part6_large_orders.md, with whole numbers only.

    python levels.py

A number x is stored as an integer close to 10^12 x. Every step is rounded in the safe
direction. Floating point numbers only propose the integer B at which a bound is evaluated.
"""
from math import isqrt

n0 = 28000
Q = 10**12
SHARES = 144                # intervals of length 1/144 for the share b
COARSE, FINE = 640, 1536    # intervals for t. Where the room is below .002, the interval of b is
SPLIT = 3                   # divided into three parts, and the fine intervals for t are used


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


def propose(d1, d2, d3, q, f):
    """x = B - 1 near the minimum of the loss, by Newton's method in floating point"""
    x = (d3*(q + f)/(2*d2))**(1/3)
    for _ in range(4):
        x -= (x*x*(d1 + 2*d2*(1 + x) + d3*f) - d3*(q + f))/(2*x*(d1 + 2*d2*(1 + x) + d3*f) + 2*d2*x*x)
    return max(Q, int(Q*x))


def cell(n, k, h, H, b, c, parts):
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
    for i in range(1, parts):                           # the first interval counts as 0
        t = i*Q//parts
        p = t*N//n
        F = k*c + up(N*div(mul(q, Q - t), t), N - 1)
        T = div(iV, t) + up(5*q, 3)
        d0 = 2*root(up(mul(F, iV + q), N)) + up(2*(Q - p)*T, N*t)
        d1 = up(2*Q*T, N*t)
        d2 = up(Q*Q*(first(n, N, k, iV, c, p, F) + mul(Q - t, T)), N*t*t)
        d3 = up((Q - p)*n*Q, 2*N*t)
        B = Q + (x := propose(d1/Q, d2/Q, d3/Q, q/Q, F/Q/N))     # any B >= 2 is allowed
        S = q + up(2*mul(B, q), N - 1) + up(mul(mul(B, B), F), N)
        loss = d0 + mul(d1, B) + mul(d2, mul(B, B)) + div(mul(d3, S), x)
        total += max(0, gain - loss)
    mean = total//parts - up(Q, N)
    return b + lam*mean//Q - up(Q*Q*k*k, 4*n*N*h)


def main():
    ok = True
    least = None
    print(f'n >= {n0}. Lower bounds for G(A)/H(A) and what is needed')
    h = 204*Q//1000
    while h < 1455*Q//1000:
        # intervals of H with the ratio 1.035 (1.015 from 1.2 on), and the ends .225, .25 and .275 among them
        H = min([h*(1035 if h < 12*Q//10 else 1015)//1000, 1455*Q//1000] + [v*Q//1000 for v in (225, 250, 275) if v*Q//1000 > h])
        k = (96*h//10 + 117*Q//10)//Q
        need = next(c for v, c in ((225, 5990), (250, 6070), (275, 6150), (1710, 6221)) if H <= v*Q//1000)*Q//10000
        # A share of at least 92/144 is enough by itself
        assert 92*Q//SHARES - up(Q*Q*k*k, 4*n0*(n0 - k)*h) > need
        x, b = 2*Q, None
        for i in range(92):
            y = cell(n0, k, h, H, i*Q//SHARES, up((i + 1)*Q, SHARES), COARSE)
            if y < need + 2*Q//1000:
                y = min(cell(n0, k, h, H, j*Q//(SPLIT*SHARES), up((j + 1)*Q, SPLIT*SHARES), FINE)
                        for j in range(SPLIT*i, SPLIT*(i + 1)))
            if y < x:
                x, b = y, i
        print(f'H from {h/Q:.4f} to {H/Q:.4f}  k = {k:2d}  G/H >= {x*10**6//Q/10**6:.6f} (at the share {b/SHARES:.3f})  '
              f'needed {need/Q:.4f}  {"ok" if x > need else "TOO SMALL"}', flush=True)
        ok = ok and x > need
        least = x - need if least is None else min(least, x - need)
        h = H
    print(f'smallest room {least*10**6//Q/10**6:.6f}')
    print('ALL CHECKS PASSED' if ok else 'NOT ENOUGH')


if __name__ == '__main__':
    main()
