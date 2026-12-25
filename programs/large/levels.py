"""Theorem 1 (every order n >= 10400): the comparisons of section 9 of part6_large_orders.md,
with whole numbers only.

    python levels.py                 all intervals of H, 1 process
    python levels.py PART PARTS      only every PARTS-th interval, starting with number PART = 0, 1, ...

A real number x >= 0 is replaced by a whole number X, and x <= X/Q or x >= X/Q with Q = 10^12.
Names that end in _ are lower bounds, all others upper bounds. Nothing is computed in
floating point.

The file thresholds.txt proposes, for every interval of H, the number of cells for t and the
numbers tau_1 <= tau_2 <= ... of Lemma 12, in units of 10^-9. How they were found does not
matter: every condition of Lemma 12 is checked here.
"""
import sys
from math import isqrt
from pathlib import Path

n0 = 10400
ROOM = 5                                # in units of 10^-4: more than what Proposition 3 needs
Q = 10**12
GAMMA = 769800358920                    # 4/(3 sqrt 3)
assert 27*GAMMA**2 >= 16*Q*Q
C0_ = 6137                              # in units of 10^-4: 2(1 - log 2) = .61370...


def up(x, y):                           # x/y rounded up
    return -(-x//y)


def root(x):                            # square root of x/Q, rounded up
    r = isqrt(x*Q)
    return r if r*r == x*Q else r + 1


def lam_(x):
    """lambda(x) of (8.2), rounded down"""
    s, p, d = Q, x, Q
    for i in range(1, 10):
        s += 2*p*Q//((i + 2)*d) if i % 2 == 0 else -up(2*p*Q, (i + 2)*d)
        p, d = p*x, d*Q
    return s


def kappa(n, u):
    """kappa(a) of section 4 with u = na/(n-1)"""
    s, p, d = Q, u, Q
    for i in range(1, 8):
        s += up(2*p*Q, (i + 1)*(i + 2)*d)
        p, d = p*u, d*Q
    return up(n*(s + up(2*p*Q, 9*d)), n - 1)


def penalty(n, k, h):                   # k^2/(4 n N H)
    return up(k*k*Q*Q, 4*n*(n - k)*h)


def box(n, k, h, H, b, c, e, cells):
    """The number R of Lemma 11, rounded down: a lower bound for log P(A)/H(A) for every order
    from n on, if h <= H(A) <= H, b <= b_k <= c and the next column has at most the share e."""
    N = n - k
    start_ = b - penalty(n, k, h)
    a = root(up(2*H*e, Q))
    u = up(n*a, n - 1)
    if u >= Q:
        return start_
    y_ = (Q - b)*Q//kappa(n, u) - up(k*c, N)        # the same whole number y everywhere
    if y_ <= 0:
        return start_
    iV = up(Q*Q, 2*h)                               # 1/V
    Om = c + up(k*iV, n)
    total_ = rise = before = 0
    for i in range(1, cells - 1):                   # t = i/cells. The first and the last cell count 0
        l = i*N                                     # l and N p, in units of 1/cells
        ip = up(Om*n*cells, l)                      # Omega/p
        rest, full = n*cells - l, n*cells           # 1 - p = rest/full
        ap = a + min(a, root(up(Q*rest, n*l)))      # 1/l - 1/n = (1 - p)/l
        f_ = 0
        if ap < Q:
            L_ = lam_(ap)
            Ph = up(n*n*(k*c*i + y_*(cells - i)), N*N*i)
            K = min(k*iV, ip + root(up(k*Om*Ph, Q)))
            tV = up(iV*cells, i)                    # 1/(tV)
            W = K + up((cells - i)*(tV + up(L_*y_*10**4, C0_*Q)), cells)
            ze = up(rest*GAMMA*root(up(8*W*y_*(cells - i), Q*l)), l*Q)
            g = up(2*Ph*cells, l)                   # 2 Phi/l
            M = up(g + 2*ze + root(up(g*(g + 4*ze), Q)), 2)
            D = (up(2*cells*(tV + 2*y_), l) + up(ap*ap*y_, Q*Q)
                 + up((iV + 4*W)*cells**2, i*l) + up(M*cells, cells - i - 1))
            f_ = max(0, L_*(y_ - D)//Q)
        total_ += f_
        rise += max(0, f_ - before)
        before = f_
    return start_ + total_//cells - up(rise, N)


def needed(H):
    """Proposition 3, with v <= 2H"""
    return next(c for v, c in ((225, 5990), (250, 6070), (275, 6150), (1455, 6221)) if H <= v*Q//1000)*Q//10**4


def interval(h, H, cells, tau):
    """Lemma 12 on h <= H(A) <= H. Returns the number of boxes, or None if a condition fails."""
    goal = needed(H) + ROOM*Q//10**4
    assert tau[0] == 0 and tau == sorted(tau) and len(tau) < 1000
    boxes = 0
    for k, b in enumerate(tau):
        top = goal + penalty(n0, k, h)              # from here on Lemma 5 is enough by itself
        last = k == len(tau) - 1
        if b >= top:
            return boxes
        end = 0 if k == 0 else top if last else min(top, tau[k + 1])
        width = Q//100 if last else Q
        while True:                                 # shares from b to end, in intervals [b, c]
            c = min(end, b + width)
            e = min([Q - b] + ([up(c, k)] if k else []) + ([] if last else [tau[k + 1] - b]))
            if e > 0:
                boxes += 1
                if box(n0, k, h, H, b, c, e, cells) < goal:
                    if c - b < Q//10**7:
                        return None
                    width = (c - b + 1)//2
                    continue
            if c == end:
                break
            b, width = c, 2*(c - b)
    return boxes


def main():
    part, parts = (int(x) for x in sys.argv[1:3]) if len(sys.argv) > 2 else (0, 1)
    lines = [[int(x) for x in s.split()] for s in Path(__file__).with_name('thresholds.txt').read_text().split('\n')
             if s and s[0] != '#']
    U = Q//10**9
    assert lines[0][1] <= 204*10**6 and lines[-1][2] >= 1455*10**6      # the intervals of H cover (3.1)
    assert all(x[2] >= y[1] for x, y in zip(lines, lines[1:]))
    print(f'n >= {n0}. log P(A) >= (needed + {ROOM/10**4}) H(A) on every interval of H')
    ok = True
    for z, (cells, h, H, *tau) in enumerate(lines):
        if z % parts == part:
            boxes = interval(h*U, H*U, cells, [0] + [x*U for x in tau])
            print(f'H from {h/1e9:.6f} to {H/1e9:.6f}  needed {needed(H*U)/Q:.4f}  k up to {len(tau):3d}  cells {cells:4d}  '
                  + (f'boxes {boxes:5d}  ok' if boxes else 'NOT ENOUGH'), flush=True)
            ok = ok and bool(boxes)
    print('ALL CHECKS PASSED' if ok else 'NOT ENOUGH')


if __name__ == '__main__':
    main()
