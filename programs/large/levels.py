"""Theorem 1 (every order n >= 4300): the comparisons of section 9 of part6_large_orders.md.

    python levels.py                 all intervals of H, 1 process
    python levels.py PART PARTS      only every PARTS-th interval, starting with number PART = 0, 1, ...

A real number x >= 0 is replaced by a whole number X, and x <= X/Q or x >= X/Q with Q = 10^12.
Names that end in _ are lower bounds, all others upper bounds. Every number R is computed with
whole numbers (and fractions in the function majorant).

Two files make proposals. How they were found does not matter, because every condition is checked here:
* thresholds.txt: for every interval of H the number of cells for t and the numbers
  tau_1 <= tau_2 <= ... of Lemma 12, in units of 10^-9.
* proposals.py: for every cell the constants that may be chosen freely in (7.1) and (7.2).
  This file computes in floating point.
The rows of price_table.txt are used here. That they are true is checked by price_table.py.
"""
import sys
from fractions import Fraction as Fr
from functools import lru_cache
from math import isqrt
from pathlib import Path
from price_table import table
from proposals import Q_LIST, proposals

n0 = 4300
ROOM = 3                                # in units of 10^-4: more than what Proposition 3 needs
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


ROWS = table()                          # (z, a0, a1, a2, a3): valid for t >= z/10, the others in units of 10^-4
assert all(0 <= r[0] <= 9 and r[1] >= 10**4 and min(r) >= 0 for r in ROWS)
assert all(500 <= q < 1000 for q in Q_LIST)
Q_FIRST = [root(up(16*q*Q*10**6, (1000 + 2*q)**3)) for q in Q_LIST]             # 4 sqrt(q) (1+2q)^(-3/2)
Q_SECOND = [up(Q*10**6, (1000 + 2*q)*(1000 - q)) for q in Q_LIST]               # 1/((1+2q)(1-q))


@lru_cache(maxsize=400000)
def majorant(c, w, v, i, cells):
    """The numbers b0, b1, b2 of (6.7) for t = i/cells, with c, w, v in 1/1000. None if the choice is not allowed"""
    c, w, v, t = Fr(c, 1000), Fr(w, 1000), Fr(v, 1000), Fr(i, cells)
    if not (c >= 0 and 0 < w < 1 and c*w < 1 and 0 <= v <= 1):
        return None
    f = 1/(1 - c*w)
    f0, f1, f2 = 1/(1 + c) + w*f, 2*(1 - w)*f, (c - 2 + w)*f
    if f2 <= 0:
        b1 = f1 + 2*f2*v
        b0, b2 = f0 + f1*v + f2*v*v + b1*(t - v), Fr(0)
    else:
        b0, b1, b2 = max(f0, f0 + f1*t + f2*t*t), f1 + 2*f2*t, f2
    if b1 < 0 or not 0 <= b0 <= 2:
        return None
    return tuple(up(x.numerator*Q, x.denominator) for x in (b0, b1, b2))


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
    X = min(k*c + up(k*k*iV, n), k*iV)
    choice = proposals(n, k, h/Q, c/Q, y_/Q, a/Q, cells)
    total_ = rise = before = 0
    for i in range(1, cells - 1):                   # t = i/cells. The first and the last cell count 0
        row, c1, w1, v1 = choice[i]
        l = i*N                                     # l and N p, in units of 1/cells
        rest, full = cells - i, n*cells - l         # 1 - t = rest/cells and (1 - p)/p = full/l
        ap = a + min(a, root(up(Q*full, n*l)))      # 1/l - 1/n = (1 - p)/l
        f_ = 0
        if row != -99 and ap < Q:
            L_ = lam_(ap)
            Ph = up(n*n*(k*c*i + y_*rest), N*N*i)
            K = min(k*iV, up(Om*n*cells, l) + root(up(k*Om*Ph, Q)))
            tV = up(iV*cells, i)                    # 1/(tV)
            R0 = up(rest*up(L_*y_*10**4, C0_*Q), cells)
            W = K + up(rest*tV, cells) + R0
            B = 2*W
            b = majorant(c1, w1, v1, i + 1, cells) if c1 >= 0 else None
            den = w1*w1*l - 10**6*cells             # w^2 - 1/l must be positive
            if b and den > 0:
                S0 = up(y_*(i + 1)*rest, cells**2)
                B = min(B, up(b[0]*W, Q) + up((2*Q - b[0])*min(W, K + up(R0*w1*w1*l, den)), Q)
                        + up(b[1]*root(up(w1*up(W*S0, Q), 1000)), Q) + up(b[2]*w1*S0, 1000*Q))
            r = root(up(2*B*y_*rest, Q*l))
            if row < 0:                             # the first line of (7.2)
                M = up(Q_FIRST[-1 - row]*up(full*r, l), Q) + up(up(2*cells*Ph, l)*Q_SECOND[-1 - row], Q)
            else:                                   # the second line of (7.2)
                z, a0, a1, a2, a3 = ROWS[row]
                assert 10*i >= z*cells
                M = (up(a0*GAMMA*up(rest*r, i), 10**4*Q)
                     + up(2*cells*(up(a1*y_*rest, i) + a2*X + a3*k*iV), 10**4*l))
            D = (up(2*cells*(tV + y_), l) + up(ap*ap*y_, Q*Q) + up(2*cells*y_, l)
                 + up(iV*cells**2, i*l) + up(B*cells**2, i*l) + up(M*cells, rest - 1))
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
        if last and k:                              # shares from b to end, in intervals [b, c]
            cuts = list(range(b, end, Q//100)) + [end]
        else:
            cuts = [b, end]
        todo = list(zip(cuts, cuts[1:]))[::-1]
        while todo:
            b, c = todo.pop()
            e = min([Q - b] + ([up(c, k)] if k else []) + ([] if last else [tau[k + 1] - b]))
            if e <= 0:
                continue
            boxes += 1
            if box(n0, k, h, H, b, c, e, cells) < goal:
                if c - b <= Q//10**7:
                    return None
                m = (b + c)//2
                todo += [(m, c), (b, m)]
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
