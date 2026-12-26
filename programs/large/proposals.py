"""Floating point proposals for levels.py. Nothing in this file is a proof.

For every cell of t the bound of part6_large_orders.md allows a free choice of some constants:
the numbers c, w and the point v of (6.7), and a number q of Lemma P or a row of
price_table.txt. This file looks for a good choice. levels.py computes the bound for the
proposed constants again with whole numbers, and it checks that the choice is allowed.
"""
import math
from pathlib import Path
import numpy as np
from numba import njit

Q_LIST = [500, 530, 560, 600, 640, 680, 720, 760, 800, 840, 880, 910, 935, 955, 970, 980, 990]   # q in 1/1000
C0, GAMMA = .6137, 4/(3*math.sqrt(3))
q = np.array(Q_LIST)/1000.
Q_FIRST, Q_SECOND = 3*3**.5*np.sqrt(q)*(1 + 2*q)**-1.5, 1/((1 + 2*q)*(1 - q))
rows = np.array([[int(x) for x in s.split()] for s in Path(__file__).with_name('price_table.txt').read_text().split('\n')
                 if s and s[0] != '#'], dtype=np.float64)
TABLE, START = rows[:, 1:]/1e4, np.array([np.searchsorted(rows[:, 0], h) for h in range(11)])


@njit(cache=True)
def lam(y):
    s = p = 1.
    for i in range(1, 10):
        p *= -y
        s += 2*p/(i + 2)
    return s


@njit(cache=True)
def budget(t1, c, w, v, W, K, R0, il, S0):
    """the second number in the definition of Z in (7.1), with the choice (6.7)"""
    if c < 0 or c*w >= .98 or w >= 1 or w*w <= 1.0001*il or v < 0 or v > 1:
        return 1e300
    f = 1/(1 - c*w)
    f0, f1, f2 = 1/(1 + c) + w*f, 2*(1 - w)*f, (c - 2 + w)*f
    if f2 <= 0:
        b1 = f1 + 2*f2*v
        if b1 < 0:
            return 1e300
        b0, b2 = f0 + f1*v + f2*v*v + b1*(t1 - v), 0.
    else:
        b0, b1, b2 = max(f0, f0 + f1*t1 + f2*t1*t1), f1 + 2*f2*t1, f2
    if b0 >= 2:
        return 2*W
    if b0 < 0:
        return 1e300
    return b0*W + (2 - b0)*min(W, K + R0*w*w/(w*w - il)) + b1*math.sqrt(w*W*S0) + b2*w*S0


@njit(cache=True)
def search(t1, W, K, R0, il, S0, par):
    """improves the choice par = (c, w, v) in small steps"""
    best = min(2*W, budget(t1, par[0], par[1], par[2], W, K, R0, il, S0))
    s0, s1, s2 = .4, .15, .1
    if best >= 2*W:
        for c in (.2, .6, 1., 1.6, 2.5):
            for w in (.05, .1, .2, .35):
                x = budget(t1, c, w, min(1., t1 + .05), W, K, R0, il, S0)
                if x < best:
                    best = x
                    par[0], par[1], par[2] = c, w, min(1., t1 + .05)
        if best >= 2*W:
            return best
    for _ in range(8):
        for i in range(3):
            for sign in (1., -1.):
                c, w, v = par[0], par[1], par[2]
                if i == 0:
                    c += sign*s0
                elif i == 1:
                    w += sign*s1
                else:
                    v = min(1., max(0., v + sign*s2))
                if w <= 0:
                    continue
                x = budget(t1, c, w, v, W, K, R0, il, S0)
                if x < best:
                    best = x
                    par[0], par[1], par[2] = c, w, v
        s0, s1, s2 = .6*s0, .6*s1, .6*s2
    return best


@njit(cache=True)
def cells_(n, k, h, c_, y, a, cells, TABLE, START, Q_FIRST, Q_SECOND):
    out = np.full((cells, 4), -1)
    out[:, 0] = -99
    N, iV, kb = n - k, .5/h, k*c_
    Om = c_ + k*iV/n if k else 0.
    X = min(kb + k*k*iV/n, k*iV)
    par = np.array([1., .2, .5])
    for i in range(1, cells - 1):
        t0, t1 = i/cells, (i + 1)/cells
        l, rest, pc, shift = t0*N, 1 - t0, 1 - t0*N/n, 0
        ap = a + min(a, math.sqrt(pc/l))
        if ap >= 1.:
            continue
        L, Ph = lam(ap), (n/N)**2*(kb + y*rest/t0)
        K = min(k*iV, Om*n/l + math.sqrt(k*Om*Ph)) if k else 0.
        R0 = rest*L*y/C0
        W = K + rest*iV/t0 + R0
        left = y - (2/l)*(iV/t0 + y) - (ap*ap + 2/l)*y - iV/(t0*l)
        if left <= 0:
            continue
        B = search(t1, W, K, R0, 1/l, y*t1*rest, par)
        if B < 2*W*.9999:
            c, w, v, best = round(par[0]*1000), round(par[1]*1000), round(par[2]*1000), 1e300
            for d in (0, -1, 1, -3, 3, -8, 8):          # the rounded choice may be just outside the allowed range
                x = budget(t1, c/1000, w/1000, (v + d)/1000, W, K, R0, 1/l, y*t1*rest)
                if x < best:
                    best, shift = x, d
            if best < 2*W:
                B = best
                out[i, 1], out[i, 2], out[i, 3] = c, w, v + shift
            else:
                B = 2*W
        root, M, choice = GAMMA*math.sqrt(2*B*y*rest/l), 1e300, 0
        for j in range(len(Q_FIRST)):
            x = Q_FIRST[j]*pc*n/l*root + 2/l*Ph*Q_SECOND[j]
            if x < M:
                M, choice = x, -1 - j
        if k:
            for j in range(START[10*i//cells], START[10*i//cells + 1]):
                x = TABLE[j, 0]*rest/t0*root + 2/l*(TABLE[j, 1]*y*rest/t0 + TABLE[j, 2]*X + TABLE[j, 3]*k*iV)
                if x < M:
                    M, choice = x, j
        if left - B/(t0*l) - M/(1 - t1) > 0:
            out[i, 0] = choice
    return out


def proposals(n, k, h, c, y, a, cells):
    """For every cell four whole numbers: the row of price_table.txt, or -1-j for the j-th q, or -99
    if the cell counts 0; then c, w and v in 1/1000, or -1 if the budget 2W is used."""
    return cells_(n, k, h, c, y, a, cells, TABLE, START, Q_FIRST, Q_SECOND).tolist()
