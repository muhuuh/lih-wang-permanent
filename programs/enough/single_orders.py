"""The constants c(n) of Proposition 6 of proofs/enough.md, order by order.

    python single_orders.py first last [step]

For the order n the values of H from the smallest one with ||A-J||^2 >= V_1(n) up to
H_1(n) are covered by cells [H1,H2]. On each cell log P_A(1) >= c H(A) is enough if
c >= L(H2)/H1 (small_H.py) or c >= need(n,H2)/H1 (../far/need.py). The program finds such a
c and compares it with constants.txt.
"""

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for q in ('near', 'far'):
    sys.path.insert(0, os.path.join(HERE, '..', q))
NEAR = os.path.join(HERE, '..', 'near')
import json, math, time
import need as V
from bound import X
from small_H import DB, DBf


def read(p):
    out = {}
    for l in open(p):
        if l[0].isdigit():
            z = l.split()
            out[int(z[0])] = float(z[1])
    return out


V1 = read(os.path.join(NEAR, 'limits.txt'))
H1_ = read(os.path.join(HERE, '..', 'far', 'limits.txt'))


def requirement(n, K):
    """need(n,K) of Proposition 4.4, None if the steps in t do not arrive"""
    return V.crit(n, K)[0]


def run(n, c, nb=12):
    D = DB(n) if n <= 24 else DBf(n)
    th = D.r / 2 * (1 - D.t / 3)
    st = th * V1[n]
    N = 120
    LD = lambda H: D.L(H, N=N)[0]
    O = lambda H: requirement(n, H)
    a, b = (0.36, 0.52)
    for _ in range(nb):
        m = 0.5 * (a + b)
        if LD(m) < O(m):
            a = m
        else:
            b = m
    Hx = 0.5 * (a + b)
    cs = c
    ok = True
    H2 = Hx
    k = 0
    cells = 0
    if True:
        while H2 > st:
            H1 = LD(H2) / cs
            k += 1
            if not H1 < H2 * (1 - 2e-05) or k > 300:
                ok = False
                break
            H2 = H1
            cells += 1
        H1 = Hx
        k = 0
        st2 = 1.002
        while ok and H1 < H1_[n]:
            H2 = H1 * st2
            k += 1
            o = O(H2)
            if o is not None and o <= cs * H1:
                cells += 1
                H1 = H2
                st2 = 1 + (st2 - 1) * 1.6
            else:
                st2 = 1 + (st2 - 1) / 2
            if st2 < 1 + 2e-05 or k > 300:
                ok = False
    return (ok, st, Hx, cells)
if __name__ == '__main__':
    first, last = int(sys.argv[1]), int(sys.argv[2])
    step = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    c = read(os.path.join(HERE, 'constants.txt'))
    good = True
    t0 = time.time()
    for n in range(first, last + 1, step):
        ok, start, crossing, cells = run(n, c[n])
        good = good and ok
        print(n, 'c(n) =', c[n], 'enough for H from %.4f to %.3f:' % (start, H1_[n]), ok, 'crossing near %.4f,' % crossing, cells, 'cells', f'{time.time() - t0:.0f}s', flush=True)
    print('ALL CONSTANTS CONFIRMED' if good else 'FAILURE')
