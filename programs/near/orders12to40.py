"""The orders 12 to 40: the table at the end of section 5.4 of part5_near_J.md.

    python orders12to40.py

For every order the seven certificate files give the number L(n), and the terms of
degree nine and more are at most L(n) v at v = V_1(n). Only fractions and integers.
"""

import gzip, json, time, sys
from fractions import Fraction as F
from tail import *


def low(n):
    """lower bound of the terms up to degree eight, divided by v, from the seven files of order n"""
    pat = 'certificates/n%d_j%%d.json.gz' % n if n < 40 else 'certificates/n40up_j%d.json.gz'
    a = []
    vm = None
    for j in range(7):
        d = json.load(gzip.open(pat % j, 'rt'))
        a.append(F(d['a']))
        w = [sum((F(comb(j, i), comb(6, i) * 2 ** i) for i in range(k - 1)), F(0)) for k in range(2, 9)]
        assert [F(x) for x in d['w']] == w and F(d['x0']) <= F(1,
            n) <= F(d['x1']) and all((F(x) >= 0 for x in d['b']))
        vm = F(d['v0']) if vm is None else min(vm, F(d['v0']))
    dd = [((7 - j) * (a[j] if j < 7 else 0) + F(j, 2) * (a[j - 1] if j else 0)) / 7 for j in range(8)]
    return (min(dd), vm, a, dd)


rows = [(12, 450, 168, 2206), (13, 445, 159, 2312), (14, 434, 164, 2320), (15, 424, 166, 2335), (16, 416, 164,
    2342), (17, 410, 163, 2351), (18, 404, 162, 2361), (19, 399, 160, 2369), (20, 395, 149, 2373), (21, 391,
    146, 2380), (22, 388, 144, 2382), (23, 385, 144, 2391), (24, 382, 144, 2395), (25, 379, 145, 2400), (26,
    376, 144, 2403), (27, 372, 142, 2406), (28, 369, 141, 2407), (29, 366, 140, 2413), (30, 363, 138, 2416),
    (31, 359, 135, 2417), (32, 356, 133, 2421), (33, 354, 130, 2424), (34, 353, 115, 2426), (35, 352, 113,
    2428), (36, 350, 112, 2430), (37, 347, 113, 2432), (38, 345, 115, 2434), (39, 343, 117, 2435), (40, 341,
    119, 2424)]


if __name__ == '__main__':
    t0 = time.time()
    for n, v0, b0, L in rows:
        lo, vm, a, dd = low(n)
        v = F(v0, 1000)
        b = F(b0, 1000)
        assert F(L, 10000) <= lo and v <= vm
        ok, lv, w = run(n, v, b, lambda r, a: F(L, 10000) * v)
        assert ok
        print('order', n, 'V_1', v0 / 1000, 'b', b0 / 1000, 'L(n) from the files', float(lo), 'cells', lv,
            'bound for the higher terms divided by L(n) v:', round(float(w), 6), f'{time.time() - t0:.0f}s',
            flush=True)
    print('ALL ORDERS HOLD')
