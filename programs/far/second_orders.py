"""Second program: H_1(n) for the orders nmin, nmin+inc, ..., nmax.

    python second_orders.py matching_bound.json 2e-4 nmin nmax inc [smallest cell]

The smallest cell for H is .001 if it is not given. A smaller one gives a slightly smaller H_1(n).
"""

import sys, time, second_bound as C
pr = C.from_cert(sys.argv[1])
U = C.Upper(pr, step=float(sys.argv[2]))
wmin = float(sys.argv[6]) if len(sys.argv) > 6 else 0.001
t0 = time.time()
for n in range(int(sys.argv[3]), int(sys.argv[4]) + 1, int(sys.argv[5])):
    r = C.H1(U, n, wmin=wmin)
    print(n, '%.4f' % r[0], r[1], r[2], '%.0fs' % (time.time() - t0), flush=True)
