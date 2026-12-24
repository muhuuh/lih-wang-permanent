"""What log P_A(1) must reach, on cells of H, for every order 60, 80 and 100 to 1000.

    python requirement.py              (writes requirement.json)
    python requirement.py 151 160      (writes requirement_151_160.json)

For every cell [H1,H2] the two numbers are the values of a linear function of H at the ends.
If log P_A(1) is at least this function, then (LW) holds for A. For small H the function
comes from Proposition 4 of proofs/enough.md: F at the right end, scaled by v -> v H/H2, so
log(1+F H/H2), which is concave in H and lies below its tangent. For larger H it is
need(n,H2) of Proposition 4.4.
"""

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for q in ('near', 'far'):
    sys.path.insert(0, os.path.join(HERE, '..', q))
import json, math, time
import numpy as np
from small_H import DBf, vrinv
from single_orders import requirement, V1


def edges():
    e = [0.184]
    while e[-1] < 0.42:
        e.append(round(e[-1] * 1.02, 5))
    while e[-1] < 0.5:
        e.append(round(e[-1] * 1.004, 5))
    while e[-1] < 0.6:
        e.append(round(e[-1] * 1.008, 5))
    while e[-1] < 1.462:
        e.append(round(e[-1] * 1.02, 5))
    return e


CE = edges()


def supF(D, H2, N=140):
    """upper bound of sup F over all A with H(A)<=H2 near the end: v from vmin(H2) to H2/th (th=(r/2)(1-t/3), linear in H, so that the scaling argument applies)"""
    n, r = (D.n, D.r)
    a, _ = D.rng(H2, H2)
    b = H2 / (r / 2 * (1 - D.t / 3)) * (1 + 1e-10)
    v = np.linspace(a, b, N + 1)
    v1, v2 = (v[:-1], v[1:])
    z = np.minimum(np.minimum(1.0, np.sqrt(v2)), vrinv(H2 / (r * v1), -D.t))
    t5 = 2 * np.exp(D.lm[None, :] + D.k[None, :] / 2 * np.log(v2 / 4)[:, None]).sum(1) * (1 + 1e-10)
    f = r * v2 / 4 + n / (6 * (n - 2)) * z * np.where(z > 0, v2, v1) + 3 * D.a4 / 64 * v2 * v2 + t5
    return float(f.max())


def row(n, D):
    st = V1[n] / 2
    o = []
    for H, H2 in zip(CE, CE[1:]):
        if H2 <= st:
            o.append(None)
            continue
        a = None
        if H2 < 0.47:
            F = supF(D, H2) * (1 + 1e-09)
            h = (H + H2) / 2
            y = 1 + F * h / H2
            s = F / H2 / y
            m = math.log(y)
            a = (m - s * (H2 - H) / 2 + 1e-09, m + s * (H2 - H) / 2 + 1e-09)
        if H2 > 0.42:
            u = requirement(n, H2)
            if u is not None and (a is None or u < a[0] + (a[1] - a[0]) * 0.5):
                a = (u, u)
        o.append((round(a[0] + 5e-08, 7), round(a[1] + 5e-08, 7)))
    return o


if __name__ == '__main__':
    lists = [range(60, 61), range(80, 81), range(100,
        1001)] if len(sys.argv) < 2 else [range(int(sys.argv[1]), int(sys.argv[2]) + 1)]
    out = {}
    t = time.time()
    for n in (n for l in lists for n in l):
        out[n] = row(n, DBf(n))
        if n % 50 == 0:
            print(n, 'cells', len(CE) - 1, '%.0fs' % (time.time() - t), flush=True)
    name = 'requirement.json' if len(sys.argv) < 2 else 'requirement_%s_%s.json' % tuple(sys.argv[1:3])
    with open(os.path.join(HERE, name), 'w', newline='\n') as f:
        f.write('{"cells": ' + json.dumps(CE) + ',\n"R": {\n'
            + ',\n'.join(('"%d": %s' % (n, json.dumps(r, separators=(',', ':'))) for n, r in out.items()))
            + '}}\n')
    print('written', name, len(out), 'orders')
