"""Second table of the numbers D_k of Proposition 5.8 (part5_near_J.md), in doubles.

    python outer_factor_second.py        (writes outer_factor_second.json)

The recursion of Lemma 5.9 on 8000 cells. In a cell every factor is taken at the end where
it is larger.
"""

import json, math, numpy as np


def table(N=4000, K=40, it=40, verbose=False):
    c = np.array([0, 0] + [(j - 1) / math.factorial(j) for j in range(2, K + 1)])
    tau = np.arange(1, N + 1) / N
    a = np.zeros((K + 1, N))
    for j in range(2, K + 1):
        a[j] = c[j] * tau ** (j - 2)
    b = np.zeros((K + 1, N))
    b[0] = 1
    for k in range(1, K + 1):
        b[k] = sum((j * a[j] * b[k - j] for j in range(2, k + 1))) / k
    # U[k,i] bounds tau<=tau_i ; formula is nondecreasing in tau
    U = b.copy()
    r1 = tau
    r0 = tau - 1 / N
    w = 1 - r0 * r0
    tp = np.where(r1 * r1 < 0.5, r1 / np.sqrt(np.maximum(1 - r1 * r1, 1e-300)), 1.0)
    idx = np.minimum(N - 1, np.ceil(tp * N + 1e-09).astype(int) - 1 + 0)
    # one cell extra, for safety of the rounding
    idx = np.minimum(N - 1, np.where(tp >= 1, N - 1, idx + 1))
    g = np.zeros((K + 1, N))
    g[0] = 1
    for j in range(2, K + 1):
        g[j] = c[j] * r1 ** j
    sw = np.sqrt(w)
    pw = [np.ones(N)]
    for k in range(K):
        pw.append(pw[-1] * sw)
    for t in range(it):
        V = U[:, idx]
        new = U.copy()
        for k in range(2, K + 1):
            s = sum((g[j] * pw[k - j] * V[k - j] for j in range(k + 1)))
            new[k] = np.minimum(U[k], np.maximum.accumulate(s) * (1 + 1e-12))
        ch = np.max(1 - new[2:, -1] / U[2:, -1])
        U = new
        if ch < 1e-06 and t > 5:
            break
    return ([math.factorial(k) * U[k, -1] * (1 + 1e-09) for k in range(K + 1)], t)


if __name__ == '__main__':
    D, t = table(8000, 60, 60)
    json.dump({'about': 'upper bounds for D_k, k = 0, 1, ..., 60, doubles; made by outer_factor_second.py',
        'D': [float(d) for d in D]}, open('outer_factor_second.json', 'w'), indent=0)
    print('D_9 =', D[9], 'D_12 =', D[12], 'D_20 =', D[20], 'rounds', t)
