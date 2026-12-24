"""The numbers D_k of Proposition 5.8 (part5_near_J.md): upper bounds with integers.

    python outer_factor.py N K [LAM]

D_k = k! sup [z^k] prod G(z r_i) over r >= 0 with sum r_i^2 = 1, G(x) = 2 + (x-1) e^x, by
the recursion of Lemma 5.9 on a grid of N cells. Every rounding is upward. X[k][i] is an
upper bound of U_k(i/N) LAM^k 2^S. The file outer_factor.json holds the smallest values of
the runs N = 12000, K = 110 and N = 5000, K = 220. They take hours.
"""

import sys, json, time
from math import isqrt, factorial as fac
from fractions import Fraction as F
S = 200
ONE = 1 << S
LAM = int(sys.argv[3]) if len(sys.argv) > 3 else 4


def up(p, q=1):
    return -(-p // q)


def mulu(a, b):
    return (a * b >> S) + 1


def run(N, K, it=60):
    t0 = time.time()
    # powers of r1=i/N and w=1-((i-1)/N)^2
    sw = [0] * (N + 1)
    tp = [0] * (N + 1)
    for i in range(1, N + 1):
        # sqrt(w) up
        w2 = N * N - (i - 1) ** 2 << 2 * S
        sw[i] = isqrt(up(w2, N * N)) + 1
        den = N * N - i * i
        if i * i >= den:
            tp[i] = N
        else:
            # least t with t^2 >= N^2 i^2/den
            t = isqrt((N * N * i * i - 1) // den) + 1
            assert t * t * den >= N * N * i * i and (t - 1) ** 2 * den < N * N * i * i
            tp[i] = min(N, t)
    # g[j][i] >= c_j (LAM i/N)^j 2^S
    g = [None] * (K + 1)
    # a[j][i] >= c_j LAM^j (i/N)^(j-2) 2^S
    a = [None] * (K + 1)
    for j in range(2, K + 1):
        num = (j - 1) * LAM ** j
        g[j] = [up(num * i ** j << S, fac(j) * N ** j) for i in range(N + 1)]
        a[j] = [up(num * i ** (j - 2) << S, fac(j) * N ** (j - 2)) for i in range(N + 1)]
    # start bound b_k(i): k b_k = sum j a_j b_(k-j)
    b = [[ONE] * (N + 1), [0] * (N + 1)]
    for k in range(2, K + 1):
        row = [0] * (N + 1)
        for i in range(1, N + 1):
            s = 0
            for j in range(2, k + 1):
                if j != k - 1:
                    s += j * a[j][i] * b[k - j][i]
            row[i] = up(s, k << S)
        b.append(row)
    print('start done', round(time.time() - t0, 1), flush=True)
    X = [[ONE] * (N + 1), [0] * (N + 1)]
    pw = [[ONE] * (N + 1), sw]
    for k in range(2, K + 1):
        pw.append([mulu(x, y) if i else 0 for i, (x, y) in enumerate(zip(pw[-1], sw))])
    for k in range(2, K + 1):
        A = [0] * (N + 1)
        for i in range(1, N + 1):
            t = tp[i]
            s = 0
            for j in range(2, k + 1):
                if j == k - 1:
                    continue
                s += (g[j][i] * ((pw[k - j][i] * X[k - j][t] >> S) + 1) >> S) + 1
            A[i] = s
        x = b[k][:]
        for r in range(it):
            new = [0] * (N + 1)
            m = 0
            for i in range(1, N + 1):
                v = A[i] + mulu(pw[k][i], x[tp[i]])
                if v > m:
                    m = v
                new[i] = m if m < x[i] else x[i]
            ch = (x[N] - new[N]) / x[N]
            x = new
            if r > 4 and ch < 1e-12:
                break
        X.append(x)
        if k <= 12 or k % 20 == 0:
            print(k, r, fac(k) * x[N] / LAM ** k / ONE, round(time.time() - t0, 1), flush=True)
    return [F(fac(k) * X[k][N], LAM ** k * ONE) for k in range(K + 1)]


if __name__ == '__main__':
    N, K = (int(sys.argv[1]), int(sys.argv[2]))
    D = run(N, K)
    json.dump({'D': [str(-((-d.numerator << 64) // d.denominator)) for d in D]},
        open('outer_factor_%d_%d.json' % (N, K), 'w'), indent=0)
    print([(k, round(float(D[k]), 2)) for k in range(2, 21)])
    # lower side: m equal entries
    c = [F(0), F(0)] + [F(j - 1, fac(j)) for j in range(2, 21)]
    out = []
    for k in range(4, 21):
        best = (0, 0)
        for m in range(1, 40):
            q = [1.0, 0] + [float(c[j]) * m ** (-j / 2) for j in range(2, k + 1)]
            p = [1.0] + [0] * k
            for _ in range(m):
                p = [sum((p[u] * q[x - u] for u in range(x + 1))) for x in range(k + 1)]
            best = max(best, (p[k] * fac(k), m))
        out.append((k, round(best[0], 1), best[1], round(float(D[k]) / best[0], 4)))
    print('equal entries (k, value, m, bound/value)', out)
