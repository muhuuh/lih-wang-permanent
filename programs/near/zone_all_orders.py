"""All orders n >= 1000 at once (section 5.5 of part5_near_J.md).

    python zone_all_orders.py

L_k is the supremum of |e_k(u_m)| over all n >= N and 1 <= m <= n/2, and M_k bounds
|gamma_k|/v^(k/2) for all n >= N. For m >= 144 the recursion is used with absolute values,
and 0 <= d <= 1/12. For m < 144 the number q = m/n runs over an interval, and a polynomial
in q is bounded by its Bernstein coefficients. All roundings are upward.
"""

import time
from math import isqrt, comb, factorial as fac, perm
from fractions import Fraction as F
from zone import S, ONE, up, sq, loadD, tailf, low, e
CB = [[comb(i, j) for j in range(i + 1)] for i in range(130)]


def polys(m, K):
    P = [[1], [0]]
    for k in range(2, K + 1):
        T = [0] * (k + 1)
        for i, c in enumerate(P[k - 1]):
            if c:
                T[i] += c
                T[i + 1] -= 2 * c
        for i, c in enumerate(P[k - 2]):
            # (m-(k-2)q)(1-q)=m-(m+k-2)q+(k-2)q^2
            if c:
                T[i] += m * c
                T[i + 1] -= (m + k - 2) * c
                T[i + 2] += (k - 2) * c
        P.append([-(k - 1) * c for c in T])
    return P


def direct(m, k, q):
    s = F(0)
    for j in range(0, min(k, m) + 1):
        pr = F(1)
        for l in range(k - j):
            pr *= m - (m + l) * q
        s += comb(k, j) * perm(m, j) * (1 - q) ** j * (-1) ** (k - j) * pr
    return s


def Luni(N, K, pieces=12, M=144):
    U = [ONE, 0]
    for k in range(2, K + 1):
        U.append(up(U[k - 2] * 12 + (k - 1) * U[k - 1], 12 * k) + 1)
    for m in range(1, M):
        P = polys(m, K)
        top = min(F(m, N), F(1, 2))
        if m in (1, 7, 143):
            for k in (2, 3, 9, K):
                assert sum((c * F(1, 11) ** i for i, c in enumerate(P[k]))) == direct(m, k, F(1, 11))
        # q=(h p + h u)/den on piece p
        den = top.denominator * pieces
        h = top.numerator
        for k in range(5, K + 1):
            c = P[k]
            # integer coefficients in x=q*den/h : c_i h^i den^(k-i)
            c = [ci * h ** i * den ** (k - i) for i, ci in enumerate(c)]
            cc = c
            for p in range(pieces):
                # shift x -> x+1
                if p:
                    cc = cc[:]
                    for a in range(k):
                        for b in range(k - 1, a - 1, -1):
                            cc[b] += cc[b + 1]
                # Bernstein ordinate i : sum_j C(i,j)/C(k,j) cc_j
                # rounded down, error <1 each, sum_j C(i,j)=2^i
                g = [(cc[j] << 64) // CB[k][j] for j in range(k + 1)]
                z = 0
                for i in range(k + 1):
                    R = CB[i]
                    s = abs(sum((R[j] * g[j] for j in range(i + 1)))) + (1 << i)
                    if s > z:
                        z = s
                z = F(z, 1 << 64)
                # 1-q >= (den-hi)/den
                hi = h * (p + 1)
                # |e_k| <= z/(den^k k! (m(1-q))^(k/2))
                b2 = z * z / F(fac(k) ** 2 * den ** k * (m * (den - hi)) ** k)
                b = sq(b2.numerator, b2.denominator)
                if b > U[k]:
                    U[k] = b
    return U


def Muni(N, D, K, k0=9, KE=900, useD=False):
    K = min(K, len(D) - 1, N)
    L = Luni(N, K)
    M = {}
    # base_constants.py
    p1 = F(15185, 10000)
    p2 = F(15203, 10000)
    for k in range(k0, KE):
        # n>=N>=1.4k : 3 sqrt(k) (1.4 e^f(k,N))^(k/2), e^(kf)=e^k (1-k/N)^(N-k)
        if 5 * N >= 7 * k:
            r = 9 * k * (F(7, 5) * e) ** k * F(N - k, N) ** (N - k)
            c = sq(r.numerator, r.denominator)
        else:
            c = max(up(3 * (isqrt(k << 2 * S) + 1) * p1.numerator ** k, p1.denominator ** k),
                up(p2.numerator ** k << S, p2.denominator ** k))
        if k <= K:
            c = min(c, up(N ** k * L[k] * D[k].numerator, perm(N, k) * D[k].denominator))
        if useD and k < len(D) and (k < N):
            # a_(n,k) L_(n,k) <= (e/k)^(k/2) e^(kf(k,n)/2), falling in n ; times the table D_k
            r = (e / k) ** k * e ** k * F(N - k, N) ** (N - k)
            c = min(c, up(sq(r.numerator << 8 * k, r.denominator) * D[k].numerator,
                D[k].denominator << 4 * k))
        M[k] = c
    return M


def rest(v, KE=900):
    # sum_{k>=KE} 3 sqrt(k) p2^k r^(k-KE), added as start value of Horner at k=KE-1
    r = F(sq(v.numerator, v.denominator), ONE)
    p2 = F(15203, 10000)
    q = p2 * r * F(KE + 1, KE)
    if q >= 1:
        return None
    x = 3 * F(isqrt(KE << 200) + 1, 1 << 100) * p2 ** KE / (1 - q)
    return up(x.numerator << S, x.denominator)


def bestu(M, l):
    a, b = (0, 430)
    while b - a > 1:
        m = (a + b) // 2
        v = F(m, 1000)
        x = rest(v)
        if x is not None and tailf(M, v, x) < l:
            a = m
        else:
            b = m
    return a


if __name__ == '__main__':
    t = time.time()
    N = 1000
    M = Muni(N, loadD('outer_factor.json'), 40, useD=True)
    l = low(40)
    m = bestu(M, l)
    v = F(m, 1000)
    print('all n >=', N, ': v up to', m / 1000, 'higher terms divided by v', round(float(tailf(M, v, rest(v))), 6),
        'allowed', float(l), round(time.time() - t), 's', flush=True)
    assert m >= 408
    print('ALL ORDERS FROM 1000 ON HOLD')
