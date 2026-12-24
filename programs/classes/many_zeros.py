"""Free columns and many zeros: proofs/weighted.md, sections 5 and 6.

constants() checks the numbers of the class with fractions. verify() checks the
conditions for two explicit matrices of order 1000 with integers. A random
permutation only chooses the places of the zeros.
"""

from fractions import Fraction as F
import math
import numpy as np
from common import certificate, root_up as upperroot


def constants():
    d = F('.62')
    D = F('.74')
    lam = F('.58')
    a = F('.003')
    a0 = F('.0044')
    M = F('.01162')
    rho = F('.045')
    V = F('.0463')
    S = F('.44') * upperroot(F(35))
    Z = (S + upperroot(D * a0 * V) / (lam - a)) / lam
    B = 2 * (M + 4 * a * Z) / d + 2 * rho * (upperroot(2 * M) + 4 * a * Z) / lam
    err = 2 * rho * Z + B * F('.385')
    th = F('.063') + err
    up = F('.53') + err
    print('S Z B max downward and upward', *(float(x) for x in (S, Z, B, th, up)))
    assert th < F('.58')
    c = sum((th ** i / ((i + 2) * (i + 1)) for i in range(10))) + th ** 10 / (132 * (1 - th))
    assert max(M, F('.007') + up * a) < F(1, 85)
    assert (upperroot(F('2.4')) + up * upperroot(F('1.5'))) ** 2 < 10
    b = F('.571')
    margin = (b - F('.6221')) * F('.88') + (1 - b) * F('.254') + b * F('.023') - F(31, 2 * 969) - F(31,
        6 * 968 * 999) - c * V / (lam - a)
    print('c_theta <=', float(c), 'price <=', float(c * V / (lam - a)), 'margin >=', float(margin))
    assert margin > 0
    assert certificate(85, F(10), 969, 600, True) > b


def ss(A):
    return sum(map(int, (A * A).sum(1)))


def normcheck(T, Q, err, goal):
    # T/Q approximates the real matrix to entry error err/Q
    assert Q == 10 ** 8 and int(abs(T).max()) < 2 * 10 ** 6
    # every entry in the product and every partial sum bounded by 1000*(2*10^6)^2
    G = T.T @ T
    # absolute row sums of G may overflow if done naively in general;
    # here 969*1000*(2*10^6)^2 < 2^63
    row = int(abs(G).sum(0).max())
    bound = upperroot(F(row, Q ** 2)) + F(1000 * err, Q)
    assert bound ** 2 <= goal
    return float(bound)


def verify(deg):
    n, k = (1000, 31)
    N = n - k
    L = 10 * math.lcm(256, 489, deg)
    vals = np.zeros(n, dtype=np.int64)
    offsets = np.random.default_rng(5).permutation(n)[:deg]
    vals[offsets] = 7 * L // (10 * deg)
    sea = vals[(np.arange(n)[:, None] - np.arange(n)) % n]
    A = sea.copy()
    offset = 0
    for size in [1, 2, 4, 8, 16, 32, 64, 128, 256, 489]:
        A[offset:offset + size, offset:offset + size] += 3 * L // (10 * size)
        offset += size
    print('degree', deg, 'denominator', L, 'zeros', np.count_nonzero(A == 0))
    assert L <= 10 ** 9 and offset == n and (A.min() == 0) and (100 * A.max() < 31 * L)
    assert (A.sum(0) == L).all() and (A.sum(1) == L).all()
    # use Python integers in sums of powers of original entries
    def moment(arr, j):
        return F(sum((int(x) ** j for x in arr.flat)), L ** j)
    v = moment(A, 2) - 1
    H = v / 2 + moment(A, 3) / (6 * F('.69'))
    CF = moment(A[:, :k], 2) / 2 + moment(A[:, :k], 3) / 6
    print('v', float(v), 'H <=', float(H), 'C_F >=', float(CF))
    assert CF >= F('.254') and H < F('.88')
    assert F('.41') < v < F('1.2') if deg == 600 else F('1.2') < v < F('1.8')
    u = A[:, :k].sum(1)
    r = L - u
    assert 100 * u.max() <= 33 * L and F(sum((int(x) ** 2 for x in u)), L ** 2) < 4
    Q = 10 ** 8
    # take the sea as correction weights except for the next 32-square
    R = sea[:, k:].copy()
    R[k:63, :32] = 0
    P = A[:, k:] * Q // r[:, None]
    W = R * Q // r[:, None]
    assert P.max() + 1 <= 1162000 and P[W > 0].max() + 1 <= 700000
    assert W.max() + 1 <= 300000 and (W + 1).max() * L <= 440000 * r.min()
    assert ss(P + 1) <= F('2.4') * Q ** 2 and ss(W + 1) <= F('1.5') * Q ** 2
    t = R.sum(1)
    assert (100 * t >= 66 * r).all()
    WT = W.sum(1)
    q = R * Q // t[:, None]
    centered = q - Q // N
    rad = upperroot(F(int((centered ** 2).sum(1).max()), Q ** 2)) + F(32, Q)
    assert rad < F('.045')
    assert (W + 1).sum(0).max() <= 74 * Q // 100
    lower = np.sort(W, axis=0)[:N].sum(0).min()
    assert lower >= 62 * Q // 100
    # floor row pressures on a finer grid, plus one for upper
    uhi = u * 10 ** 7 // L + 1
    assert int((uhi @ (W + 1)).max()) <= F('.055') * F('.62') * Q * 10 ** 7
    assert int((uhi @ (P + 1)).max()) <= F('.063') * F('.62') * Q * 10 ** 7
    assert int(np.sort(P + 1, axis=0)[-k:].sum(0).max()) <= F('.53') * F('.62') * Q
    # |centered true| <= (|centered floor|+1)/Q
    V = F(sum((int(y) * int(x) for x, y in zip(u, ((abs(P - Q // N) + 1) ** 2).sum(1)))), L * Q ** 2)
    W0 = F(sum((int(y) * int(x) * int(z) for x, y, z in zip(u, r, (P * P).sum(1)))), 2 * L ** 2 * Q ** 2)
    print('radii', float(rad), 'd >=', lower / Q, 'V <=', float(V), 'W >=', float(W0))
    assert V <= F('.0463') and W0 >= F('.023')
    sp = normcheck(P - Q // N, Q, 1, F('.44') ** 2)
    # true t_i/Q-grid rounded down via summed entries, then divided by N
    sw = normcheck(W - (WT // N)[:, None], Q, 2, F('.04') * F('.66'))
    print('operator norms P centered, w centered <=', sp, sw)


if __name__ == '__main__':
    constants()
    for deg in (350, 600):
        verify(deg)
    print('ALL CHECKS PASSED')
