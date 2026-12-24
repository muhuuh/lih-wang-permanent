"""Free columns and a rest with a positive lower bound: proofs/corrected_sums.md.

constants() checks the numbers of the two classes with fractions. check_box()
constructs an explicit matrix of order 1000 and a box around it, and verifies with
integers that every doubly stochastic matrix in the box satisfies the conditions.
The matrix is proposed in floating point, all checks are done with integers.
"""

from fractions import Fraction as F
import numpy as np
from common import certificate


def constants():
    # 0 < k <= .031 n and min r >= .68
    t = F(31, 969)
    N = 969
    e = F('.01')
    mx = F('9.30')
    assert mx / (N - 2) < e
    assert F('.0375') + t * mx / (N - 2) < F('.038')
    assert t * (mx + e) < F('.31')
    assert F('.038') * 3 <= F('.128') - e
    assert mx + e + F('.31') < F(N, 100)
    assert F(11, 10) * 4 / F('.68') ** 2 + 11 * F(1000, 969) * e ** 2 < 10
    b = F('.61')
    req = F('.6221')
    cost = F(7, 12) * F('.035') * F('3.25')
    # W >= .68 k/(2N)
    diff = (b - req) * F('1.454') + (1 - b) * F('.245') - (1 - b * F('.68')) * t / 2 - t / (6 * (N
        - 1)) - cost
    print('cost <=', float(cost), 'margin over .6221 H for the whole class >=', float(diff))
    assert diff > 0
    assert certificate(100, F(10), 900, 600, True) > b
    mx = F('11.56')
    e = F('.012')
    b = F('.555')
    assert mx / (N - 2) < e and F('.04') + t * mx / (N - 2) < F('.041')
    assert t * (mx + e) < F('.38') and F('.041') <= F('.45') * (F('.108') - e)
    assert mx + e + F('.38') < F(N, 80)
    assert F(11, 10) * F('2.7') / F('.61') ** 2 + 11 * F(1000, 969) * e ** 2 < 10
    cost = (F(1, 2) + F('.45') / (6 * F('.55'))) * F('.037') * F('3.7')
    diff = (b - req) * F('.85') + (1 - b) * F('.377') - (1 - b * F('.61')) * t / 2 - t / (6 * (N - 1)) - cost
    print('second class cost <=', float(cost), 'margin >=', float(diff))
    assert diff > 0 and certificate(80, F(10), 900, 600, True) > b


def proposal(beta):
    # Dyadic blocks and a random sign for every other cell. The floating point scaling only supplies a center.
    n = 1000
    rng = np.random.default_rng(5)
    D = np.zeros((n, n))
    offset = 0
    for t in range(9):
        j = offset + 2 ** t
        D[offset:j, offset:j] = float(beta) / 2 ** t
        offset = j
    X = np.where(D > 0, 0, 1 + 0.75 * np.where(rng.random((n, n)) < 0.5, 1, -1.0))
    base = (4 * X).astype(np.int64)
    left = np.ones(n)
    right = np.ones(n)
    r = 1 - D.sum(1)
    c = 1 - D.sum(0)
    for _ in range(300):
        scale = r / X.sum(1)
        X *= scale[:, None]
        left *= scale
        scale = c / X.sum(0)
        X *= scale
        right *= scale
    return (D + X, base, np.rint(left * 10 ** 17).astype(np.int64),
        np.rint(right * 10 ** 17).astype(np.int64))


def scaling(base, left, right, lo, hi, L, beta):
    # Exact common denominator for the proposed diagonal scaling.
    Z = 4 * 10 ** 34
    assert left.min() > 0 and right.min() > 0 and (base.shape == (1000, 1000))
    rows = [0] * 1000
    cols = [0] * 1000
    fixed = [None] * 1000
    for level in range(9):
        size = 2 ** level
        for i in range(size - 1, 2 * size - 1):
            assert (Z * beta / size).denominator == 1
            fixed[i] = (size - 1, 2 * size - 1, int(Z * beta / size))
    for i in range(1000):
        a, b, d = fixed[i] or (0, 0, 0)
        for j in range(1000):
            sign = int(base[i, j])
            if a <= j < b:
                assert sign == 0 and int(lo[i, j]) * Z <= L * d <= int(hi[i, j]) * Z
                continue
            assert sign in (1, 7)
            w = int(left[i]) * int(right[j]) * sign
            rows[i] += w
            cols[j] += w
            if i >= 511:
                assert w * 10000 >= Z
            # relative neighbourhood of radius 1e-8
            assert int(lo[i, j]) * Z * 10 ** 8 <= L * w * (10 ** 8 - 1)
            assert int(hi[i, j]) * Z * 10 ** 8 >= L * w * (10 ** 8 + 1)
    targets = [int((1 - beta) * Z)] * 511 + [Z] * 489
    delta = max((abs(x - y) for values in (rows, cols) for x, y in zip(values, targets)))
    print('integer scaling residual <=', delta / Z)
    assert delta * 10 ** 13 <= Z


def check_box(beta):
    print('block mass', beta)
    first = beta == F('.3')
    n, k = (1000, 31)
    N = n - k
    L = 10 ** 11
    a, base, left, right = proposal(beta)
    # Round the leading square down, repair the last row and column. From here on only integers.
    A = np.floor(a * L).astype(np.int64)
    A[:-1, -1] = L - A[:-1, :-1].sum(1)
    A[-1, :-1] = L - A[:-1, :-1].sum(0)
    A[-1, -1] = L - A[-1, :-1].sum()
    assert A.min() > 0 and A.max() <= 38 * L // 100
    assert (A.sum(0) == L).all() and (A.sum(1) == L).all()
    print('largest distance from the floating point matrix', np.max(abs(A / L - a)))
    # the repaired last row and column get a larger radius
    rad = np.full_like(A, 200)
    rad[-1, :] = 2000
    rad[:, -1] = 2000
    rad[-1, -1] = 600000
    print('floating point matrix inside the box', bool((abs(a * L - A) <= rad).all()))
    lo = A - rad
    hi = A + rad
    assert lo.min() > 0 and hi.max() < 38 * L // 100
    scaling(base, left, right, lo, hi, L, beta)
    def sums(arr, power):
        return sum((int(z) ** power for z in arr.flat))
    vlow = F(sums(lo, 2), L ** 2) - 1
    vhigh = F(sums(hi, 2), L ** 2) - 1
    C = F(sums(lo[:, :k], 2), 2 * L ** 2) + F(sums(lo[:, :k], 3), 6 * L ** 3)
    print('v in', float(vlow), float(vhigh), 'C_F >=', float(C))
    HH = vhigh / 2 + F(sums(hi, 3), 6 * L ** 3) / F('.62')
    print('H <=', float(HH))
    if first:
        assert F('1.06') < vlow <= vhigh < F('1.08')
        assert C >= F('.245') and hi.max() < L // 3
    else:
        assert F('1.44') < vlow <= vhigh < F('1.45')
        assert C >= F('.377') and HH < F('.85')
    # r,u bounds, x=Np outward grid, all arrays signed int64
    U = hi[:, :k].sum(1)
    R = L - lo[:, :k].sum(1)
    assert int(U.max()) * 100 <= (32 if first else 39) * L
    Q = 100000
    assert int(hi[:, k:].max()) * N * Q + L < 2 ** 63
    low = lo[:, k:] * (N * Q) // R[:, None]
    up = (hi[:, k:] * (N * Q) + L - U[:, None] - 1) // (L - U[:, None])
    mx = 930 if first else 1156
    assert low.min() >= (128 if first else 108) * Q // 1000 and up.max() <= mx * Q // 100
    print('r >=', 1 - int(U.max()) / L, 'x in', float(low.min()) / Q, float(up.max()) / Q)
    # use a smaller bound than .01 if needed for individual e_i
    E = np.array([(int(u) * mx * Q + (N - 2) * L * 100 - 1) // ((N - 2) * L * 100) for u in U],
        dtype=np.int64)
    assert E.max() <= Q // 100 and (low > E[:, None]).all()
    # upper bound on the pressure u dot x, u rounded up by 1/10^6
    UQ = np.array([(int(u) * 10 ** 6 + L - 1) // L for u in U], dtype=np.int64)
    press = F(int((UQ @ up).max()), 10 ** 6 * Q * N)
    rec = F(int(((Q * 10 ** 6 + low - E[:, None] - 1) // (low - E[:, None])).sum(0).max()), N * 10 ** 6)
    dif = np.maximum(abs(low - Q), abs(up - Q)) + E[:, None]
    var = F(2 * sum((int(r) * int(u) * int(z) for r, u, z in zip(R, U, (dif * dif).sum(1)))),
        L ** 2 * N ** 2 * Q ** 2)
    print('max pressure <=', float(press), 'reciprocal <=', float(rec), 'sum variance <=', float(var))
    if first:
        assert press <= F('.0375') and rec <= F('3.25') and (var <= F('.035'))
    else:
        assert press <= F('.04') and rec <= F('3.70') and (var <= F('.037'))
    print('all conditions hold in the whole box')


if __name__ == '__main__':
    check_box(F('.3'))
    check_box(F('.375'))
    constants()
    print('ALL CHECKS PASSED')
