"""Order 1000 with 63 selected columns: proofs/weighted.md, section 6.

uniform() checks the numbers with fractions. boxes() and proof() enclose the scaled
matrix for three random patterns of zeros and verify all conditions with integers.
Floating point numbers only suggest the scaling factors and a triangular factor.
"""

import numpy as np
from fractions import Fraction as F
from common import certificate, log_low as loglo, root_up as up
n = 1000
k = 63
N = n - k
L = 10 ** 9
Q = 10 ** 7


def boxes(seed):
    rng = np.random.default_rng(seed)
    mask = rng.random((n, n)) < 0.35
    D = np.zeros((n, n), dtype=np.int64)
    for t in range(9):
        j = 2 ** t
        D[j - 1:2 * j - 1, j - 1:2 * j - 1] = 3 * L // (10 * j)
    mask[D > 0] = False
    r = L - D.sum(1)
    for Z in [mask, mask.T]:
        bits = [int.from_bytes(b.tobytes(), 'little') for b in np.packbits(Z, axis=1)]
        assert min(((a & b).bit_count() for a in bits for b in bits)) >= 40
    # find suggested (non-certified until below) row and column factors
    M = mask.astype(float)
    y = np.ones(n)
    for _ in range(50):
        x = r / L / (M @ y)
        y = r / L / (M.T @ x)
    G = 10 ** 14
    X = [round(float(t) * G) for t in x]
    Y = [round(float(t) * G) for t in y]
    assert min(X) > 0 and min(Y) > 0
    assert min(X) * min(Y) * 10000 >= 9 * G * G and max(X) * max(Y) * 100 < G * G
    sums = [0] * n
    lo = D.copy()
    hi = D.copy()
    for i in range(n):
        tmp = 0
        for j in np.flatnonzero(mask[i]):
            z = X[i] * Y[j]
            tmp += z
            sums[j] += z
            lo[i, j] = z * L * 999999 // (G * G * 10 ** 6)
            hi[i, j] = z * L * 1000001 // (G * G * 10 ** 6) + 1
        assert abs(tmp * L - G * G * int(r[i])) * 10 ** 10 <= G * G * int(r[i])
    assert all((abs(s * L - G * G * int(v)) * 10 ** 10 <= G * G * int(v) for s, v in zip(sums, r)))
    return (lo, hi)


def proof(lo, hi):
    assert 0 <= lo.min() and (hi >= lo).all() and (hi.max() <= 3 * L // 10)
    u = lo[:, :k].sum(1)
    v = hi[:, :k].sum(1)
    assert max(v) <= 35 * L // 100 and sum((int(a) ** 2 for a in v)) <= 9 * L * L
    # h arithmetic with Python integers
    def moment(T, d):
        return F(sum((int(t) ** d for t in T.flat)), L ** d)
    H = (moment(hi, 2) - 1) / 2 + moment(hi, 3) / (6 * F('.7'))
    CF = moment(lo[:, :k], 2) / 2 + moment(lo[:, :k], 3) / 6
    assert CF >= F('.324') and H < F('1.10')
    p = lo[:, k:] * Q // (L - u[:, None])
    z = hi[:, k:] * Q // (L - v[:, None]) + 1
    assert z.max() <= 50000 and (z - p).max() <= 3
    assert (z * L * 10000 <= 65 * Q * (L - v)[:, None]).all()
    assert (z * z).sum() <= 286 * Q * Q // 100
    assert np.sort(p, axis=0)[:N].sum(0).min() >= 745 * Q // 1000
    assert z.sum(0).max() <= 1085 * Q // 1000
    assert int((v @ z).max()) <= F('.115') * F('.745') * L * Q
    t = p - Q // N
    rad = up(F(int((t * t).sum(1).max()), Q ** 2)) + F(4 * 32, Q)
    assert rad < F('.053')
    # centered variance bound with arbitrary center 1/N
    W = F(sum((int(a) * int(L - b) * int(c) for a, b, c in zip(u, v, (p * p).sum(1)))), 2 * L ** 2 * Q ** 2)
    V = F(sum((int(b) * int(c) for b, c in zip(v, ((abs(t) + 4) ** 2).sum(1)))), L * Q ** 2)
    assert W >= F('.078') and V <= F('.118')
    print('H upper, CF W lower, V rho upper', *[float(t) for t in [H, CF, W, V, rad]], flush=True)
    # Exact PSD check by an approximate triangular factor and residual norm.
    # The Cholesky computation may be inexact; only the integer condition counts.
    A = (274 * Q // 1000) ** 2 * np.eye(N, dtype=np.int64) - t.T @ t
    R = np.rint(np.linalg.cholesky(A.astype(float))).astype(np.int64)
    assert abs(R).max() <= 3000000
    resid = int(abs(A - R @ R.T).sum(0).max())
    op = up(F((274 * Q // 1000) ** 2 + resid, Q ** 2)) + F(4000, Q)
    print('op upper', float(op), flush=True)
    assert op <= F('.275')


def uniform():
    d = F('.745')
    D = F('1.085')
    a = M = F('.005')
    a0 = F('.0065')
    V = F('.118')
    P = F('.275')
    rho = F('.053')
    lam = d - P * P
    Z = (up(F(72)) * P + up(D * a0 * V) / (lam - a)) / lam
    B = 2 * (M + 4 * a * Z) / d + 2 * rho * (up(2 * M) + 4 * a * Z) / lam
    E = 2 * rho * Z + B * F('.465')
    down = 1 - 1 / D + E
    inc = 1 / d - 1 + E
    assert down < 1 and (1 + inc) * 109 * M < 1 and ((1 + inc) ** 2 * F('2.86') < 10)
    price = (down - (1 - down) * loglo(1 / (1 - down))) / down ** 2 * V / (lam - a)
    b = F('.618')
    assert certificate(109, F(10), 937, 600, True) > b
    margin = (b - F('.6221')) * F('1.1') + (1 - b) * F('.324') + b * F('.078') - F(k, 2 * N) - F(k,
        6 * (n - 1) * (N - 1)) - price
    print('Z B theta+ theta- price margin', *[float(t) for t in [Z, B, down, inc, price, margin]], flush=True)
    assert margin > 0


if __name__ == '__main__':
    uniform()
    for sd in (5, 6, 7):
        a, b = boxes(sd)
        for trans in (False, True):
            print('seed', sd, 'transpose', trans, flush=True)
            proof(a.T if trans else a, b.T if trans else b)
    print('ALL CHECKS PASSED')
