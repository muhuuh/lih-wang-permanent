"""Different large entries on a diagonal: the table of proofs/scattered.md, section 1.

Everything is computed with fractions and rational bounds for logarithms.
"""

from fractions import Fraction as F
from math import comb
from common import certificate, log_low as loglo


def cost(x):
    assert 0 < x < 1
    return (x - (1 - x) * loglo(1 / (1 - x))) / x ** 2


def check(m, p, h, q, P, M, d, b, A='1', block=0):
    p, h, q, P, M, b, A = map(F, (p, h, q, P, M, b, A))
    base = m
    if block > 0:
        assert base % block == 0
        m = base // block
    r = 1 - p
    u = 1 - q
    z = h - F(1, m)
    assert 0 < p < z < h < 1 and (h - F(16, m)) * r / p > 1
    rate = z * loglo(z / p) + (1 - z) * loglo((1 - z) / r)
    assert rate > 0
    term = total = 1
    for j in range(1, 46):
        term = term * m * rate / j
        total += term
    atom = 1 / total
    R = ((1 + F(1, m)) / h - 1) * p / r
    assert 0 < R < 1
    # moments sum_{j>=1} R^j j^s
    W = [R / (1 - R)]
    for s in range(1, 5):
        W.append(R / (1 - R) * (1 + sum((comb(s, k) * W[k] for k in range(s)))))
    v = ((h - F(4, m)) * r / p) ** 4
    chi = W[0]
    ratios = []
    for i in range(5):
        co = [1]
        for j in range(5):
            if i == j:
                continue
            co = [(a * j + c / F(4)) / abs(j - i) for a, c in zip(co + [0], [0] + co)]
        w = sum((a * c for a, c in zip(co, W)))
        den = 1 if i == 0 else v
        if i % 2:
            assert w < den
        chi += w * w / den
        ratios.append(float(w))
    kl = chi * atom
    m = base
    Q = u / q
    lam = 2 * q - M
    assert 0 < p < q <= F('.5') <= M and P >= q and (lam > M * (1 - 2 * q))
    t = (h + p) / r
    sup = max(A * h, u * p) / r
    theta = 2 * t * (P * (Q + sup / q) + M * (1 - 2 * q + p + sup)) / (lam - M * (1 - 2 * q))
    cap = max(A / r ** 2, P * (1 + sup / q) / r, M * (1 + theta))
    N = int((2 - h) * m)
    assert theta < 1 and u * p / r < q and (cap * d <= m) and (3 * cap <= 10)
    g = max(P * (2 * P - 2 * q + p), P * Q * (2 * P * Q - 1))
    # when D=max(P,P*l/q), D*(2D-q-l) increasing on l>=q for P>=q
    last = 2 * cost(theta) / (lam * r) * (g + 2 * A * P * Q * p / (m * r))
    strips = 2 * cost(u * p / (q * r)) * A * u / (q * r * r)
    if block:
        D = P * max(1 / r, Q)
        g = D * (2 * D - 2 * (q - p) / r)
        # Factor 2 for opposite orientations, 2 for covariance on the column group.
        last = 2 * cost(theta) / lam * (g + 4 * A * P * Q * p / (m * r * r))
        strips *= r
    gain = (q - p) ** 2 + q * q * F(m, m + 1)
    expense = last + strips + 1 / (2 * (2 - h)) - b * gain
    # proofs/enough.md
    H0, c0 = (F('.204'), F('.6221')) if m >= 500 else (F('.165'), F('.627'))
    assert expense > 0 and b < 1
    count = 1 if not block else abs(block)
    slack = (b - c0) * H0 - kl - 1 / F(6 * (N - 1)) - count * expense ** 2 / (2 * m * (1 - b))
    if block:
        print('component bound', block)
    print('m', m, 'p h q P M A', *[float(x) for x in (p, h, q, P, M, A)])
    print('atom R ratio chi KL', *[float(x) for x in (atom, R, v, chi, kl)], 'shifts', ratios)
    print('theta cap last strips gain expense margin',
        *[float(x) for x in (theta, cap, last, strips, gain, expense, slack)])
    assert slack > 0 and certificate(d, F(10), N, 600, True) > b


if __name__ == '__main__':
    check(150, '.04', '.15', '.495', '.535', '.515', 165, '.711', '.80')
    check(175, '.04', '.14', '.495', '.56', '.535', 180, '.728', '.87')
    check(200, '.04', '.13', '.495', '.56', '.545', 180, '.729', '.94')
    check(250, '.04', '.12', '.49', '.61', '.56', 225, '.766', '.90')
    check(300, '.04', '.115', '.49', '.62', '.56', 265, '.79')
    check(350, '.03', '.09', '.49', '.65', '.59', 310, '.812')
    check(400, '.035', '.09', '.49', '.68', '.59', 350, '.827')
    check(450, '.04', '.09', '.49', '.69', '.59', 400, '.842')
    check(500, '.04', '.09', '.49', '.72', '.60', 450, '.85')
    check(500, '.05', '.101', '.49', '.70', '.59', 440, '.85')
    check(600, '.06', '.11', '.49', '.68', '.58', 450, '.85')
    print('ALL CHECKS PASSED')
