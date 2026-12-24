"""A constant large diagonal and three varying blocks: the numbers of proofs/diagonal.md.

Everything is computed with fractions and rational bounds for logarithms.
"""

from fractions import Fraction as F
from common import certificate, log_low as loglo, root_up as up


def check():
    amax = F('.036')
    r = 1 - amax
    s = F('.078')
    rate = s * loglo(s / amax) + (1 - s) * loglo((1 - s) / r)
    assert rate > 0
    summand = total = 1
    for j in range(1, 36):
        summand = summand * 500 * rate / j
        total += summand
    print('binomial atom <=', float(1 / total))
    assert 1 / total < F('.0001')
    ratio = (F('1.002') / F('.08') - 1) * amax / r
    assert ratio < F('.432')
    factor = 1 / (1 - ratio) + ratio / (1 - ratio) ** 2 / ((s - amax) * 500)
    assert factor < 2
    theta = (F('.08') + F('.08') * (2 + up(F(2)) / F('.18'))) / r
    c = (theta - (1 - theta) * loglo(1 / (1 - theta))) / theta ** 2
    print('theta <=', float(theta), 'KL factor <=', float(c))
    assert c < F('.84') and (1 + theta) * 260 < 500
    assert F(1, 2) * (1 + 1 / F(459) + F(500, 459 ** 2)) < F('.51')
    assert 1 / F('3.84') < F('.261')
    assert F(1, 6 * 959) < F('.00018')
    assert F(2 * 500, 499) < F('2.005')
    assert F(1, 459) < F(1, 260) and 1 / (500 * r) < F(1, 260)
    assert 2 * (1 + theta) < 10
    worst = 1
    for j in range(360):
        lo = F(j, 10000)
        hi = lo + F(1, 10000)
        X = 499 * max(0, lo - F('.001')) ** 2
        for y in [F(0), F('.5'), max(0, F('.408') - X)]:
            H = max(F('.204'), (y + X) / 2)
            price = F('.84') * hi / (2 * r) * (1 + F('2.005') * y / F('.18'))
            margin = F('.1679') * H + F('52.5') * lo ** 2 - F('.771') * hi - F('.00038') - price
            if margin < worst:
                worst = margin
                at = (j, y)
    assert worst > 0
    print('minimum lower bound on G-.6221 H', float(worst), 'at', at[0], float(at[1]))
    assert certificate(260, F(10), 960, 600, True) > F('.79')


if __name__ == '__main__':
    check()
    print('ALL CHECKS PASSED')
