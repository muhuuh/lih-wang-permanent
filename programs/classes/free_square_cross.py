"""A free square with cross rectangles that vary: the table of proofs/free_square.md,
section 5. Everything is computed with fractions and rational bounds for logarithms.
"""

from fractions import Fraction as F
from common import certificate, log_low as loglo, root_up as up
co = {125: '.650', 130: '.659', 140: '.675', 150: '.689', 160: '.702', 180: '.724', 200: '.743', 250: '.779',
    300: '.800'}
tests = {160: [(3, 125)], 180: [(6, 125)], 200: [(7, 130), (4, 125)], 250: [(12, 150), (8, 140), (4, 130)],
    300: [(16, 160), (11, 160), (6, 140), (3, 140)], 400: [(24, 200), (17, 200), (10, 180), (6, 160)],
    500: [(33, 250), (22, 200), (15, 200), (9, 200)], 700: [(48, 300), (34, 300), (22, 250), (13, 250)],
    1000: [(77, 300), (55, 300), (37, 300), (23, 300)]}


def check():
    for d, v in co.items():
        assert certificate(d, F(10), d, 600, True) > F(v)
    for n, params in tests.items():
        h, c0 = (F('.204'), F('.6221')) if n >= 1000 else (F('.1575'), F('.627'))
        for (k, d), (M, P) in zip(params, [('1.10', '1.25'), ('1.25', '1.50'), ('1.50', '1.50'),
            ('1.60', '2.00')]):
            M = F(M)
            P = F(P)
            b = F(co[d])
            m = n - k
            w = F(k, m)
            delta = P * w
            lam = 2 - M - 2 * delta
            assert lam > 0 and delta < 1
            th = 2 * delta * (1 + up(2 * M) / lam) / (1 - delta)
            assert 0 < th < 1
            cap = max(P, (1 + th) * M)
            assert cap * d <= m and cap * (1 + w) <= 10
            c = (th - (1 - th) * loglo(1 / (1 - th))) / th ** 2
            g = 2 * w * max(F(0), c * P / lam - b / 2)
            loss = (w / 2 + g) ** 2 / (4 * ((1 - b) / 2 + g)) + w / (6 * (n - 1))
            room = (b - c0) * h - loss
            print('n k M P d', n, k, float(M), float(P), d, 'theta <=', round(float(th), 6), 'margin >=',
                float(room))
            assert room > 0


if __name__ == '__main__':
    check()
    print('ALL CHECKS PASSED')
