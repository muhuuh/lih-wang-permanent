"""Many free columns and enough common mass in the rest: the table of proofs/overlap.md.

Everything is computed with fractions.
"""

from fractions import Fraction as F
from common import certificate


def check():
    d = 375
    b = F('.83')
    assert certificate(d, F(10), 900, 700, True) > b
    for m, i in [('1.05', 85), ('1.10', 75), ('1.2', 57), ('1.3', 43), ('1.4', 32), ('1.5', 23), ('1.6', 17),
        ('1.65', 14), ('1.67', 13), ('2.10', 10)]:
        M = F(m)
        w = F(i, 1000 - i)
        a = M * w
        lam = (2 - M if M < 2 else F('.45')) - a
        assert lam > 4 * a and 1 - b - b * w > 0
        theta = 4 * a / (lam - 4 * a)
        assert theta < 1
        assert M * (1 + theta) * d <= 1000 - i
        price = (F(1, 2) + theta / (6 * (1 - theta))) * min(M, 2 * (M - 1)) * w / (lam - 2 * a)
        margin = (b - F('.6221')) * F('.204') - (1 - b) * w / 2 - w / (6 * 899) - price
        print(m, i, 'lambda >=', float(lam), '2eta <=', float(theta), 'price <=', float(price), 'margin >=',
            float(margin))
        assert margin > 0


if __name__ == '__main__':
    check()
    print('ALL CHECKS PASSED')
