"""Nearly two separate groups: all comparisons of proofs/groups.md, with fractions.
"""

from fractions import Fraction as F
from math import comb
from pathlib import Path
from common import log_low as loglo, root_up as up


def load():
    """The numbers need(n,K) for K = .05, .10, ..., section 4.8 of part 4."""
    file = Path(__file__).resolve().parents[1] / 'enough' / 'need.txt'
    table = {}
    for line in file.read_text().splitlines():
        if line[0] != '#':
            name, *values = line.split()
            table[1000 if name == '1000+' else int(name)] = [F(v) for v in values]
    return table


def s0(n, k):
    return loglo(F(n ** n, comb(n, k) * k ** k * (n - k) ** (n - k)))


def check():
    T = load()
    for lo, hi, cell, phi, need in [(12, 19, 33, '.05', '.943'), (20, 39, 31, '.05', '.852'), (40, 99, 30,
        '.07', '.808'), (100, 999, 30, '.09', '.798'), (1000, 1000, 30, '.099', '.793')]:
        f = F(phi)
        req = F(need)
        assert max((T[n][j] for n in range(lo, hi + 1) for j in range(cell))) < req
        # one column: it has an entry of at least 1-t
        t = (1 - up(1 - 2 * f)) / 2 + F(1, 10 ** 12)
        top = 1 - t + t * loglo(t) - 1 - (lo - 1) * loglo(1 - 1 / F(lo))
        gain = min((max(top, top + F(1, 5) * (F(j, 20) - top) - F(1, 24)) - T[n][j] for n in range(lo, hi + 1)
            for j in range(cell)))
        assert gain > 0
        # from this k on only n >= 2k is used
        end = lo // 2 + 1 if lo >= 40 else 10 if lo == 12 else 14
        if hi < 1000:
            end = min(end, hi // 2 + 1)
        if 2 * end <= hi or hi == 1000:
            floor = loglo(F(end, 2) / (end * f + F(1, 2))) / 2
            assert floor > req
        else:
            floor = F(10)
        values = []
        for k in range(2, end):
            n = max(lo, 2 * k)
            q = F(k * (n - k), n)
            v = k * f
            choices = [(loglo(q / (v + F(1, 2))) / 2, 'simple')]
            if v < F(1, 2):
                t = (1 - up(1 - 2 * v)) / 2 + F(1, 10 ** 12)
                swap = t + v / 2 - t * loglo(t) - (1 - t) * loglo(1 / (1 - t))
                choices.append((s0(n, k) - swap, 'swap'))
            # one more bound for the small orders
            if lo <= 39:
                t = F(2, 5)
                choices.append(((loglo(2 * t * q) + 1) / 2 - t / 5 + v * loglo(1 - t), 'tilt'))
            val, which = max(choices)
            values.append((val, k, which))
        worst = min(values)
        print(lo, 'through', hi if hi < 1000 else 'infinity', 'f', phi, 'need', need, 'singleton margin',
            float(gain), 'worst finite k', worst[1:], float(worst[0]), 'tail starts', end, float(floor))
        assert worst[0] > req


if __name__ == '__main__':
    check()
    print('ALL CHECKS PASSED')
