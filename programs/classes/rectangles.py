"""Small rectangles with large entries: the table of proofs/scattered.md, section 7,
and the matrices of its example.
"""

from scattered import check, F


def two_by_two(y):
    f = [[F(c) for c in row] for row in y]
    ss = sum((sum(row) for row in f))
    g = 500
    assert ss <= F('.065') and min(f[0]) > F(1, 67)
    u = [F('.5') - sum(row) for row in f]
    v = [F('.5') - sum(col) for col in zip(*f)]
    assert sum(u) == sum(v) == 1 - ss
    b = [[x * y / ((1 - ss) * (g - 1)) for y in v] for x in u]
    assert all((0 <= c <= F(1, 1000) for row in b for c in row))
    assert [(g - 1) * sum(row) for row in b] == u and [(g - 1) * sum(col) for col in zip(*b)] == v
    return g * sum((c * c for row in f for c in row)) + g * (g - 1) * sum((c * c for row in b
        for c in row)) - F(1, 4)


def two_types(a):
    t = [F(a), F(a) - F('.001')]
    assert all((0 <= F('.5') - z <= F(249, 500) for z in t))
    return 250 * sum((z * z + (F('.5') - z) ** 2 / 249 for z in t)) - F(1, 4)


if __name__ == '__main__':
    check(350, '.04', '.11', '.49', '.555', '.55', 310, '.812', '1', -2)
    check(500, '.05', '.101', '.49', '.69', '.59', 440, '.85', '1', -1)
    check(500, '.05', '.101', '.49', '.60', '.56', 440, '.85', '1', -2)
    check(500, '.05', '.126', '.49', '.60', '.56', 440, '.85', '1', 2)
    check(600, '.05', '.12', '.49', '.62', '.56', 450, '.85', '1', 2)
    check(600, '.05', '.135', '.49', '.59', '.56', 450, '.85', '.9', 3)
    check(1000, '.065', '.13', '.49', '.61', '.55', 450, '.85', '1', 2)
    check(1000, '.05', '.13', '.49', '.59', '.55', 450, '.85', '1', 4)
    check(1200, '.06', '.13', '.49', '.58', '.55', 450, '.85', '1', 4)
    for n, v1, v2 in [(1000, two_types('.030'), two_types('.050')), (2000,
        two_by_two([['.034', '.020'], ['.003', '.002']]), two_by_two([['.047', '.016'], ['.001', '.001']]))]:
        print(n, 'v in both examples', float(v1), float(v2))
        assert F('.408') < v1 < F('1.2') < v2 < F('1.42')
        assert v2 / (2 * (1 - F('.065'))) < F('1.453')
    print('ALL CHECKS PASSED')
