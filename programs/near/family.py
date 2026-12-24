"""The certificates for all orders n >= 40 at once (part5_near_J.md, 5.3), exact.

    python family.py            (all orders needed, one after the other)
    python family.py k m        (part k of m, k = 0..m-1, to use several processors)

The seven files n40up_j*.json.gz contain Gram matrices that are polynomials in x = 1/n.
Multiplied by D(x), a fixed product of factors 1 - qx, both sides of the identity (2) are
combinations of graph sums whose coefficients are polynomials in x. The program counts
their degree d from the file and checks the identity at d+1 orders from 40 on, every
coefficient as a fraction. Two polynomials of degree d that agree at d+1 points are equal,
so the identity holds for every n >= 40. The remainder is bounded on the whole interval
0 <= x <= 1/40, and the coefficient matrices are positive definite. The weights of
Lemma 5.1, the signs of the numbers b and the value L(n) >= .242455 are checked too.
"""
import sys
from identity import *


def degree(d):
    """bound for the degree in x of D(x) times both sides; also checks that no negative power of x occurs"""
    deg_D = sum(DD.values())
    out = [deg_D + 2 + 4]                       # left side: degrees 2 to 8, a0 v^2 and c v^3
    for power, z in zip((2, 3, 4), d['b'][:3]):
        if F(z):
            out.append(deg_D + 2 * power + 2)
    for kind, g, s, L in d['R']:
        edges = sum(map(sum, g))
        assert edges >= s
        out.append(len(L) - 1 - s + edges + (2 if kind == 'v' else 0))
    for block in d['blocks']:
        i, j = block['i'], block['j']
        for f in block['flags']:                # no empty line except the marked ones, so at most n^2 from empty lines
            assert all(any(r) for r in f[1:]) and all(any(c) for c in list(zip(*f))[1:])
        top = max(block['ord'][a] + block['ord'][b] for z, a, b, q in block['Q'])
        extra = {'a': 0, 'u': 2, 'v': 2, 'w': 4}[block['mode']]
        out.append(deg_D + d['dl'] + top // 2 + 2 + extra - 7 + i + j)
    return max(out)


def remainder(d, parts=100):
    """bound of the remainder on 0 <= x <= 1/40, by the polynomial around the middle of each part, in integers"""
    assert F(d['x0']) == 0 and F(d['x1']) == F(1, 40)
    unit = 80 * parts                           # x = (c + w) / unit, c = 1, 3, 5, ..., |w| <= 1
    weights = [1 / prod((1 - q * F(c + 1, unit)) ** k for q, k in DD.items()) for c in range(1, 2 * parts, 2)]
    total = F(0)
    for kind, g, s, L in d['R']:
        assert s == 0
        L = [F(z) for z in L]
        M = lcm(*(z.denominator for z in L))
        top = len(L) - 1
        A = [int(z * M) * unit ** (top - k) for k, z in enumerate(L)]
        best = F(0)
        for c, weight in zip(range(1, 2 * parts, 2), weights):
            q = A[:]
            for a in range(top):
                for k in range(top - 1, a - 1, -1):
                    q[k] += c * q[k + 1]
            best = max(best, sum(map(abs, q)) * weight)
        edges = sum(map(sum, g)) + (2 if kind == 'v' else 0)
        total += best / (M * unit ** top) * F(d['v0']) ** ((edges - 4) // 2)
    return total


if __name__ == '__main__':
    k, m = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (0, 1)
    data = [load(name) for name in files(40)]
    top = max(degree(d) for d in data)
    good = True
    for j, d in enumerate(data):
        eps = remainder(d)
        ok = F(d['a']) <= F(d['a0']) - eps
        good = good and ok
        print('file', j, 'remainder on the whole interval at most %.6f' % float(eps), 'allowed', float(F(d['a0']) - F(d['a'])), ok, flush=True)
    for j, d in enumerate(data):                # the numbers of Lemma 5.1
        weights = [sum((F(comb(j, i), comb(6, i) * 2 ** i) for i in range(k - 1)), F(0)) for k in range(2, 9)]
        good = good and [F(z) for z in d['w']] == weights and F(d['v0']) == F(7, 10) and all(F(z) >= 0 for z in d['b'])
    al = [F(d['a']) for d in data]
    L = min(((7 - j) * (al[j] if j < 7 else 0) + F(j, 2) * (al[j - 1] if j else 0)) / 7 for j in range(8))
    good = good and L >= F('.242455')
    print('weights, signs and v <= .7:', good, ', L(n) = min d_j =', float(L), flush=True)
    orders = list(range(40, 40 + top + 1))
    print('degree in x at most', top, ', orders checked:', orders[0], 'to', orders[-1], flush=True)
    for n in orders[k::m]:
        e = Eng(n)
        e.memo_p2 = {}
        flag_reduce.__defaults__[0].clear()
        result = [check2(e, d) for d in data]
        ok = all(r['bad'] == 0 and r['psd'] for r in result)
        good = good and ok
        print('order', n, 'identities of the seven files and definiteness:', ok, f'{time.time() - T0:.0f}s', flush=True)
    print(f'PART {k} OF {m} HOLDS' if good and m > 1 else 'THE FAMILY HOLDS FOR ALL n >= 40' if good else 'FAILURE')
