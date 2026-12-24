"""Order 11 up to v = .43 (section 5.6 of part5_near_J.md): exact check of both certificates.

    python order11.py

For n11_half.json and n11_curvature.json the program checks with fractions:
the numbers for the degrees 10 and 11, that all Gram matrices are positive definite, and
the identity, coefficient by coefficient in graph sums (see ../common/graphsums.py). The
tables of averages are built on the first run (some minutes) and kept in tables_11.pkl.
"""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
from graphsums import *
HERE = os.path.dirname(os.path.abspath(__file__))

N = 11
W = {'half': lambda k: 1 - F(2, 2 ** k), 'curv': lambda k: F(4 * k * (k - 1), 2 ** k)}


def load(name):
    return json.load(open(os.path.join(HERE, 'certificates', 'n11_%s.json' % name)))


def positive_definite(M):
    """all leading principal minors of an integer matrix are positive, fraction-free elimination"""
    M = [r[:] for r in M]
    prev = 1
    for k in range(len(M)):
        if M[k][k] <= 0:
            return False
        for a in range(k + 1, len(M)):
            for b in range(k + 1, len(M)):
                M[a][b] = (M[a][b] * M[k][k] - M[a][k] * M[k][b]) // prev
        prev = M[k][k]
    return True


def static(c):
    """tail numbers and definiteness"""
    v1 = F(43, 100)
    ok = c['n'] == N and c['K'] == 9 and F(c['va']) == 0 and F(c['vb']) == v1 and c['lines'] == []
    ok = ok and F(c['eps']) == (F(1, 1000) if c['target'] == 'half' else F(1, 2))
    # |gamma_k| <= beta_k v for v <= v1, inequality (4)
    for k in (10, 11):
        square = F(N ** N, k ** k * (N - k) ** (N - k)) * v1 ** (k - 2)
        ok = ok and F(c['tail'][str(k)]) > 0 and F(c['tail'][str(k)]) ** 2 >= square
    for number, block in enumerate(c['blocks']):
        L = len(block['basis'])
        Q = [[None] * L for _ in range(L)]
        for b, a, e, z in c['Q']:
            if b == number:
                Q[a][e] = Q[e][a] = F(z)
        # rounding to multiples of 10^-40 changes the form by less than L 10^-40
        unit = 10 ** 40
        M = [[round(z * unit) for z in row] for row in Q]
        for a in range(L):
            M[a][a] -= L
        ok = ok and positive_definite(M) and all(F(d) != 0 for d in block['d'])
    return ok


def right(c, tables):
    """the squares as a combination of graph sums"""
    T = {ty: ({r: k for k, r in enumerate(R)}, E) for ty, R, E in tables.T}
    regions = {k: {tuple(a): F(b) for a, b in q} for k, q in c['regions'].items()}
    assert regions == {'vb-v': {(): F(43, 100), (2,): -F(1, N * N)}}
    regions['1'] = {(): F(1)}
    out = {}
    memo = {}
    for b, a, e, z in c['Q']:
        B = c['blocks'][b]
        w = F(z) * (1 if a == e else 2) / (F(B['d'][a]) * F(B['d'][e]))
        index, E = T['%d%d' % (B['i'], B['j'])]
        for M1, c1 in B['basis'][a]:
            for M2, c2 in B['basis'][e]:
                p, q = sorted((index[tuple(map(tuple, M1))], index[tuple(map(tuple, M2))]))
                key = B['region'], B['i'], B['j'], p, q
                if key not in memo:
                    memo[key] = mulq(E[p, q], regions[B['region']])
                for g, x in memo[key].items():
                    out[g] = out.get(g, F(0)) + w * F(c1) * F(c2) * x
    return out


def left(c, eps):
    """sum of w_k gamma_k up to degree 9 minus (eps + omega) v"""
    w = W[c['target']]
    omega = sum(w(k) * F(c['tail'][str(k)]) for k in (10, 11))
    t = coeffs(w, 9, N)
    t[((2,),)] = t.get(((2,),), F(0)) - (eps + omega) / N ** 2
    return t


def different(A, B):
    return sum(1 for g in set(A) | set(B) if A.get(g, 0) != B.get(g, 0))


if __name__ == '__main__':
    good = True
    data = {name: load(name) for name in ('half', 'curvature')}
    for name, c in data.items():
        s = static(c)
        good = good and s
        print(name, 'numbers for the degrees 10 and 11, all Gram matrices positive definite:', s, flush=True)
    tables = Tables(N, folder=HERE)
    for name, c in data.items():
        R = right(c, tables)
        eps = F(c['eps'])
        d = different(left(c, eps), R)
        control = different(left(c, eps + F(1, 10 ** 9)), R)
        good = good and d == 0 and control > 0
        print(name, 'graph sums', len(R), 'different coefficients', d, '(with a changed constant:', control, ')', flush=True)
    print('ORDER 11 HOLDS' if good else 'FAILURE')
