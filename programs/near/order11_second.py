"""Order 11, second program: both identities of section 5.6 of part5_near_J.md at a random
matrix with zero line sums, modulo a random prime.

    python order11_second.py [seed]

It uses only the definitions: the sums over different rows and columns are enumerated, one
free cell is summed in closed form. The left side comes from sums of subpermanents. Changed
data (one Gram entry, one constant, the matrix without its transpose) must not agree.
"""

import json, itertools, sys, time, random
from fractions import Fraction as Fr
from math import factorial, comb
import numpy as np
from numba import njit
BASE = 'certificates/'


def fm(x, p):
    x = Fr(x)
    d = x.denominator % p
    if d == 0:
        raise ZeroDivisionError
    return x.numerator % p * pow(d, -1, p) % p


class Sets:
    def __init__(s, N):
        s.N = N
        s.sub = {i: list(itertools.combinations(range(N), i)) for i in range(5)}
        s.pos = {i: {c: k for k, c in enumerate(s.sub[i])} for i in range(5)}
        s.maps = {p: np.array(list(itertools.permutations(range(N), p)),
            dtype=np.int64).reshape(factorial(N) // factorial(N - p), p) for p in range(5)}
        s.idx = {}
    def index(s, p, i):
        if (p, i) not in s.idx:
            s.idx[p, i] = np.array([s.pos[i][tuple(sorted((int(x) for x in r[:i])))] for r in s.maps[p]],
                dtype=np.int64)
        return s.idx[p, i]


def proj(S, i, p):
    """P_i = I - D^T (D D^T)^-1 D modulo p, D = incidence of (i-1)-subsets in i-subsets"""
    m = len(S.sub[i])
    if i == 0:
        return np.ones((1, 1), np.int64)
    k = len(S.sub[i - 1])
    D = np.zeros((k, m), np.int64)
    for b, R in enumerate(S.sub[i]):
        for Q in itertools.combinations(R, i - 1):
            D[S.pos[i - 1][Q], b] = 1
    A = np.concatenate([D @ D.T, D], axis=1) % p
    for c in range(k):
        r = c + int(np.nonzero(A[c:, c])[0][0])
        if r != c:
            A[[c, r]] = A[[r, c]]
        A[c] = A[c] * pow(int(A[c, c]), -1, p) % p
        for r in range(k):
            if r != c and A[r, c]:
                A[r] = (A[r] - A[r, c] * A[c]) % p
    # D is 0/1 with at most N ones in a column: no overflow
    P = (np.eye(m, dtype=np.int64) - D.T @ A[:, k:] % p) % p
    assert (P == P.T).all() and (D @ P % p == 0).all() and (int(np.trace(P)) % p == (m - k) % p)
    assert (mm(P[:3], P, p) == P[:3]).all()
    return P


@njit(cache=True)
def mm(A, B, p):
    C = np.zeros((A.shape[0], B.shape[1]), np.int64)
    for i in range(A.shape[0]):
        for k in range(A.shape[1]):
            a = A[i, k]
            if a:
                for j in range(B.shape[1]):
                    C[i, j] = (C[i, j] + a * B[k, j]) % p
    return C


@njit(cache=True)
def flagsum(PW, p, N, c0e, rows, rowi, cols, coli, col0, cellrow, celle, closed, cl_slot, cl_e, nR, nS):
    out = np.zeros((nR, nS), np.int64)
    q = cols.shape[1]
    pr = rows.shape[1]
    base0 = PW[c0e, 0, 0]
    W = np.ones((q + 1, N), np.int64)
    C = np.zeros(N, np.int64)
    for ir in range(rows.shape[0]):
        base = base0
        for a in range(pr):
            if col0[a] > 0:
                base = base * PW[col0[a], rows[ir, a] + 1, 0] % p
        for b in range(q):
            e = celle[b]
            if e == 0:
                for s in range(N):
                    W[b, s] = 1
            else:
                r = 0 if cellrow[b] < 0 else rows[ir, cellrow[b]] + 1
                for s in range(N):
                    W[b, s] = PW[e, r, s + 1]
        tot = np.int64(0)
        if closed == 1:
            # the closed cell lies in a known row
            r = 0 if cl_slot < 0 else rows[ir, cl_slot] + 1
            for s in range(N):
                C[s] = PW[cl_e, r, s + 1]
                tot += C[s]
        elif closed == 2:
            # row and column of the closed cell are both free
            for s in range(N):
                t = np.int64(0)
                for r in range(N):
                    u = True
                    for a in range(pr):
                        if rows[ir, a] == r:
                            u = False
                    if u:
                        t += PW[cl_e, r + 1, s + 1]
                C[s] = t % p
                tot += C[s]
        tot %= p
        k = rowi[ir]
        for js in range(cols.shape[0]):
            x = base
            t = tot
            for b in range(q):
                x = x * W[b, cols[js, b]] % p
                t -= C[cols[js, b]]
            if closed > 0:
                x = x * ((t % p + p) % p) % p
            out[k, coli[js]] += x
        for s in range(nS):
            out[k, s] %= p
    return out


def T(PW, S, M, i, j, p):
    """T_M(R,S) for a flag M whose cells outside the corner lie in different rows and columns"""
    pr, q = (len(M) - 1, len(M[0]) - 1)
    N = S.N
    cells = [(a, b, M[a][b]) for a in range(pr + 1) for b in range(q + 1) if M[a][b] and (a, b) != (0, 0)]
    ra = [a for a, _, _ in cells if a]
    cb = [b for _, b, _ in cells if b]
    assert len(set(ra)) == len(ra) and len(set(cb)) == len(cb)
    # no empty unlabelled line
    assert all((a in ra for a in range(i + 1, pr + 1))) and all((b in cb for b in range(j + 1, q + 1)))
    assert sum((1 for a, _, _ in cells if a == 0)) <= 1 and sum((1 for _, b, _ in cells if b == 0)) <= 1
    # choose the closed cell: prefer both lines unlabelled, then an unlabelled column, then an unlabelled
    # row (by transposition)
    best = None
    for c in cells:
        a, b, e = c
        if a > i and b > j:
            best = (2, c)
            break
    if best is None:
        for c in cells:
            if c[1] > j:
                best = (1, c)
                break
    if best is None:
        for c in cells:
            if c[0] > i:
                Mt = [list(r) for r in zip(*M)]
                return T(PW.transpose(0, 2, 1).copy(), S, Mt, j, i, p).T
    drop_r = best[1][0] if best and best[0] == 2 else None
    drop_c = best[1][1] if best else None
    rl = [a for a in range(1, pr + 1) if a != drop_r]
    cl = [b for b in range(1, q + 1) if b != drop_c]
    rslot = {a: k for k, a in enumerate(rl)}
    col0 = np.array([M[a][0] for a in rl] + [0], dtype=np.int64)
    cr = []
    ce = []
    for b in cl:
        c = [(a, e) for a, bb, e in cells if bb == b]
        if c:
            cr.append(-1 if c[0][0] == 0 else rslot[c[0][0]])
            ce.append(c[0][1])
        else:
            cr.append(-1)
            ce.append(0)
    closed = best[0] if best else 0
    slot = -1
    e = 0
    if best:
        a, _, e = best[1]
        if closed == 1:
            slot = -1 if a == 0 else rslot[a]
    P, Q = (len(rl), len(cl))
    return flagsum(PW, p, N, M[0][0], S.maps[P], S.index(P, i), S.maps[Q], S.index(Q, j), col0,
        np.array(cr + [0], dtype=np.int64), np.array(ce + [0], dtype=np.int64), closed, slot, e,
        len(S.sub[i]), len(S.sub[j]))


@njit(cache=True)
def gram(F, p):
    n = F.shape[0]
    G = np.zeros((n, n), np.int64)
    for a in range(n):
        for b in range(a, n):
            s = np.int64(0)
            for x in range(F.shape[1]):
                s = (s + F[a, x] * F[b, x]) % p
            G[a, b] = s
            G[b, a] = s
    return G


def powers(X, p, emax=5):
    X = np.array(X, dtype=np.int64) % p
    PW = np.ones((emax + 1,) + X.shape, np.int64)
    for e in range(1, emax + 1):
        PW[e] = PW[e - 1] * X % p
    return PW


def load(names):
    C = {f: json.load(open(BASE + f)) for f in names}
    fl = {}
    for c in C.values():
        for b in c['blocks']:
            for f in b['basis']:
                for M, _ in f:
                    M = tuple(map(tuple, M))
                    L = fl.setdefault((b['i'], b['j']), [])
                    if M not in L:
                        L.append(M)
    return (C, fl)


def averages(X, n, p, fl, S, PM, which, log=True):
    tot = {w: {t: np.zeros((len(v), len(v)), np.int64) for t, v in fl.items()} for w in which}
    t0 = time.time()
    for w in which:
        Y = np.array(X, dtype=np.int64) % p
        if w == 'XT':
            Y = Y.T.copy()
        for r in range(n):
            for c in range(n):
                ro = [r] + [x for x in range(n) if x != r]
                co = [c] + [x for x in range(n) if x != c]
                Z = Y[np.ix_(ro, co)]
                PW = powers(Z, p)
                wt = (1 + int(Y[r, c])) % p
                for (i, j), v in fl.items():
                    F = np.zeros((len(v), len(S.sub[i]) * len(S.sub[j])), np.int64)
                    for a, M in enumerate(v):
                        F[a] = mm(mm(PM[i], T(PW, S, M, i, j, p), p), PM[j], p).ravel()
                    tot[w][i, j] = (tot[w][i, j] + wt * gram(F, p)) % p
            if log and r in (0, n // 2, n - 1):
                print('  ', w, 'row', r, round(time.time() - t0), 's', flush=True)
    return tot


def left(X, n, p):
    """c_k, k<=n, from sigma_k; and P(1), P(1/2) from permanents as a control"""
    X = [[int(x) % p for x in r] for r in X]
    def dp(A):
        f = [0] * (1 << n)
        f[0] = 1
        for r in range(n):
            for m in range((1 << n) - 1, 0, -1):
                s = f[m]
                mm_ = m
                while mm_:
                    b = mm_ & -mm_
                    s += A[r][b.bit_length() - 1] * f[m ^ b]
                    mm_ ^= b
                f[m] = s % p
        return f
    f = dp(X)
    sig = [0] * (n + 1)
    for m, x in enumerate(f):
        sig[bin(m).count('1')] += x
    fn = pow(factorial(n), -1, p)
    c = [factorial(n - k) * sig[k] * fn % p for k in range(n + 1)]
    def perm(A):
        g = {0: 1}
        for r in range(n):
            h = {}
            for m, x in g.items():
                for j in range(n):
                    if not m >> j & 1:
                        h[m | 1 << j] = (h.get(m | 1 << j, 0) + x * A[r][j]) % p
            g = h
        return g[(1 << n) - 1]
    i2 = pow(2, -1, p)
    P1 = perm([[1 + x for x in r] for r in X]) * fn % p
    Ph = perm([[1 + x * i2 for x in r] for r in X]) * fn % p
    assert c[0] == 1 and c[1] == 0 and (sum(c) % p == P1) and (sum((x * pow(i2, k, p) for k,
        x in enumerate(c))) % p == Ph)
    return (c, P1, Ph)


def weights(target, n):
    return {k: 1 - Fr(2, 2 ** k) if target == 'half' else Fr(k * (k - 1) * 4, 2 ** k) for k in range(2, n
        + 1)}


def right(C, G, fl, v, p, Q=None):
    idx = {t: {M: k for k, M in enumerate(L)} for t, L in fl.items()}
    vb = fm(C['vb'], p)
    n = C['n']
    assert set(C['regions']) == {'vb-v'} and sorted(map(str, C['regions']['vb-v'])) == sorted(map(str,
        [[[2], '-1/%d' % (n * n)], [[], C['vb']]]))
    rho = {'1': 1, 'vb-v': (vb - v) % p}
    Q = Q or C['Q']
    byb = {}
    for b, a, e, x in Q:
        assert a <= e
        byb.setdefault(b, {})[a, e] = x
    tot = 0
    for bi, b in enumerate(C['blocks']):
        ty = (b['i'], b['j'])
        L = fl[ty]
        nb = len(b['basis'])
        K = np.zeros((nb, len(L)), np.int64)
        for a, f in enumerate(b['basis']):
            for M, co in f:
                k = idx[ty][tuple(map(tuple, M))]
                K[a, k] = (K[a, k] + fm(co, p)) % p
        GG = mm(mm(K, G[ty], p), K.T.copy(), p)
        d = [pow(fm(x, p), -1, p) for x in b['d']]
        s = 0
        for (a, e), x in byb[bi].items():
            s += (1 if a == e else 2) * fm(x, p) * int(GG[a, e]) * d[a] * d[e]
        tot += rho[b['region']] * s
    return tot % p


def main(seed, which=('X', 'XT')):
    n = 11
    good = True
    rng = random.SystemRandom() if seed is None else random.Random(seed)
    def isp(m):
        if m % 2 == 0:
            return False
        d, s = (m - 1, 0)
        while d % 2 == 0:
            d //= 2
            s += 1
        for a in (2, 3, 5, 7, 11, 13, 17):
            x = pow(a, d, m)
            if x in (1, m - 1):
                continue
            for _ in range(s - 1):
                x = x * x % m
                if x == m - 1:
                    break
            else:
                return False
        return True
    while True:
        p = rng.randrange(2 ** 30, 2 ** 31)
        if isp(p):
            break
    S = Sets(n - 1)
    C, fl = load(['n11_half.json', 'n11_curvature.json'])
    print('n', n, 'prime', p, 'flags', {t: len(v) for t, v in fl.items()}, flush=True)
    PM = {i: proj(S, i, p) for i in range(5)}
    X = [[rng.randrange(p) for _ in range(n - 1)] for _ in range(n - 1)]
    X = [r + [-sum(r) % p] for r in X]
    X = X + [[-sum(c) % p for c in zip(*X)]]
    assert all((sum(r) % p == 0 for r in X)) and all((sum(c) % p == 0 for c in zip(*X)))
    c, P1, Ph = left(X, n, p)
    v = sum((x * x for r in X for x in r)) % p * pow(n * n, -1, p) % p
    print('left side ready', flush=True)
    A = averages(X, n, p, fl, S, PM, which)
    nn = pow(n * n, -1, p)
    i2 = pow(2, -1, p)
    G = {t: (A['X'][t] + A['XT'][t]) % p * nn % p * i2 % p for t in fl}
    GX = {t: A['X'][t] * nn % p for t in fl}
    for f, cc in C.items():
        w = weights(cc['target'], n)
        K = cc['K']
        tau = sum((w[k] * Fr(cc['tail'][str(k)]) for k in range(K + 1, n + 1)))
        e = Fr(cc['eps'])
        def L(e, K):
            return (sum((fm(w[k], p) * c[k] for k in range(2, K + 1))) - fm(e + tau, p) * v) % p
        l = L(e, K)
        r = right(cc, G, fl, v, p)
        print(f, 'left', l, 'right', r, 'EQUAL' if l == r else 'DIFFERENT', flush=True)
        good = good and l == r
        Q2 = [list(q) for q in cc['Q']]
        k = rng.randrange(len(Q2))
        Q2[k][3] = str(Fr(Q2[k][3]) + Fr(1, 10 ** 9))
        print('   controls (all must be False): X alone', right(cc, GX, fl, v, p) == l, '| entry', Q2[k][:3],
            '+1e-9', right(cc, G, fl, v, p, Q2) == l, '| eps+1e-9', L(e + Fr(1, 10 ** 9), K) == r,
            '| order 10 included', (l + fm(w[10], p) * c[10]) % p == r, '| vb+1e-9', end=' ')
        c2 = dict(cc)
        c2['vb'] = str(Fr(cc['vb']) + Fr(1, 10 ** 9))
        c2['regions'] = {'vb-v': [[[2], '-1/%d' % (n * n)], [[], c2['vb']]]}
        print(right(c2, G, fl, v, p) == l, flush=True)
    print('BOTH IDENTITIES HOLD AT THIS POINT' if good else 'FAILURE')


if __name__ == '__main__':
    t = time.time()
    main(int(sys.argv[1]) if len(sys.argv) > 1 else None)
    print('time', round(time.time() - t), 's')
