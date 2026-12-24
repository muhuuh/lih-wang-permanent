"""Library for the orders 6, 7 and 8: graphs, the reduction by zero line sums, the left sides, reading a certificate.
G = (S_n x S_n):Z2, W = n x n matrices with zero line sums, X = nA - 1."""
import itertools, json, random, math
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from numba import njit
P61 = 2**61-1
# ---------------- graphs ----------------
def canon(M):
    """canonical form of a bipartite multigraph (matrix as tuple of rows) under row/column permutations and transposition"""
    best = None
    for T in (M, tuple(zip(*M))):
        for p in itertools.permutations(T):
            k = (len(T), len(T[0]), tuple(sorted(zip(*p))))
            if best is None or k < best: best = k
    return best[2]
def comps(t, k):
    if k == 1: yield (t,); return
    for a in range(t+1):
        for r in comps(t-a, k-1): yield (a,)+r
def parts(t, k, mx, lo=2):
    if k == 0:
        if t == 0: yield ()
        return
    for a in range(min(t, mx), lo-1, -1):
        for r in parts(t-a, k-1, a, lo): yield (a,)+r
def graphs(dmax):
    """all multigraphs with <= dmax edges and all degrees >= 2 (each side then has <= dmax/2 vertices); first the empty one"""
    S = set()
    for d in range(2, dmax+1):
        for r in range(1, d//2+1):
            for c in range(1, d//2+1):
                for deg in parts(d, r, d):
                    for M in itertools.product(*[list(comps(x, c)) for x in deg]):
                        if all(sum(q) >= 2 for q in zip(*M)): S.add(canon(M))
    return [()]+sorted(S, key=lambda M: (sum(map(sum, M)), M))
def rank_mod(A, p=P61):
    A = [[int(x) % p for x in r] for r in A]; rk = 0
    for c in range(len(A[0])):
        piv = next((i for i in range(rk, len(A)) if A[i][c]), None)
        if piv is None: continue
        A[rk], A[piv] = A[piv], A[rk]; inv = pow(A[rk][c], -1, p); A[rk] = [x*inv % p for x in A[rk]]
        for i in range(rk+1, len(A)):
            if A[i][c]: f = A[i][c]; A[i] = [(x-f*y) % p for x, y in zip(A[i], A[rk])]
        rk += 1
    return rk
# ---------------- target ----------------
def perm_poly(X, n):
    st = {0: [1]}
    for i in range(n):
        ns = {}
        for mask, pol in st.items():
            for j in range(n):
                if mask >> j & 1: continue
                x = int(X[i][j]); q = ns.setdefault(mask | 1 << j, [0]*(i+2))
                for k, a in enumerate(pol): q[k] += a; q[k+1] += a*x
        st = ns
    return st[(1 << n)-1]
def targets(X, n):
    p = [F(a, math.factorial(n)) for a in perm_poly(X, n)]; h = F(1, 2)
    return {'chord': (1+sum(p))/2-sum(a*h**k for k, a in enumerate(p)), 'curv': sum(k*(k-1)*a*h**(k-2) for k, a in enumerate(p) if k >= 2),
            'v': F(sum(int(x)**2 for r in X for x in r), n*n)}
# ---------------- certificate geometry ----------------
def used(L, n):
    rows = sorted({c//n for c in L}); cols = sorted({c % n for c in L})
    assert rows == list(range(len(rows))) and cols == list(range(len(cols))); return len(rows), len(cols)
def blocks(r, lam, n):
    out = [[i] for i in range(r)]; s = r
    for l in lam: assert l > 0; out.append(list(range(s, s+l))); s += l
    assert s == n; return out
def images(items, bl):
    where = {x: k for k, b in enumerate(bl) for x in b}; res = []
    def rec(i, cur):
        if i == len(items): res.append(dict(zip(items, cur))); return
        for y in bl[where[items[i]]]:
            if y not in cur: rec(i+1, cur+[y])
    rec(0, []); return res
def orbit(cells, rb, cb, n):
    R = images(sorted({c//n for c in cells}), rb); C = images(sorted({c % n for c in cells}), cb)
    return sorted({tuple(sorted(r[c//n]*n+q[c % n] for c in cells)) for r in R for q in C})
def coset_reps(bl, n):
    """one permutation from every left coset of the Young subgroup: increasing on every block"""
    out = []
    def rec(b, left, cur):
        if b == len(bl): out.append(tuple(cur)); return
        for s in itertools.combinations(left, len(bl[b])): rec(b+1, [x for x in left if x not in s], cur+list(s))
    rec(0, list(range(n)), []); return out
def load(path):
    c = json.load(open(path)); n = c['order']; assert F(c['eps']) > 0
    ty = {}
    for j, (m, L, lam, mu, terms) in enumerate(c['squares']):
        assert F(m) > 0 and all(isinstance(t[0], int) for t in terms) and 2*max(len(t)-1 for t in terms)+len(L) <= c['degree']
        assert all(0 <= x < n*n for t in terms for x in t[1:]) and all(0 <= x < n*n for x in L)
        ty.setdefault((tuple(L), tuple(lam), tuple(mu), tuple(tuple(t[1:]) for t in terms)), []).append(j)
    return c, n, ty
# ---------------- reduction to graphs with all degrees >= 2 (T-functions: sums over injective maps) ----------------
class Red:
    def __init__(self, G): self.G = G; self.ix = {g: i for i, g in enumerate(G)}; self.memo = {}
    def __call__(self, M):
        M = tuple(sorted(M)); M = tuple(zip(*sorted(zip(*M))))
        if M in self.memo: return self.memo[M]
        rs = [sum(r) for r in M]; cs = [sum(c) for c in zip(*M)]; v = np.zeros(len(self.G), dtype=np.int64); assert min(rs) and min(cs)
        if min(rs) >= 2 and min(cs) >= 2: v[self.ix[canon(M)]] = 1
        else:
            T = M if min(rs) == 1 else tuple(zip(*M))
            i = next(i for i, r in enumerate(T) if sum(r) == 1); c = T[i].index(1); rest = T[:i]+T[i+1:]
            for j in range(len(rest)): v = v-self(rest[:j]+(rest[j][:c]+(rest[j][c]+1,)+rest[j][c+1:],)+rest[j+1:])
            assert np.abs(v).max() < 2**40
        self.memo[M] = v; return v
def relation_graphs(n, dmax):
    """graphs with n+1 row vertices, <= dmax edges, column degrees >= 2; for dmax = n+1 all row degrees are 1.
    T = 0 for them because there is no injective map of n+1 vertices into n rows."""
    assert dmax <= n+1
    if dmax < n+1: return []
    return [tuple(tuple(int(k == j) for k in range(len(p))) for j, a in enumerate(p) for _ in range(a)) for k in range(1, (n+1)//2+1) for p in parts(n+1, k, n+1)]
