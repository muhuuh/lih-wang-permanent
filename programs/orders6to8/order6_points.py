#!/usr/bin/env python3
"""Exact check of the two order-6 certificates by evaluation at a proved determining set of points.
Written from scratch; reads only the two certificate JSON files.
Method: both sides are polynomials of degree <= 7 on W = {6x6, zero line sums}, invariant under
G = (S6 x S6) : Z2.  That space is spanned by the averages h_M, M = bipartite multigraph with <= 7 edges
and all degrees >= 2 (Lemma 2 in the text on the orders 6 to 8).  If the matrix (h_M(X_p)) has rank D = number of such M,
then two such polynomials that agree at the points X_p are equal on W."""
import json, sys, itertools, time, random
from fractions import Fraction as F
from math import factorial
import numpy as np
N = 6
BASE = __file__.replace('\\', '/').rsplit('/', 1)[0] + '/certificates'
NPTS = 100
t0 = time.time()
def log(*a): print('[%6.1fs]' % (time.time()-t0), *a, flush=True)

# ---------- points: integer 6x6 matrices with zero line sums ----------
def make_points(k, seed):
    rng = random.Random(seed); out = []
    while len(out) < k:
        X = [[0]*N for _ in range(N)]
        for _ in range(rng.randint(2, 14)):
            i, j = rng.sample(range(N), 2); a, b = rng.sample(range(N), 2)
            X[i][a] += 1; X[j][b] += 1; X[i][b] -= 1; X[j][a] -= 1
        if max(abs(x) for r in X for x in r) <= 4 and any(x for r in X for x in r):
            assert all(sum(r) == 0 for r in X) and all(sum(c) == 0 for c in zip(*X))
            out.append(np.array(X, dtype=np.int64))
    return out

# ---------- spanning set: multigraphs with min degree >= 2, <= dmax edges ----------
def compositions(total, parts):
    if parts == 0:
        if total == 0: yield ()
        return
    for a in range(total+1):
        for r in compositions(total-a, parts-1): yield (a,)+r
def canon(M):
    r, c = len(M), len(M[0]); best = None
    for T in (M, tuple(zip(*M))):
        rr, cc = len(T), len(T[0])
        for p in itertools.permutations(range(rr)):
            for q in itertools.permutations(range(cc)):
                k = (rr, cc, tuple(tuple(T[i][j] for j in q) for i in p))
                if best is None or k < best: best = k
    return best
def multigraphs(dmax):
    S = set()
    for d in range(2, dmax+1):
        for r in range(1, d//2+1):
            for c in range(1, d//2+1):
                for v in compositions(d, r*c):
                    M = tuple(tuple(v[i*c:(i+1)*c]) for i in range(r))
                    if all(sum(x) >= 2 for x in M) and all(sum(x) >= 2 for x in zip(*M)): S.add(canon(M))
    return sorted(S)
PERM = {k: np.array(list(itertools.permutations(range(N), k)), dtype=np.int64) for k in range(1, 7)}
def h_sum(M, X):
    """sum over injective row maps, injective column maps and over X, X^T of prod X^M  (an exact integer)"""
    r, c, m = M; tot = 0
    for Y in (X, X.T):
        R, C = PERM[r], PERM[c]
        P = np.ones((len(R), len(C)), dtype=np.int64)
        for i in range(r):
            for j in range(c):
                for _ in range(m[i][j]): P = P*Y[R[:, i]][:, C[:, j]]
        tot += int(P.sum())          # |entry| <= 4^7, at most 14400 terms: no overflow
    return tot
RED = {}
def reduce_graph(M):
    """exact integer vector (dict canonical graph -> coefficient) with T_M = sum coeff*T_graph on W, where T_M is the
    sum over injective maps (and over X, X^T).  Rule (Lemma 1): a row vertex r of degree 1 joined to column c gives
    T_M = - sum over the other row vertices r2 of T(M with r deleted and one more edge r2-c); same for columns."""
    k = canon(M)
    if k in RED: return RED[k]
    T = [list(r) for r in k[2]]
    if min(sum(r) for r in T) >= 2 and min(sum(c) for c in zip(*T)) >= 2: RED[k] = {k: 1}; return RED[k]
    if min(sum(r) for r in T) >= 2: T = [list(c) for c in zip(*T)]
    i = next(i for i, r in enumerate(T) if sum(r) == 1); c = T[i].index(1); rest = T[:i]+T[i+1:]; out = {}
    for j in range(len(rest)):               # empty when rest is empty: then T_M = 0
        R2 = [list(r) for r in rest]; R2[j][c] += 1
        for g, a in reduce_graph(tuple(map(tuple, R2))).items(): out[g] = out.get(g, 0)-a
    RED[k] = {g: a for g, a in out.items() if a}; return RED[k]
def small_n_relations(dmax):
    """graphs with 7 row vertices of degree 1: there is no injective map into 6 rows, so T_M = 0; reducing gives relations"""
    rel = []
    for parts in [(7,), (5, 2), (4, 3), (3, 2, 2)]:
        rows = [tuple(int(k == j) for k in range(len(parts))) for j, p in enumerate(parts) for _ in range(p)]
        rel.append(reduce_graph7(rows))
    return rel
def reduce_graph7(rows):
    """first step by hand for the 7-row graph (canon over 7! row orders is not needed)"""
    c = rows[-1].index(1); rest = rows[:-1]; out = {}
    for j in range(len(rest)):
        R2 = [list(r) for r in rest]; R2[j][c] += 1
        for g, a in reduce_graph(tuple(map(tuple, R2))).items(): out[g] = out.get(g, 0)-a
    return {g: a for g, a in out.items() if a}
def rank_mod(A, p):
    A = [[x % p for x in r] for r in A]; rk = 0
    for c in range(len(A[0])):
        piv = next((i for i in range(rk, len(A)) if A[i][c]), None)
        if piv is None: continue
        A[rk], A[piv] = A[piv], A[rk]; inv = pow(A[rk][c], -1, p)
        A[rk] = [x*inv % p for x in A[rk]]
        for i in range(len(A)):
            if i != rk and A[i][c]:
                f = A[i][c]; A[i] = [(x-f*y) % p for x, y in zip(A[i], A[rk])]
        rk += 1
    return rk

# ---------- target side: P(t) = per(1 + tX)/6! as an exact polynomial ----------
def perm_poly(X):
    """coefficients of per(1+tX) in t, by dynamic programming over column subsets"""
    st = {0: [1]}
    for i in range(N):
        ns = {}
        for mask, pol in st.items():
            for j in range(N):
                if mask >> j & 1: continue
                x = int(X[i][j]); q = ns.setdefault(mask | 1 << j, [0]*(i+2))
                for k, a in enumerate(pol): q[k] += a; q[k+1] += a*x
        st = ns
    return st[(1 << N)-1]
def ev(pol, t): return sum(F(a)*F(t)**k for k, a in enumerate(pol))
def targets(X):
    p = [F(a, factorial(N)) for a in perm_poly(X)]
    P1, Ph = ev(p, 1), ev(p, F(1, 2))
    P2 = sum(k*(k-1)*a*F(1, 2)**(k-2) for k, a in enumerate(p) if k >= 2)
    v = F(int((np.array(X)**2).sum()), N*N)
    return {'chord': (1+P1)/2-Ph, 'curv': P2, 'v': v}

# ---------- certificate side ----------
def used(L): 
    rows = sorted({c//N for c in L}); cols = sorted({c % N for c in L})
    assert rows == list(range(len(rows))) and cols == list(range(len(cols)))
    return len(rows), len(cols)
def blocks(r, lam):
    out = [[i] for i in range(r)]; s = r
    for l in lam: out.append(list(range(s, s+l))); s += l
    assert s == N; return out
def coset_reps(bl):
    """permutations s of 0..5 increasing on every block: one from every left coset of the Young subgroup"""
    return [p for p in itertools.permutations(range(N)) if all(p[b[i]] < p[b[i+1]] for b in bl for i in range(len(b)-1))]
def images(items, bl):
    """all images of the tuple of distinct rows (or columns) under the Young subgroup"""
    where = {x: k for k, b in enumerate(bl) for x in b}
    def rec(i, cur):
        if i == len(items): yield dict(zip(items, cur)); return
        for y in bl[where[items[i]]]:
            if y not in cur: yield from rec(i+1, cur+[y])
    return list(rec(0, []))
def orbit(cells, rb, cb):
    R = images(sorted({c//N for c in cells}), rb); C = images(sorted({c % N for c in cells}), cb)
    return sorted({tuple(sorted(r[c//N]*N+q[c % N] for c in cells)) for r in R for q in C})
GEOM = {}
def geometry(L, lam, mu, cells_list):
    """monomial table of the orbit sums (cell number 36 stands for the constant factor 1)"""
    key = (L, lam, mu, cells_list)
    if key not in GEOM:
        r, c = used(L); rb, cb = blocks(r, lam), blocks(c, mu); mons = []; start = []
        for cells in cells_list:
            assert len(cells) <= 3; start.append(len(mons)); mons += [m+(36,)*(3-len(m)) for m in orbit(cells, rb, cb)]
        GEOM[key] = (np.array(mons), np.array(start), np.array(coset_reps(rb)), np.array(coset_reps(cb)))
    return GEOM[key]
CACHE = {}
def orbit_sums(key, X, pid):
    k = (key, pid)
    if k not in CACHE:
        mons, start, R, C = GEOM[key]; S = []; W = []
        for Y in (X, X.T):
            Z = Y[R[:, None, :, None], C[None, :, None, :]].reshape(-1, 36)
            Z = np.concatenate([Z, np.ones((len(Z), 1), dtype=np.int64)], axis=1)
            S.append(np.add.reduceat(Z[:, mons[:, 0]]*Z[:, mons[:, 1]]*Z[:, mons[:, 2]], start, axis=1))
            w = np.ones(len(Z), dtype=np.int64)
            for c in key[0]: w = w*(1+Z[:, c])
            W.append(w)
        CACHE.clear(); CACHE[k] = (np.concatenate(S), np.concatenate(W))
    return CACHE[k]
def avg_square(sq, X, pid):
    """exact value of Avg[f(X)^2 prod_L (1+X_c)]"""
    m, L, lam, mu, terms = sq
    key = (tuple(L), tuple(lam), tuple(mu), tuple(tuple(t[1:]) for t in terms)); geometry(*key)
    S, W = orbit_sums(key, X, pid); a = [int(t[0]) for t in terms]
    assert sum(abs(x) for x in a)*int(np.abs(S).max()) < 2**62
    f = S @ np.array(a, dtype=np.int64)
    # exact sum f^2 W with Python integers
    return F(sum(x*x*w for x, w in zip(f.tolist(), W.tolist())), len(W))
def side_values(cert, pts):
    order = sorted(range(len(cert['squares'])), key=lambda j: json.dumps(cert['squares'][j][1:4])+json.dumps([t[1:] for t in cert['squares'][j][4]]))
    val = [[None]*len(pts) for _ in cert['squares']]
    for p, X in enumerate(pts):
        for j in order: val[j][p] = avg_square(cert['squares'][j], X, p)
        if p % 20 == 19: log('  points done:', p+1)
    return val
def defects(cert, val, tg, eps=None, ms=None):
    eps = F(cert['eps']) if eps is None else eps
    ms = [F(s[0]) for s in cert['squares']] if ms is None else ms
    return [tg[p][cert['target']]-eps*tg[p]['v']-sum(m*val[j][p] for j, m in enumerate(ms)) for p in range(len(tg))]

if __name__ == '__main__':
    pts = make_points(NPTS, 20261222)
    G = [(1, 1, ((0,),))] + multigraphs(7)      # first entry = the empty graph (constant 1)
    D = len(G); log('spanning set: D =', D, 'by edges', {d: sum(1 for g in G if sum(map(sum, g[2])) == d) for d in range(8)})
    H = [[h_sum(g, X) for g in G] for X in pts]
    rk = rank_mod(H, 2**61-1); log('rank of the', NPTS, 'x', D, 'evaluation matrix:', rk); 
    rel = small_n_relations(7); Rm = [[r.get(g, 0) for g in G] for r in rel]
    assert all(sum(r.values()) is not None and set(r) <= set(G) for r in rel)
    rr = rank_mod(Rm, 2**61-1); log('proved relations for n = 6 (7 rows of degree 1):', len(rel), 'rank', rr)
    assert all(sum(a*b for a, b in zip(r, h)) == 0 for r in Rm for h in H); log('  they vanish at all points (consistency check)')
    assert rk == D-rr, 'points do not determine the identity'
    log('dimension of the space of invariants = %d = rank: the points determine the identity' % rk)
    tg = [targets(X) for X in pts]
    ok = True
    for name in ('chord', 'curv'):
        cert = json.load(open('%s/order6_%s.json' % (BASE, dict(chord='half', curv='curvature')[name])))
        assert cert['order'] == N and cert['target'] == name
        assert F(cert['eps']) > 0 and all(F(s[0]) > 0 for s in cert['squares'])
        for s in cert['squares']: assert all(2*(len(t)-1)+len(s[1]) <= 7 for t in s[4])
        log(name, 'eps =', float(F(cert['eps'])), 'squares', len(cert['squares']), 'all multipliers > 0, degrees <= 7')
        val = side_values(cert, pts); de = defects(cert, val, tg)
        bad = sum(1 for x in de if x != 0); log(name, 'points where the identity fails:', bad, 'of', NPTS); ok &= bad == 0
        # controls
        ms = [F(s[0]) for s in cert['squares']]; res = []
        for j in range(len(ms)):
            q = list(ms); q[j] = ms[j]*(1+F(1, 10**6)); res.append(sum(1 for x in defects(cert, val, tg, ms=q) if x != 0))
        log(name, 'control: multiplier j times (1+1e-6), number of failing points, minimum over all j:', min(res))
        log(name, 'control: eps times (1+1e-6), failing points:', sum(1 for x in defects(cert, val, tg, eps=F(cert['eps'])*(1+F(1, 10**6))) if x != 0))
        rng = random.Random(5); res = []
        for j in rng.sample(range(len(ms)), 12):
            sq = json.loads(json.dumps(cert['squares'][j])); i = rng.randrange(len(sq[4])); sq[4][i][0] += 1
            v2 = list(val); v2[j] = [avg_square(sq, X, ('c', p)) for p, X in enumerate(pts[:D+5])] + val[j][D+5:]
            res.append(sum(1 for x in defects(cert, v2, tg)[:D+5] if x != 0))
        log(name, 'control: one coefficient a changed by 1 (12 random choices), failing points of', D+5, ':', res)
    log('RESULT:', 'BOTH IDENTITIES HOLD' if ok else 'FAILURE')
