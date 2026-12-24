"""Order 8, half at t = 1/2, step 1: exact symbolic expansion of all squares. No evaluation points, no rounding, no primes.
Avg over S8 x S8 of a monomial whose bipartite multigraph M has r row vertices and c column vertices is
   T_M(X) (8-r)!(8-c)!/(8!)^2,   T_M = sum over injective maps rows(M)->8, cols(M)->8 of the product over the edges.
On matrices with zero line sums a vertex of degree 1 can be removed:  T_M = - sum_{i' != i} T(M without i, one more edge i'j).
usage: python order8_symbolic.py <processes>   writes z.pkl  (for every square the exact integer vector (8!)^2 * Avg[f^2 prod(1+X_c)] in the T basis)"""
import sys, time, pickle, itertools, math
from multiprocessing import Pool
import numpy as np
from numba import njit
import order8_orbits as orb
FA = [math.factorial(i) for i in range(9)]
# ---------- graphs: tuple of rows (tuples of multiplicities) ----------
def srt(M):
    """cheap normal form: sort columns, then rows, twice"""
    for _ in range(2):
        M = tuple(sorted(zip(*M))); M = tuple(sorted(zip(*M)))
    return M
_full = {}
def full(M):
    """true canonical form under row and column permutations (NOT transposition); M has all degrees >= 2, so <= 4 x 4"""
    if M not in _full: _full[M] = tuple(zip(*min(tuple(sorted(zip(*p))) for p in itertools.permutations(M))))   # sorted columns for the best row order, turned back
    return _full[M]
_red = {}
def reduce_(M):
    """dict {full canonical graph with degrees >= 2 : integer}, equal to T_M on zero line sum matrices"""
    if M == (): return {(): 1}
    M = srt(M)
    if M in _red: return _red[M]
    r = len(M); c = len(M[0]); rs = [sum(x) for x in M]; cs = [sum(x) for x in zip(*M)]; out = {}
    assert min(rs) > 0 and min(cs) > 0
    if 1 in rs:
        i = rs.index(1); j = M[i].index(1)
        for k in range(r):
            if k != i:
                R = [list(x) for x in M]; R[k][j] += 1; del R[i]
                for g, a in reduce_(tuple(map(tuple, R))).items(): out[g] = out.get(g, 0) - a
    elif 1 in cs:
        j = cs.index(1); i = next(i for i in range(r) if M[i][j])
        for k in range(c):
            if k != j:
                R = [list(x) for x in M]; R[i][k] += 1
                for x in R: del x[j]
                for g, a in reduce_(tuple(map(tuple, R))).items(): out[g] = out.get(g, 0) - a
    else: out = {full(M): 1}
    out = {g: a for g, a in out.items() if a}; _red[M] = out; return out
def avg_vec(M):
    """(8!)^2 * Avg(monomial with graph M), as dict"""
    if M == (): return {(): FA[8] ** 2}
    f = FA[8 - len(M)] * FA[8 - len(M[0])]; return {g: a * f for g, a in reduce_(M).items()}
# ---------- products ----------
@njit(cache=True)
def patkeys(rep, mon, sub, out):
    """name rows and columns of rep*mon*sub by first appearance; key = 1 then 6 bits per cell. cells < 0 are padding"""
    q = 0
    for i in range(mon.shape[0]):
        for s in range(sub.shape[0]):
            R = np.full(8, -1, np.int64); C = np.full(8, -1, np.int64); nr = 0; nc = 0; k = np.int64(1)
            for A in (rep, mon[i], sub[s]):
                for x in A:
                    if x < 0: continue
                    r = x >> 3; c = x & 7
                    if R[r] < 0: R[r] = nr; nr += 1
                    if C[c] < 0: C[c] = nc; nc += 1
                    k = (k << 6) | (R[r] << 3) | C[c]
            out[q] = k; q += 1
@njit(cache=True)
def normal(u, out):
    """rename rows and columns of every pattern (sort columns, then rows, three times); the graph stays isomorphic, fewer names remain"""
    for q in range(len(u)):
        M = np.zeros((8, 8), np.int64); k = u[q]
        while k > 1:
            M[(k >> 3) & 7, k & 7] += 1; k >>= 6
        for _ in range(3):
            v = np.zeros(8, np.int64)
            for c in range(8):
                for r in range(8): v[c] = v[c] * 10 + M[r, c]
            M = M[:, np.argsort(-v)].copy(); v = np.zeros(8, np.int64)
            for r in range(8):
                for c in range(8): v[r] = v[r] * 10 + M[r, c]
            M = M[np.argsort(-v), :].copy()
        k = np.int64(1)
        for r in range(8):
            for c in range(8):
                for _ in range(M[r, c]): k = (k << 6) | (r << 3) | c
        out[q] = k
_kg = {}; _gid = {}; _gl = []
def graph_id(k):
    if k in _kg: return _kg[k]
    x = k; ce = []
    while x > 1: ce.append((x >> 3 & 7, x & 7)); x >>= 6
    M = [[0] * (1 + max(c for _, c in ce)) for _ in range(1 + max(r for r, _ in ce))] if ce else []
    for r, c in ce: M[r][c] += 1
    M = srt(tuple(map(tuple, M))) if ce else ()
    if M not in _gid: _gid[M] = len(_gl); _gl.append(M)
    _kg[k] = _gid[M]; return _gid[M]
def pad(l, w):
    a = np.full((len(l), w), -1, np.int64)
    for i, x in enumerate(l): a[i, :len(x)] = x
    return a
_T = None
def job(ti):
    t0 = time.time(); t = _T[ti]; orbs = t['orbs']; A = t['A']; L = t['L']; K = len(orbs); w = max(len(o[0]) for o in orbs)
    mon = pad([m for o in orbs for m in o], w); oid = np.repeat(np.arange(K), [len(o) for o in orbs])
    sub = pad([s for k in range(len(L) + 1) for s in itertools.combinations(L, k)], max(1, len(L))); ns = len(sub)
    acc = [{} for _ in t['js']]; sym = {}; npat = 0; keys = np.empty(len(mon) * ns, np.int64); ob = np.repeat(oid, ns)
    chk = np.random.default_rng(5).integers(-50, 50, size=(2, K))        # symmetry test of the Gram form
    left = {}; right = {}
    for a in range(K):
        patkeys(np.array(orbs[a][0], np.int64), mon, sub, keys)
        u, inv = np.unique(keys, return_inverse=True); npat += len(u); nk = np.empty(len(u), np.int64); normal(u, nk); u, inv2 = np.unique(nk, return_inverse=True); inv = inv2[inv]; ids = np.array([graph_id(int(x)) for x in u]); g, ginv = np.unique(ids, return_inverse=True)
        cell = ob * len(g) + ginv[inv]; C = np.bincount(cell, minlength=K * len(g)).reshape(K, len(g)).astype(np.int64)
        assert int(C.sum()) == len(keys)
        S = A @ C                                                          # |A| <= 1e5, column sums of C <= 1.3e6 : below 2^63
        la = len(orbs[a])
        for j in range(len(acc)):
            fa = int(A[j, a]) * la
            if fa:
                d = acc[j]
                for q in np.nonzero(S[j])[0]: gg = int(g[q]); d[gg] = d.get(gg, 0) + fa * int(S[j, q])
        X = chk @ C
        for q in range(len(g)):
            gg = int(g[q]); left[gg] = left.get(gg, 0) + int(chk[0, a]) * la * int(X[1, q]); right[gg] = right.get(gg, 0) + int(chk[1, a]) * la * int(X[0, q])
    def toT(d):
        out = {}
        for gg, v in d.items():
            if v:
                for h, a in avg_vec(_gl[gg]).items(): out[h] = out.get(h, 0) + a * v
        return {h: v for h, v in out.items() if v}
    symok = toT(left) == toT(right)
    return ti, [toT(d) for d in acc], npat, len(_gl), symok, time.time() - t0
def init(): 
    global _T; _T = orb.types(orb.load())
if __name__ == '__main__':
    t0 = time.time(); init(); Z = {}
    cost = lambda t: sum(map(len, t['orbs'])) * 2 ** len(t['L']) * len(t['orbs']); od = sorted(range(len(_T)), key=lambda i: -cost(_T[i]))
    with Pool(int(sys.argv[1]), initializer=init) as p:
        for ti, z, a, b, s, dt in p.imap_unordered(job, od, chunksize=1):
            t = _T[ti]
            for j, v in zip(t['js'], z): Z[j] = v
            print('[%6.1f] type' % (time.time() - t0), t['L'], t['lam'], t['mu'], 'squares', len(z), 'patterns', a, 'graphs so far', b, 'Gram form symmetric:', s, '%.1fs' % dt, flush=True)
    pickle.dump(Z, open('z.pkl', 'wb')); print('[%6.1f] saved' % (time.time() - t0), len(Z))
