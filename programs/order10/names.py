"""Order 10: the name (a 64 bit number) of a bipartite multigraph with at most 10 edges, and the proof by counting that different graphs get different names (Lemma N).
The name is built from sums over edges and vertices only, so isomorphic graphs (rows to rows, columns to columns) have equal names.
usage: python names.py      For e = 0..9 one edge is added in all ways to one representative of every graph with e edges. The number of different names
found with e + 1 edges is compared with the number of isomorphism classes, computed separately by Burnside's formula. Equality for every e proves the lemma."""
import numpy as np, numba as nb, math
from fractions import Fraction as F
O = 16
@nb.njit(cache=True)
def mix(x):
    x = np.uint64(x); x ^= x >> np.uint64(30); x *= np.uint64(0xbf58476d1ce4e5b9); x ^= x >> np.uint64(27); x *= np.uint64(0x94d049bb133111eb); x ^= x >> np.uint64(31); return x
@nb.njit(cache=True)
def nm(er, ec, ne, mu, H, H2, comp, rb):
    """er in 0..15, ec in 16..31; work arrays mu(ne), H, H2, comp, rb of length 32"""
    for e in range(ne):
        z = 0
        for f in range(ne): z += (er[f] == er[e]) and (ec[f] == ec[e])
        mu[e] = np.uint64(z * 1000003)
    for f in range(16): rb[f] = 0
    for e in range(ne): rb[er[e]] |= 1 << (ec[e] - O)
    for e in range(ne):                         # number of 4-cycles through the edge
        z = 0; bit = 1 << (ec[e] - O)
        for f in range(16):
            if f != er[e] and rb[f] & bit:
                x = rb[f] & rb[er[e]] & ~bit
                while x: z += 1; x &= x - 1
        mu[e] += np.uint64(z * 7919)
    for e in range(ne): comp[er[e]] = er[e]; comp[ec[e]] = ec[e]; H2[er[e]] = np.uint64(0); H2[ec[e]] = np.uint64(0)
    ch = True
    while ch:
        ch = False
        for e in range(ne):
            a, b = comp[er[e]], comp[ec[e]]
            if a < b: comp[ec[e]] = a; ch = True
            elif b < a: comp[er[e]] = b; ch = True
    for e in range(ne): H2[comp[er[e]]] += np.uint64(1)
    for e in range(ne): H[er[e]] = mix(H2[comp[er[e]]] * np.uint64(64) + np.uint64(1)); H[ec[e]] = mix(H2[comp[ec[e]]] * np.uint64(64) + np.uint64(2))
    for rd in range(6):
        for e in range(ne): H2[er[e]] = mix(H[er[e]] + np.uint64(77)); H2[ec[e]] = mix(H[ec[e]] + np.uint64(77))
        for e in range(ne): H2[er[e]] += mix(H[ec[e]] * np.uint64(3) + mu[e]); H2[ec[e]] += mix(H[er[e]] * np.uint64(3) + mu[e])
        for e in range(ne): H[er[e]] = H2[er[e]]; H[ec[e]] = H2[ec[e]]
    h = np.uint64(0)
    for e in range(ne): h += mix(H[er[e]] ^ (H[ec[e]] * np.uint64(9)))
    return h
@nb.njit(cache=True)
def _row(out, u, X, Y, EA, EB, EM, m, k, p, q, pp, qq):
    na = EA.shape[0]; nbb = EB.shape[0]; ne = na + nbb + EM.shape[0]; er = np.empty(ne, np.int64); ec = np.empty(ne, np.int64); mr = np.empty(pp + m, np.int64); mc = np.empty(qq + k, np.int64)
    mu = np.empty(ne, np.uint64); H = np.empty(32, np.uint64); H2 = np.empty(32, np.uint64); comp = np.empty(32, np.int64); rb = np.zeros(32, np.int64)
    for f in range(m): mr[f] = f
    for f in range(pp): mr[m + f] = -1
    nr = p + m
    for e in range(p):
        if X[u, e] >= 0: mr[m + X[u, e]] = m + e
    for f in range(pp):
        if mr[m + f] < 0: mr[m + f] = nr; nr += 1
    for w in range(Y.shape[0]):
        for f in range(k): mc[f] = f
        for f in range(qq): mc[k + f] = -1
        nc = q + k
        for e in range(q):
            if Y[w, e] >= 0: mc[k + Y[w, e]] = k + e
        for f in range(qq):
            if mc[k + f] < 0: mc[k + f] = nc; nc += 1
        for e in range(na): er[e] = EA[e, 0]; ec[e] = O + EA[e, 1]
        for e in range(nbb): er[na + e] = mr[EB[e, 0]]; ec[na + e] = O + mc[EB[e, 1]]
        for e in range(EM.shape[0]): er[na + nbb + e] = EM[e, 0]; ec[na + nbb + e] = O + EM[e, 1]
        out[u, w] = nm(er, ec, ne, mu, H, H2, comp, rb)
@nb.njit(cache=True, parallel=True)
def hashes(X, Y, EA, EB, EM, m, k, p, q, pp, qq):
    out = np.empty((X.shape[0], Y.shape[0]), np.uint64)
    if X.shape[0] * Y.shape[0] < 600:
        for u in range(X.shape[0]): _row(out, u, X, Y, EA, EB, EM, m, k, p, q, pp, qq)
    else:
        for u in nb.prange(X.shape[0]): _row(out, u, X, Y, EA, EB, EM, m, k, p, q, pp, qq)
    return out
@nb.njit(cache=True)
def grow(R, e):
    """R: (count, 2, e) edges of representatives, rows and columns numbered 0.. without gaps; all one-edge extensions: names and codes"""
    N = R.shape[0]; out = np.empty(N * (e + 1) * (e + 1), np.uint64); code = np.empty((len(out), 3), np.int64); t = 0; ne = e + 1
    er = np.empty(ne, np.int64); ec = np.empty(ne, np.int64); mu = np.empty(ne, np.uint64); H = np.empty(32, np.uint64); H2 = np.empty(32, np.uint64); comp = np.empty(32, np.int64); rb = np.zeros(32, np.int64)
    for s in range(N):
        a = 0; b = 0
        for z in range(e): er[z] = R[s, 0, z]; ec[z] = O + R[s, 1, z]; a = max(a, R[s, 0, z] + 1); b = max(b, R[s, 1, z] + 1)
        for x in range(a + 1):
            for y in range(b + 1): er[e] = x; ec[e] = O + y; out[t] = nm(er, ec, ne, mu, H, H2, comp, rb); code[t, 0] = s; code[t, 1] = x; code[t, 2] = y; t += 1
    return out[:t], code[:t]
def parts(n, m=None):
    m = n if m is None else m
    if n == 0: yield (); return
    for a in range(min(n, m), 0, -1):
        for r in parts(n - a, a): yield (a,) + r
def zz(p): return math.prod(x ** p.count(x) * math.factorial(p.count(x)) for x in set(p))
def burnside(e):
    """matrices e x e, entries >= 0, sum e, up to row and column permutations (zero lines allowed = graphs with e edges without isolated points)"""
    t = F(0); P = list(parts(e))
    for p in P:
        for q in P:
            f = [1] + [0] * e
            for a in p:
                for b in q:
                    l = math.lcm(a, b)
                    for _ in range(math.gcd(a, b)):
                        for i in range(l, e + 1): f[i] += f[i - l]
            t += F(f[e], zz(p) * zz(q))
    assert t.denominator == 1; return int(t)
def prove(E=10, log=print):
    R = np.zeros((1, 2, 0), np.int64); allh = set(); tot = 0; reps = {}
    for e in range(E):
        h, c = grow(R, e); u, f = np.unique(h, return_index=True); N = burnside(e + 1); assert len(u) == N, (e + 1, len(u), N)
        R = np.concatenate([R[c[f, 0]], c[f, 1:][:, :, None]], 2); tot += N; allh |= set(u.tolist()); assert len(allh) == tot; reps[e + 1] = (u, R); log(f'edges {e+1}: one-edge extensions {len(h)}, different names {len(u)}, isomorphism classes by Burnside {N}: EQUAL', flush=True)
    log('all levels together: different names', len(allh), 'classes', tot); return reps
if __name__ == '__main__':
    prove(); print('LEMMA N HOLDS')
