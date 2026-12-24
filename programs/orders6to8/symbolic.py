"""Orders 6, 7 and 8, exact check of an identity without evaluation points.  usage: python symbolic.py <certificate> <number of processes>
For every square j the vector z_j with  Avg[f_j^2 Pi(1+X_c)] = sum_g z_j[g] T_g / (n!)^2  is computed in integers
(T_g = mean over X, X^T of the sum over injective maps), then target - eps v - sum m_j z_j is compared with the relations."""
import sys, time, math, json
from fractions import Fraction as F
from itertools import combinations
from multiprocessing import Pool
import numpy as np, scipy.sparse as sp
from numba import njit
import lib as V
@njit(cache=True)
def keys(rep, lr, mon, lm, sub, ls, n, out):
    """pattern of rep * mon * sub with rows and columns renamed by first appearance, packed into 6 bits per cell"""
    for i in range(mon.shape[0]):
        for s in range(sub.shape[0]):
            R = np.full(n, -1); C = np.full(n, -1); nr = 0; nc = 0; k = np.uint64(1)
            for part in range(3):
                L = lr if part == 0 else (lm[i] if part == 1 else ls[s])
                for t in range(L):
                    x = rep[t] if part == 0 else (mon[i, t] if part == 1 else sub[s, t])
                    r = x//n; c = x % n
                    if R[r] < 0: R[r] = nr; nr += 1
                    if C[c] < 0: C[c] = nc; nc += 1
                    k = (k << np.uint64(6)) | np.uint64(R[r]*8+C[c])
            out[i, s] = k
def pad(lst, w):
    a = np.zeros((len(lst), w), dtype=np.int64)
    for i, x in enumerate(lst): a[i, :len(x)] = x
    return a, np.array([len(x) for x in lst], dtype=np.int64)
class Pat:
    """pattern key -> row of the integer table  (n-r)!(n-c)! * reduced vector"""
    def __init__(self, n, R): self.n = n; self.R = R; self.d = {}; self.nf = {}; self.rows = []
    def get(self, k):
        k = int(k)
        if k in self.d: return self.d[k]
        cells = []; x = k
        while x > 1: cells.append(((x >> 3) & 7, x & 7)); x >>= 6
        if not cells: M = ()
        else:
            M = [[0]*(1+max(c for _, c in cells)) for _ in range(1+max(r for r, _ in cells))]
            for r, c in cells: M[r][c] += 1
            M = tuple(sorted(map(tuple, M))); M = tuple(zip(*sorted(zip(*M))))
        if M not in self.nf:
            if M == (): v = np.zeros(len(self.R.G), dtype=np.int64); v[0] = math.factorial(self.n)**2
            else: v = self.R(M)*(math.factorial(self.n-len(M))*math.factorial(self.n-len(M[0])))
            self.nf[M] = len(self.rows); self.rows.append(v)
        self.d[k] = self.nf[M]; return self.d[k]
def run_type(job):
    path, key, coefs, dmax = job; t0 = time.time(); L, lam, mu, cl = key; n = json.load(open(path))['order']
    G = V.graphs(dmax); pat = Pat(n, V.Red(G)); r, c = V.used(L, n); rb, cb = V.blocks(r, lam, n), V.blocks(c, mu, n)
    orb = [V.orbit(x, rb, cb, n) for x in cl]; order = sorted(range(len(cl)), key=lambda i: -len(orb[i]))
    orb = [orb[i] for i in order]; A = np.array([[a[i] for i in order] for a in coefs], dtype=np.int64)
    start = np.cumsum([0]+[len(o) for o in orb]); mon, lm = pad([m for o in orb for m in o], 3); oid = np.repeat(np.arange(len(orb)), [len(o) for o in orb])
    sub, ls = pad([s for k in range(len(L)+1) for s in combinations(L, k)], max(1, len(L)))
    z = [[0]*len(G) for _ in coefs]; D = len(G)
    for k in range(len(orb)):
        s = start[k]; out = np.empty((len(mon)-s, len(sub)), dtype=np.uint64); rep = np.zeros(3, dtype=np.int64); rep[:len(orb[k][0])] = orb[k][0]
        keys(rep, len(orb[k][0]), mon[s:], lm[s:], sub, ls, n, out)
        u, inv = np.unique(out.ravel(), return_inverse=True); ids = np.array([pat.get(x) for x in u]); uid, uinv = np.unique(ids, return_inverse=True)
        tab = np.array([pat.rows[i] for i in uid]); lidx = np.repeat(oid[s:]-k, len(sub)); nl = len(orb)-k
        C = sp.csr_matrix((np.ones(out.size, dtype=np.int64), (lidx, uinv[inv.ravel()])), shape=(nl, len(uid)))
        assert float(np.abs(tab).max())*out.size < 2**62
        K = np.asarray(C @ tab); K[1:] *= 2; hi, lo = K >> 24, K & (2**24-1)     # K[l] = weight * sum over orbit l and subsets
        assert float(np.abs(hi).max())*1e5*nl < 2**62 and 2**24*1e5*nl < 2**62 and np.abs(A).max() <= 10**5
        H, Lo = A[:, k:] @ hi, A[:, k:] @ lo; w = len(orb[k])
        for j in range(len(coefs)):
            f = int(A[j, k])*w
            if f: z[j] = [x+f*((int(h) << 24)+int(q)) for x, h, q in zip(z[j], H[j], Lo[j])]
    return key, z, len(pat.d), len(pat.nf), time.time()-t0
def target_vector(name, n, G, R):
    ix = {(): 0}; e = [[F(0)]*len(G) for _ in range(n+1)]; e[0][0] = F(1)
    for k in range(1, n+1):            # P(t) = sum_k t^k (n-k)!/(n! k!) T(k disjoint edges)
        for i, a in enumerate(R(tuple(tuple(int(i == j) for j in range(k)) for i in range(k)))): e[k][i] = F(int(a)*math.factorial(n-k), math.factorial(n)*math.factorial(k))
    w = [(F(1, 2)-F(1, 2**k) if k else F(0)) if name == 'chord' else (F(k*(k-1), 2**(k-2)) if k >= 2 else F(0)) for k in range(n+1)]
    return [sum(w[k]*e[k][i] for k in range(n+1)) for i in range(len(G))]
def outside_span(vec, rel):
    """number of nonzero coordinates of vec after exact elimination with the relations"""
    A = [[F(int(x)) for x in r] for r in rel]; v = list(vec)
    for i in range(len(A)):
        c = next(c for c in range(len(v)) if A[i][c]); A[i] = [x/A[i][c] for x in A[i]]
        for k in range(len(A)):
            if k != i and A[k][c]: f = A[k][c]; A[k] = [x-f*y for x, y in zip(A[k], A[i])]
        v = [x-v[c]*y if y else x for x, y in zip(v, A[i])]
    return sum(1 for x in v if x)
if __name__ == '__main__':
    path, np_ = sys.argv[1], int(sys.argv[2]); t0 = time.time()
    c, n, ty = V.load(path); dm = c['degree']; G = V.graphs(dm); R = V.Red(G); rel = [R(M) for M in V.relation_graphs(n, dm)]
    if rel: assert V.rank_mod(rel) == len(rel)
    sq = c['squares']; jobs = [(path, k, [[t[0] for t in sq[j][4]] for j in js], dm) for k, js in ty.items()]
    jobs.sort(key=lambda J: -len(J[1][3])**2*2**len(J[1][0])); Z = {}
    print(path, 'n', n, 'target', c['target'], 'squares', len(sq), 'types', len(ty), 'eps', float(F(c['eps'])), 'graphs', len(G), 'relations', len(rel), flush=True)
    with Pool(np_) as p:
        for key, z, a, b, dt in p.imap_unordered(run_type, jobs, chunksize=1):
            for j, v in zip(ty[key], z): Z[j] = v
            print('[%6.1fs] type %s %s %s %d terms %d squares: patterns %d, normal forms %d, %.1fs' % (time.time()-t0, *key[:3], len(key[3]), len(z), a, b, dt), flush=True)
    q = math.factorial(n)**2; ms = [F(s[0]) for s in sq]; den = math.lcm(*[m.denominator for m in ms]); mi = [int(m*den) for m in ms]
    tot = [F(sum(m*Z[j][i] for j, m in enumerate(mi)), den*q) for i in range(len(G))]; tg = target_vector(c['target'], n, G, R); vi = G.index(((2,),))
    d = [x-y for x, y in zip(tg, tot)]; d[vi] -= F(c['eps'])/n**2
    res = outside_span(d, rel)
    print('[%6.1fs] RESULT %s: coordinates of (target - eps v - sum of squares): %d nonzero before the relations, %d after' % (time.time()-t0, c['target'], sum(1 for x in d if x), res), 'IDENTITY HOLDS' if res == 0 else 'FAILURE', flush=True)
    # controls
    e = F(1, 10**6); bad = 0
    for j in range(len(sq)):
        bad += outside_span([x-e*ms[j]*F(Z[j][i], q) for i, x in enumerate(d)], rel) > 0
    print('control: multiplier j times (1+1e-6), rejected for', bad, 'of', len(sq), 'choices of j', flush=True)
    d2 = list(d); d2[vi] -= e*F(c['eps'])/n**2; print('control: eps times (1+1e-6): nonzero coordinates', outside_span(d2, rel), flush=True)
    import random; rng = random.Random(3); small = [j for j in range(len(sq)) if len(sq[j][4]) <= 130]; out = []
    for j in rng.sample(small, 8):
        key = next(k for k, js in ty.items() if j in js); a = [t[0] for t in sq[j][4]]; i = rng.randrange(len(a)); a[i] += 1 if a[i] < 10**5 else -1
        z = run_type((path, key, [a], dm))[1][0]; out.append(outside_span([x-ms[j]*F(z[g]-Z[j][g], q) for g, x in enumerate(d)], rel))
    print('control: one coefficient changed by 1 (8 random choices): nonzero coordinates', out, flush=True); print('[%6.1fs] DONE' % (time.time()-t0))
