"""Orders 6, 7 and 8, second method: check of an identity at points that decide it.  usage: python points.py <certificate> <processes> <number of points>
Evaluates both sides literally at integer points of W and proves by a rank computation that the points decide the identity.
Points have few distinct rows and columns, so many of the coset representatives give the same matrix; they are counted with weight."""
import sys, time, math, json, random
from fractions import Fraction as F
from collections import Counter
from multiprocessing import Pool
import numpy as np
from numba import njit
import lib as V
def make_points(n, k, seed):
    rng = random.Random(seed); out = []
    while len(out) < k:
        lab = []
        for _ in range(2):
            d = rng.choice((4, 4, 5)); m = [1]*d
            for _ in range(n-d): m[rng.randrange(d-1)] += 1          # last class has one element
            lab.append(m)
        (mr, mc) = lab; x = [[rng.randint(-2, 2) for _ in mc[:-1]] for _ in mr[:-1]]
        x = [r+[-sum(a*b for a, b in zip(r, mc))] for r in x]; x.append([-sum(m*r[j] for m, r in zip(mr, x)) for j in range(len(mc))])
        if max(abs(a) for r in x for a in r) > 6: continue
        lr = [i for i, m in enumerate(mr) for _ in range(m)]; lc = [i for i, m in enumerate(mc) for _ in range(m)]
        X = np.array([[x[i][j] for j in lc] for i in lr], dtype=np.int64)
        assert not X.sum(0).any() and not X.sum(1).any() and X.shape == (n, n); out.append((X, lr, lc))
    return out
def hom(M, X):
    """sum over ALL maps (rows of M -> rows, columns of M -> columns) of the monomial, plus the same for X^T; 1+1 for the empty graph.
    Zero on W if M has a vertex of degree 1, and T_M is a combination of the hom of quotients of M (inclusion-exclusion)."""
    if M == (): return 2
    tot = 0; r = len(M); n = len(X)
    for Y in (X, X.T):
        pr = np.ones((n,)*r, dtype=np.int64)
        for j in range(len(M[0])):
            f = np.ones((n,)*r+(n,), dtype=np.int64)
            for i in range(r):
                if M[i][j]: f = f*(Y**M[i][j]).reshape((1,)*i+(n,)+(1,)*(r-1-i)+(n,))
            pr = pr*f.sum(-1)
        tot += int(pr.sum())
    return tot
@njit(cache=True)
def orbit_sums(Z, mons, start, S):
    for i in range(Z.shape[0]):
        for k in range(len(start)-1):
            s = 0
            for t in range(start[k], start[k+1]): s += Z[i, mons[t, 0]]*Z[i, mons[t, 1]]*Z[i, mons[t, 2]]
            S[i, k] = s
def distinct(reps, lab):
    """coset representatives with equal label sequence give equal matrices: one of them with the number of them"""
    c = Counter(); first = {}
    for p in reps: k = tuple(lab[a] for a in p); c[k] += 1; first.setdefault(k, p)
    ks = list(first); return np.array([first[k] for k in ks]), np.array([c[k] for k in ks], dtype=np.int64)
def geometry(key, n):
    L, lam, mu, cl = key; r, c = V.used(L, n); rb, cb = V.blocks(r, lam, n), V.blocks(c, mu, n)
    orb = [V.orbit(x, rb, cb, n) for x in cl]; mons = np.array([m+(n*n,)*(3-len(m)) for o in orb for m in o])
    return mons, np.cumsum([0]+[len(o) for o in orb]), V.coset_reps(rb, n), V.coset_reps(cb, n)
def avg(key, geo, pt, coefs, n):
    """exact Avg[f^2 Pi(1+X_c)] for all coefficient vectors of one type at one point"""
    X, lr, lc = pt; mons, start, Rr, Cr = geo; tot = [0]*len(coefs)
    for Y, a, b in ((X, lr, lc), (X.T, lc, lr)):
        (R, wr), (C, wc) = distinct(Rr, a), distinct(Cr, b)
        Z = Y[R[:, None, :, None], C[None, :, None, :]].reshape(-1, n*n); Z = np.concatenate([Z, np.ones((len(Z), 1), dtype=np.int64)], axis=1)
        S = np.zeros((len(Z), len(start)-1), dtype=np.int64); orbit_sums(Z, mons, start, S)
        w = np.outer(wr, wc).ravel()
        for c in key[0]: w = w*(1+Z[:, c])
        A = np.array(coefs, dtype=np.int64); assert float(np.abs(S).max())*float(np.abs(A).sum(1).max()) < 2**62
        f = S @ A.T; w = w.astype(object)
        for j in range(len(coefs)): g = f[:, j].astype(object); tot[j] += int((g*g*w).sum())
    q = 2*len(Rr)*len(Cr); return [F(t, q) for t in tot]
_g = {}
def init(path, npts, seed):
    c, n, ty = V.load(path); _g.update(c=c, n=n, ty=ty, geo={k: geometry(k, n) for k in ty}, pts=make_points(n, npts, seed))
def work(p):
    c, n, ty = _g['c'], _g['n'], _g['ty']; val = [None]*len(c['squares'])
    for k, js in ty.items():
        for j, x in zip(js, avg(k, _g['geo'][k], _g['pts'][p], [[t[0] for t in c['squares'][j][4]] for j in js], n)): val[j] = x
    return p, val
if __name__ == '__main__':
    path, np_, npts = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); seed = 20261223; t0 = time.time(); say = lambda *a: print('[%6.1fs]' % (time.time()-t0), *a, flush=True)
    c, n, ty = V.load(path); dm = c['degree']; pts = make_points(n, npts, seed); G = V.graphs(dm); R = V.Red(G); rel = [R(M) for M in V.relation_graphs(n, dm)]
    dim = len(G)-(V.rank_mod(rel) if rel else 0); rk = V.rank_mod([[hom(g, X) for g in G] for X, _, _ in pts])
    say(path, 'n', n, 'target', c['target'], 'squares', len(c['squares']), 'eps', float(F(c['eps'])), '; graphs', len(G), 'dimension <=', dim, ', rank at', npts, 'points:', rk)
    assert rk == dim, 'points do not decide'
    sq = c['squares']; ms = [F(s[0]) for s in sq]; den = math.lcm(*[m.denominator for m in ms]); mi = [int(m*den) for m in ms]; tg = [V.targets(X, n) for X, _, _ in pts]
    val = {}
    with Pool(np_, initializer=init, initargs=(path, npts, seed)) as P:
        for p, v in P.imap_unordered(work, range(npts)):
            val[p] = v
            if len(val) % 20 == 0: say('points done', len(val))
    base = [tg[p][c['target']]-F(c['eps'])*tg[p]['v'] for p in range(npts)]
    de = [base[p]-sum(m*x for m, x in zip(mi, val[p]))/den for p in range(npts)]; bad = sum(1 for x in de if x)
    say('RESULT', c['target'], ': the identity fails at', bad, 'of', npts, 'points:', 'IDENTITY HOLDS' if bad == 0 else 'FAILURE')
    # controls
    say('control: multiplier j times (1+1e-6): smallest number of rejecting points over all j:', min(sum(1 for p in range(npts) if de[p]-ms[j]*val[p][j]/10**6) for j in range(len(sq))))
    say('control: eps times (1+1e-6): rejecting points', sum(1 for p in range(npts) if de[p]-F(c['eps'])*tg[p]['v']/10**6))
    rng = random.Random(8); out = []
    for j in rng.sample([j for j in range(len(sq)) if len(sq[j][4]) <= 200], 6):
        key = next(k for k, js in ty.items() if j in js); a = [t[0] for t in sq[j][4]]; a[rng.randrange(len(a))] += 1; geo = geometry(key, n)
        out.append(sum(1 for p in range(10) if de[p]-ms[j]*(avg(key, geo, pts[p], [a], n)[0]-val[p][j])))
    say('control: one coefficient changed by 1 (6 random choices): rejecting points out of 10:', out); say('DONE')
