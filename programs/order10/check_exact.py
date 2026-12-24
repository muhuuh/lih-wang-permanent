"""Order 10, first program: the coefficients of all five identities, in integers and fractions.
usage: python check_exact.py [half_a half_b half_c half_d curv]        (default: all five)
From the integers Z of a certificate it computes all coefficients of  target - squares - lines  in the graph sums I(g) (../common/graphsums.py),
that is the number e, the constant r_0 and the remainder r_g, and the bound R of Lemma R. The certified number is e - R.
It also compares e, r_0 and r_g with the published lists in certificates/*_remainder.json (used by the second program)."""
import sys, os, json, time, math
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'common'))
import numpy as np, numba as nb, itertools
from fractions import Fraction as F
import graphsums as fl
from graphsums import coeffs, mulq
from names import hashes          # names proved different for all graphs with at most 10 edges
# marked rows, marked columns, marked cells
KIND = {'F': (2, 2, [(0, 0), (1, 1)]), 'O': (1, 1, [(0, 0)])}
def pin(k, l): L = fl.pinj(k, l); return np.array([[dict(x).get(e, -1) for e in range(k)] for x in L], np.int64).reshape(len(L), k)
def falling(a, k): return math.prod(a - i for i in range(k))
def qval(i, m, N): j = i - m; return F(N - 2 * i + 1, N - i + 1) * (-1) ** j / math.comb(N - i, j)
def edges(sh, m, k):
    P, R0, C0, t = sh; E = [c for c, e in P for _ in range(e)] + [(r, k + x) for x, r in enumerate(R0)] + [(m + x, c) for x, c in enumerate(C0)] + [(m + len(C0) + z, k + len(R0) + z) for z in range(t)]
    return E, len(C0) + t, len(R0) + t
def graph(x, y, EA, EB, EM, m, k, p, q, pp, qq):
    mr = {f: f for f in range(m)}; mc = {f: f for f in range(k)}; nr = p + m; nc = q + k
    for e, f in enumerate(x):
        if f >= 0: mr[m + int(f)] = m + e
    for f in range(pp):
        if m + f not in mr: mr[m + f] = nr; nr += 1
    for e, f in enumerate(y):
        if f >= 0: mc[k + int(f)] = k + e
    for f in range(qq):
        if k + f not in mc: mc[k + f] = nc; nc += 1
    M = [[0] * nc for _ in range(nr)]
    for a, b in EA + EM: M[a][b] += 1
    for a, b in EB: M[mr[a]][mc[b]] += 1
    M = fl.strip(tuple(map(tuple, M))); return fl.nf(M) if M else ()
def act(kind, r, g):
    """group on flags: g = (swap, transpose); swap exchanges the marked cells c and d; transpose only for kind F and types (i,i)"""
    m, k, cd = KIND[kind]; (P, R0, C0, t), la, ca = r; la, ca = list(la), list(ca)
    if g[0]:
        fr = (lambda x: 1 - x) if m == 2 else (lambda x: x); fc = lambda x: 1 - x; R1 = tuple(sorted(fr(x) for x in R0)); C1 = tuple(sorted(fc(x) for x in C0)); mr = {z: C1.index(fc(c)) for z, c in enumerate(C0)}; mc = {z: R1.index(fr(c)) for z, c in enumerate(R0)}
        P = tuple(sorted(((fr(a), fc(b)), e) for (a, b), e in P)); la = [mr.get(z, z) for z in la]; ca = [mc.get(z, z) for z in ca]; R0, C0 = R1, C1
    if g[1]: P = tuple(sorted(((b, a), e) for (a, b), e in P)); R0, C0 = C0, R0; la, ca = ca, la
    sh = (P, R0, C0, t); a, b = len(C0), len(R0); pat = sorted(((a + z in la), (b + z in ca)) for z in range(t))[::-1]
    return sh, tuple(sorted(x for x in la if x < a)) + tuple(a + z for z in range(t) if pat[z][0]), tuple(sorted(x for x in ca if x < b)) + tuple(b + z for z in range(t) if pat[z][1])
def group(kind, ty): return [(0, 0), (1, 0)] + ([(0, 1), (1, 1)] if kind == 'F' and ty[0] == ty[1] else [])
MULT = {'c': [(1, [])], 'q': [(9, []), (8, [(0, 0)]), (-1, [(0, 0), (0, 0)])], 'F': [(1, []), (1, [(0, 0)]), (1, [(1, 1)]), (1, [(0, 0), (1, 1)])]}; KM = dict(c='O', q='O', F='F')
@nb.njit(cache=True)
def _one(inv, a, b, o):
    t = 0.
    for x in range(inv.shape[0]):
        if a[x] != 0:
            for y in range(inv.shape[1]): z = a[x] * b[y]; o[inv[x, y]] += z; t += abs(float(z))
    return t
@nb.njit(cache=True, parallel=True)
def acci(inv, WX, WY, px, py, nc):
    out = np.zeros((len(px), nc), np.int64); big = np.zeros(len(px))
    for s in nb.prange(len(px)): big[s] = _one(inv, WX[px[s]], WY[py[s]], out[s])
    return out, big.max()
def Lq(i, N): return math.lcm(*[qval(i, z, N).denominator for z in range(i + 1)])
class Exact:
    def __init__(s, n, log=print): s.n = n; s.cl = {}; s.log = log; s.rng = np.random.default_rng(5); s.bad = s.cnt = 0
    def red(s, g): return {(): 1} if not g else fl.red(g)
    def run(s, mult, items):
        """items: [(ty, ch, reps, {region: Z (integer object matrix)})]; returns {region: {g: Fraction}} = sum of the squares, Gram = Z Z^T"""
        t0 = time.time(); n = s.n; kind = KM[mult]; m, k, cd = KIND[kind]; by = {}; Qs = []; regs = sorted({r for it in items for r in it[3]}); LG = [math.lcm(*[Lq(i, n - z) for i in range(5)]) for z in (m, k)]
        for t, (ty, ch, reps, Z) in enumerate(items):
            Qs.append({r: z.dot(z.T) for r, z in Z.items()}); Gr = group(kind, ty) if kind != 'O' else [(0, 0)]; rs = {r: a for a, r in enumerate(reps)}; to = {}
            for r in reps:
                for g in Gr: h = act(kind, r, g) if g != (0, 0) else r; to.setdefault(h, [rs[r], 0])[1] += (-1) ** (ch[0] * g[0] + ch[1] * g[1])
            for h, (a, c) in to.items():
                if c: by.setdefault(h[0], []).append((t, rs.get(h, -1), a, c, h[1], h[2]))
        S = sorted(by, key=str); tot = [{} for _ in regs]; tl = time.time()
        for x in range(len(S)):
            for y in range(x, len(S)):
                A, B = S[x], S[y]; W = {}
                for u in by[A]:
                    for v in by[B]:
                        if u[0] != v[0]: continue
                        ty = items[u[0]][0]; o = []
                        if u[1] >= 0: o.append((u[1], v[2], v[3]))
                        if x != y and v[1] >= 0: o.append((v[1], u[2], u[3]))
                        if not o: continue
                        w = [0] * len(regs)
                        for r, Q in Qs[u[0]].items():
                            i = regs.index(r)
                            for a, b, c in o: w[i] += int(Q[a, b]) * c
                        key = ((int(ty[0]), u[4], v[4]), (int(ty[1]), u[5], v[5])); W[key] = [p + q for p, q in zip(W[key], w)] if key in W else w
                W = {q_: w for q_, w in W.items() if any(w)}
                if not W: continue
                EA, p, q = edges(A, m, k); EB, pp, qq = edges(B, m, k); X, Y = pin(p, pp), pin(q, qq); ea = np.array(EA, np.int64).reshape(-1, 2); eb = np.array(EB, np.int64).reshape(-1, 2); fr = p + pp - (X >= 0).sum(1); fc = q + qq - (Y >= 0).sum(1); kx = {}; ky = {}; px = np.array([kx.setdefault(a, len(kx)) for a, _ in W]); py = np.array([ky.setdefault(b, len(ky)) for _, b in W])
                def W0(K, Z, mm, P, PP):
                    out = np.zeros((len(K), len(Z)), np.int64)
                    for (i, la, lb), t in K.items(): L = Lq(i, n - mm); A_ = np.array([z in la for z in range(P)], bool); B_ = np.array([z in lb for z in range(PP)] + [False], bool); mt = (A_[None, :] & B_[Z]).sum(1) if P else np.zeros(len(Z), int); out[t] = np.array([int(qval(i, z, n - mm) * L) for z in range(i + 1)], np.int64)[mt]
                    return out
                WX0, WY0 = W0(kx, X, m, p, pp), W0(ky, Y, k, q, qq); WL = np.array([[z * co for z in w] for w, co in zip(W.values(), [(LG[0] // Lq(a[0], n - m)) * (LG[1] // Lq(b[0], n - k)) for a, b in W])], object)
                for co, EM in MULT[mult]:
                    H = hashes(X, Y, ea, eb, np.array(EM, np.int64).reshape(-1, 2), m, k, p, q, pp, qq); u, first, inv = np.unique(H, return_index=True, return_inverse=True); inv = inv.reshape(H.shape); mk = lambda f: graph(X[f // len(Y)], Y[f % len(Y)], EA, EB, EM, m, k, p, q, pp, qq)
                    for h, f in zip(u.tolist(), first):
                        z = s.red(mk(f)); s.cnt += 1
                        if h not in s.cl: s.cl[h] = z
                        elif s.cl[h] != z: s.bad += 1
                    if s.rng.random() < .1: f = int(s.rng.integers(H.size)); s.bad += s.red(mk(f)) != s.cl[int(H.flat[f])]; s.cnt += 1
                    used = EA + EB + list(EM); ur = len({r for r, _ in used if r < m}); uc = len({c for _, c in used if c < k}); wx = WX0 * np.array([falling(n - f - ur, m - ur) for f in fr], np.int64); wy = WY0 * np.array([falling(n - f - uc, k - uc) for f in fc], np.int64); C, big = acci(inv.astype(np.int64), wx, wy, px, py, len(u)); assert big < 4e18
                    R = C.T.astype(object).dot(WL)
                    for t, h in enumerate(u.tolist()):
                        for i in range(len(regs)):
                            z = R[t, i] * co
                            if z: d = tot[i]; d[h] = d.get(h, 0) + z
            if time.time() - tl > 30: s.log('   ', mult, 'shape', x, 'of', len(S), f'{time.time()-t0:.0f}s', flush=True); tl = time.time()
        den = LG[0] * LG[1] * falling(n, m) * falling(n, k); out = {}
        for r, d in zip(regs, tot):
            o = {}
            for h, z in d.items():
                for g, c in s.cl[h].items(): o[g] = o.get(g, 0) + z * c
            out[r] = {g: F(z, den) for g, z in o.items() if z}
        s.log(mult, 'exact sums done', f'{time.time()-t0:.0f}s, hash checks {s.cnt}, wrong {s.bad}', flush=True); return out
def comps(g):
    p, q = len(g), len(g[0]); par = list(range(p + q))
    def f(a):
        while par[a] != a: a = par[a]
        return a
    for i in range(p):
        for j in range(q):
            if g[i][j]: par[f(i)] = f(p + j)
    return len({f(a) for a in range(p + q)})
def bound(g, n, vb):
    """|I(g)| <= bound * v for every doubly stochastic A with v <= vb, g not empty"""
    assert all(sum(r) >= 2 for r in g) and all(sum(c) >= 2 for c in zip(*g)); e = sum(map(sum, g)); V = len(g) + len(g[0]); c = comps(g); return F(n) ** e * F(vb) ** (c - 1) * F(2 * (n - 1), n) ** (V - 2 * c)
def key(f):
    (P, R0, C0, t), la, ca = f; return (tuple(sorted((tuple(c), e) for c, e in P)), tuple(R0), tuple(C0), t), tuple(la), tuple(ca)
def check(name):
    t0 = time.time(); c = json.load(open(os.path.join(HERE, 'certificates', f'z10c_{name}.json'))); w = json.load(open(os.path.join(HERE, 'certificates', f'z10c_{name}_remainder.json'))); n = c['n']; q = c['q']; E = Exact(n, log=lambda *a, **k: None); sums = {}
    for mu in ('c', 'q', 'F'):
        items = [(b['type'], tuple(b['character']), [key(f) for f in b['flags']], {r: np.array([[int(x) for x in row] for row in z], object) for r, z in b['factor'].items()}) for b in c['blocks'] if b['mult'] == mu]
        for _, _, reps, Z in items: assert len(set(reps)) == len(reps) and all(z.shape[0] == len(reps) for z in Z.values())
        if items:
            for reg, d in E.run(mu, items).items():
                o = sums.setdefault(reg, {})
                for g, z in d.items(): o[g] = o.get(g, F(0)) + z / F(10) ** (2 * q)
    for l in c['lines']:            # weight w >= 0 times P(1) - 1 - al - be h
        o = coeffs(lambda k: F(1), n, n); o[()] = -F(l['al']); assert F(l['w']) >= 0
        for i, z in enumerate(l['c']): o[((i + 2,),)] = o.get(((i + 2,),), F(0)) - F(l['be']) * F(z)
        d = sums.setdefault('1', {})
        for g, z in o.items(): d[g] = d.get(g, F(0)) + F(l['w']) * z
    va, vb = F(c['va']), F(c['vb']); pol = {'1': {(): F(1)}, 'vb-v': {(): vb, (2,): -F(1, n * n)}, 'v-va': {(): -va, (2,): F(1, n * n)}, 'prod': {(): -va * vb, (2,): (va + vb) / n ** 2, (2, 2): -F(1, n ** 4)}}
    r = dict(coeffs((lambda k: 1 - F(2, 2 ** k)) if c['kind'] == 'half' else (lambda k: F(4 * k * (k - 1), 2 ** k)), n, n))
    for reg, d in sums.items():
        for g, z in mulq(d, pol[reg]).items(): r[g] = r.get(g, F(0)) - z
    e = r.pop(((2,),), F(0)) * n * n; c0 = r.pop((), F(0)); r = {g: z for g, z in r.items() if z}
    R = sum(abs(z) * bound(g, n, vb) for g, z in r.items())
    if va > 0: R += abs(c0) / va
    else: assert c0 == 0
    same = e == F(w['e']) and c0 == F(w['r_0']) and r == {tuple(map(tuple, g)): F(z) for g, z in w['r']}
    ok = same and E.bad == 0 and F(c['eps']) <= e - R and F(c['eps']) > 0
    print(f'z10c_{name}.json: {c["kind"]}, strip {va} to {vb}, graph sums in the remainder {len(r)}, e {float(e):.9f}, R {float(R):.9f}, certified {c["eps"]} = {float(F(c["eps"])):.6f}, remainder as published: {same}, {time.time() - t0:.0f}s:', 'CORRECT' if ok else 'FAILURE', flush=True); return ok
if __name__ == '__main__':
    names = sys.argv[1:] or ['curv', 'half_a', 'half_b', 'half_c', 'half_d']; print('ALL CORRECT' if all([check(x) for x in names]) else 'FAILURE')
