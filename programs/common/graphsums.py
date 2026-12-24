"""Graph sums and tables for the certificates of orders 9 and 10. Integers and fractions only.
X = nA - (all ones) has zero line sums. For a matrix g of nonnegative integers without zero lines
    I(g) = mean over X and its transpose of the sum over all injective placements of the rows and columns of g of prod X^g.
A line of g with sum 1 is removed with the zero line sums (function red), so every I(g) is an integer combination
of graph sums whose line sums are all at least 2. canon names a class under permutations and transposition.
A flag with labels (i, j) is a count matrix: row 0 and column 0 belong to the marked cell, rows 1..i and columns 1..j are labelled."""
import itertools, math, os, pickle, sys, time
from fractions import Fraction as F
from functools import lru_cache
HERE = os.path.dirname(os.path.abspath(__file__))
# ---------- graph sums
def tp(M): return tuple(zip(*M))
def nf(M):
    for _ in range(3): M = tuple(sorted(tp(tuple(sorted(tp(M))))))
    return M
@lru_cache(None)
def canon(M):
    best = None
    for Y in (M, tp(M)):
        for ps in itertools.permutations(range(len(Y))):
            m = tp(tuple(sorted(tp(tuple(Y[i] for i in ps)))))
            if best is None or (len(m), len(m[0]), m) < best: best = (len(m), len(m[0]), m)
    return best[2]
@lru_cache(None)
def red(M):
    """I(M) (sum over injective placements of all rows and columns, no isolated vertices) in leafless graphs"""
    for Y in (M, tp(M)):
        for i, r in enumerate(Y):
            if sum(r) == 1:
                out = {}
                for k in range(len(Y)):
                    if k != i:
                        N = [Y[a] if a != k else tuple(x + y for x, y in zip(Y[k], r)) for a in range(len(Y)) if a != i]
                        for g, c in red(nf(tuple(N))).items(): out[g] = out.get(g, 0) - c
                return {g: c for g, c in out.items() if c}
    return {canon(M): 1}
def strip(M):
    M = tuple(r for r in M if any(r)); M = tp(tuple(c for c in tp(M) if any(c))) if M else M
    return M
def pinj(a, b):
    """partial injections {0..a-1} -> {0..b-1} as tuples of pairs"""
    out = []
    for m in range(min(a, b) + 1):
        for I in itertools.combinations(range(a), m):
            for J in itertools.permutations(range(b), m): out.append(tuple(zip(I, J)))
    return out
# ---------- flags
def fnf(M, i, j):
    """normal form under permutations of the unlabelled rows and columns"""
    p, q = len(M), len(M[0]); best = None
    for pr in itertools.permutations(range(i + 1, p)):
        Y = [M[a] for a in range(i + 1)] + [M[a] for a in pr]; C = tp(Y); C = list(C[:j + 1]) + sorted(C[j + 1:]); m = tp(C)
        if best is None or m < best: best = m
    return best
@lru_cache(None)
def fred(M, i, j):
    """zero line sums: remove unlabelled leaves; result in flags without unlabelled leaves (used for exact ranks)"""
    for t, (Y, a) in enumerate(((M, i), (tp(M), j))):
        for u in range(a + 1, len(Y)):
            if sum(Y[u]) == 1:
                out = {}
                for k in range(len(Y)):
                    if k != u:
                        N = tuple(Y[b] if b != k else tuple(x + y for x, y in zip(Y[k], Y[u])) for b in range(len(Y)) if b != u)
                        if t: N = tp(N)
                        for g, c in fred(fnf(N, i, j), i, j).items(): out[g] = out.get(g, 0) - c
                return {g: c for g, c in out.items() if c}
    return {M: 1}
def flags_xrook(i, j, d):
    """X_c^a times a product of k cells in different rows and columns, without c (row 0, column 0 allowed)"""
    out = set()
    for k in range(0, d + 1):
        for a in range(0, d - k + 1):
            if a + k == 0: continue
            for r0 in (0, 1):
                for c0 in (0, 1):
                    p, q = k - r0, k - c0          # free rows and columns used
                    if p < i or q < j: continue
                    R = ([0] if r0 else []) + list(range(1, p + 1)); C = ([0] if c0 else []) + list(range(1, q + 1))
                    for s in itertools.permutations(C):
                        if any(x == 0 and y == 0 for x, y in zip(R, s)): continue
                        M = [[0] * (q + 1) for _ in range(p + 1)]; M[0][0] = a
                        for x, y in zip(R, s): M[x][y] += 1
                        out.add(fnf(tuple(map(tuple, M)), i, j))
    return sorted(out, key=lambda M: (sum(map(sum, M)), M))
def lrelabel(M, i, j, s, t):
    """flag with labels permuted: new row 1+k = old row 1+s[k]"""
    Y = [M[0]] + [M[1 + s[k]] for k in range(i)] + list(M[i + 1:]); C = tp(Y); C = [C[0]] + [C[1 + t[k]] for k in range(j)] + list(C[j + 1:]); return fnf(tp(C), i, j)
def exrank(rows):
    """indices of a maximal independent subset, exact"""
    piv = {}; keep = []
    for t, r in enumerate(rows):
        r = dict(r)
        while r:
            k = min(r)
            if k in piv:
                c = r[k]
                for a, x in piv[k].items():
                    r[a] = r.get(a, F(0)) - c * x
                    if not r[a]: del r[a]
            else:
                c = r[k]; piv[k] = {a: x / c for a, x in r.items()}; keep.append(t); break
    return keep
# ---------- averages of products of two flags, one marked cell, multiplier 1 + X_c
def qval(i, m, n): N = n - 1; j = i - m; return F(N - 2 * i + 1, N - i + 1) * (-1) ** j / math.comb(N - i, j)
def wval(i, m, w, n): return qval(i, m, n) * (F(1, n) if w < 0 else F(n - w, n))
_m1 = {}; _pi = {}
def redcols(cols):
    k = tuple(sorted(cols)); r = _m1.get(k)
    if not any(any(c) for c in k): return {(): 1}
    if r is None: r = _m1[k] = red(nf(strip(tp(k))))
    return r
def pin(a, b, i):
    """partial injections of the free vertices 1..a -> 1..b with the number of matched label pairs"""
    if (a, b, i) not in _pi: _pi[a, b, i] = [(tuple((k + 1, l + 1) for k, l in x), sum(k < i and l < i for k, l in x)) for x in pinj(a, b)]
    return _pi[a, b, i]
def gram(A, B, i, j):
    out = {}; pa, qa, pb, qb = len(A), len(A[0]), len(B), len(B[0]); Ac = tp(A); Bc = tp(B)
    for x, mr in pin(pa - 1, pb - 1, i):
        t = {l: k for k, l in x}; t[0] = 0; pt = pa
        for l in range(1, pb):
            if l not in t: t[l] = pt; pt += 1
        pad = (0,) * (pt - pa); ca = [c + pad for c in Ac]; cb = []
        for c in Bc:
            v = [0] * pt
            for l in range(pb):
                if c[l]: v[t[l]] += c[l]
            cb.append(tuple(v))
        r0 = [bool(c[0]) for c in ca]; s0 = [bool(c[0]) for c in cb]; row0 = any(r0) or any(s0); c0 = tuple(p + q for p, q in zip(ca[0], cb[0])); c1 = (c0[0] + 1,) + c0[1:]; fr = pt - 1; col0 = any(c0)
        for y, mc in pin(qa - 1, qb - 1, j):
            cols = ca[1:]; un = [True] * qb
            for k, l in y: cols[k - 1] = tuple(p + q for p, q in zip(cols[k - 1], cb[l])); un[l] = False
            cols += [cb[l] for l in range(1, qb) if un[l]]; fc = len(cols)
            for cc, used in ((c0, (row0, col0)), (c1, (True, True))):
                o = out.setdefault((mr, -1 if used[0] else fr, mc, -1 if used[1] else fc), {})
                for g, z in redcols(cols + [cc]).items(): o[g] = o.get(g, 0) + z
    return {k: {g: c for g, c in o.items() if c} for k, o in out.items()}
def orbits(i, j, d):
    """representatives of the flags under label permutations whose symmetrisations are independent modulo zero line sums"""
    seen = set(); reps = []; reds = []; ix = {}
    for m in flags_xrook(i, j, d):
        if m in seen: continue
        r = {}
        for s in itertools.permutations(range(i)):
            for t in itertools.permutations(range(j)):
                k = lrelabel(m, i, j, s, t); seen.add(k)
                for g, z in fred(k, i, j).items(): r[ix.setdefault(g, len(ix))] = r.get(ix.setdefault(g, len(ix)), F(0)) + z
        r = {k: z for k, z in r.items() if z}
        if r: reps.append(m); reds.append(r)
    return [reps[k] for k in exrank(reds)]
def block(i, j, d):
    R = orbits(i, j, d); L = len(R); T = {}
    for a in range(L):
        for b in range(a, L): T[a, b] = gram(R[a], R[b], i, j)
    return dict(i=i, j=j, reps=R, T=T)
def at(B, n):
    """exact entries at n: {(a, b): {graph: Fraction}} in I(g)"""
    w = {}; out = {}
    for ab, o in B['T'].items():
        e = {}
        for (mr, wr, mc, wc), z in o.items():
            k = (mr, wr, mc, wc)
            if k not in w: w[k] = wval(B['i'], mr, wr, n) * wval(B['j'], mc, wc, n)
            for g, c in z.items(): e[g] = e.get(g, F(0)) + w[k] * c
        out[ab] = {g: c for g, c in e.items() if c}
    return out
# ---------- products with the power sums p_k = sum X^k
ONE = ((0,),)
_tp = {}
def timesp(g, k):
    """I(g) * sum_{ij} X_ij^k in graph sums (k >= 2)"""
    if (g, k) not in _tp:
        if g == (): out = {((k,),): 1}
        else:
            p, q = len(g), len(g[0]); out = {}
            for i in range(p + 1):
                for j in range(q + 1):
                    M = [list(r) + [0] for r in g] + [[0] * (q + 1)]; M[i][j] += k; c = canon(nf(strip(tuple(map(tuple, M))))); out[c] = out.get(c, 0) + 1
        _tp[g, k] = out
    return _tp[g, k]
def mulp(e, k):
    out = {}
    for g, c in e.items():
        for h, z in timesp(g, k).items(): out[h] = out.get(h, F(0)) + c * z
    return out
def mulq(e, q):
    """q = {(): c, (2,): c, (2,2): c, ...}: polynomial in the power sums p_k = sum X^k; product with the graph sum vector e"""
    out = {}
    for ks, c in q.items():
        x = e
        for k in ks: x = mulp(x, k)
        for g, z in x.items(): out[g] = out.get(g, F(0)) + F(c) * z
    return {g: c for g, c in out.items() if c}
def coeffs(w, K, n):
    """sum_k w(k) c_k in I(g), c_k = I(M_k)/(k! (n)_k)"""
    out = {}
    for k in range(2, K + 1):
        for g, z in red(nf(tuple(tuple(int(a == b) for b in range(k)) for a in range(k)))).items(): out[g] = out.get(g, F(0)) + w(k) * z / (math.factorial(k) * math.perm(n, k))
    return out
class Tables:
    """exact averages at order n: for every type the flags and {(a, b): graph sums}. Flag 0 of type 00 is the constant 1.
    The tables are built once (some minutes) and kept in tables_<n>.pkl next to the calling program."""
    def __init__(s, n, d=4, types=('00', '01', '11', '22', '33', '44'), folder='.', log=print):
        s.n = n; f = os.path.join(folder, f'tables_{n}.pkl')
        if os.path.exists(f): s.T = pickle.load(open(f, 'rb')); return
        s.T = []; t0 = time.time()
        for ty in types:
            B = block(int(ty[0]), int(ty[1]), d); E = at(B, n); R = list(B['reps'])
            if ty == '00':
                E = {(a + 1, b + 1): e for (a, b), e in E.items()}; R = [ONE] + R; C = dict(i=0, j=0, T={(0, b): gram(ONE, R[b], 0, 0) for b in range(len(R))}); E.update(at(C, n))
            s.T.append((ty, R, E)); log('tables for type', ty, 'flags', len(R), f'{time.time() - t0:.0f}s', flush=True)
        pickle.dump(s.T, open(f, 'wb'), protocol=4)
