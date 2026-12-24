"""Order 11, first program: the coefficients of all four identities, in integers and fractions.

    python check_exact.py [curv half_a half_b half_c]        (default: all four)

From the integers Z of a certificate it computes all coefficients of  target - squares - lines
in the graph sums I(g) (../common/graphsums.py): the number e, the constant r_0 and the remainder
r_g, and the bound R of Lemma 3.4. The certified number is e - R. The program also checks the
lines and the minorants of section 8.5, that every polynomial has degree at most 11, and that e,
r_0 and r_g are the published numbers in certificates/*_remainder.json.

The overlays of two flags are collected under the names of ../order10/names.py. That different
graphs with at most 11 edges have different names is proved by names_11.py. Nothing is kept on
the disk, and all chosen files are done in one pass.
"""

import json
import math
import os
import sys
import time
from fractions import Fraction as F

import numba as nb
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [os.path.join(HERE, '..', 'common'), os.path.join(HERE, '..', 'order10')]
import graphsums as gs
from names import hashes, nm

N = 11                                      # the order
MARKED = {'O': 1, 'F': 2}                   # one marked cell (0,0), or two marked cells (0,0) and (1,1)
KIND = {'d': 'O', 'e': 'O', 'P': 'F', 'M': 'F'}
c, d = (0, 0), (1, 1)
# The multipliers as polynomials in X_c and X_d: a list of (cells, coefficient for each kind).
#   d: 1 + X_c          P: (1 + X_c)(1 + X_d)(2 + X_c + X_d)
#   e: 10 - X_c         M: (1 + X_c)(1 + X_d)(20 - X_c - X_d)
PIECES = {'O': [([], dict(d=1, e=10)), ([c], dict(d=1, e=-1))],
          'F': [([], dict(P=2, M=20)), ([c], dict(P=3, M=19)), ([d], dict(P=3, M=19)),
                ([c, d], dict(P=4, M=18)), ([c, c], dict(P=1, M=-1)), ([d, d], dict(P=1, M=-1)),
                ([c, c, d], dict(P=1, M=-1)), ([c, d, d], dict(P=1, M=-1))]}
MULT_DEGREE = {'d': 1, 'e': 1, 'P': 3, 'M': 3}
RHO_DEGREE = {'1': 0, 'vb-v': 2, 'v-va': 2, 'prod': 4}


# ---------- flags
def key(f):
    (P, R0, C0, t), la, ca = f
    return (tuple(sorted((tuple(x), e) for x, e in P)), tuple(R0), tuple(C0), t), tuple(la), tuple(ca)


def flag_degree(f):
    P, R0, C0, t = f[0]
    return sum(e for _, e in P) + len(R0) + len(C0) + t


def act(f, swap, transpose):
    """The flag f after the swap of the two marked cells and after the transposition."""
    (P, R0, C0, t), la, ca = f
    la, ca = list(la), list(ca)
    if swap:
        R1, C1 = tuple(sorted(1 - x for x in R0)), tuple(sorted(1 - x for x in C0))
        rows = {z: C1.index(1 - x) for z, x in enumerate(C0)}
        cols = {z: R1.index(1 - x) for z, x in enumerate(R0)}
        P = tuple(sorted(((1 - a, 1 - b), e) for (a, b), e in P))
        la, ca, R0, C0 = [rows.get(z, z) for z in la], [cols.get(z, z) for z in ca], R1, C1
    if transpose:
        P = tuple(sorted(((b, a), e) for (a, b), e in P))
        R0, C0, la, ca = C0, R0, ca, la
    a, b = len(C0), len(R0)
    # the t cells (free row, free column) can be exchanged: labelled ones first
    pat = sorted((a + z in la, b + z in ca) for z in range(t))[::-1]
    la = [x for x in sorted(la) if x < a] + [a + z for z in range(t) if pat[z][0]]
    ca = [x for x in sorted(ca) if x < b] + [b + z for z in range(t) if pat[z][1]]
    return (P, R0, C0, t), tuple(la), tuple(ca)


def group(kind, ty):
    """(swap, transpose) for all elements of the group of section 8.3"""
    swaps = (0, 1) if kind == 'F' else (0,)
    return [(s, t) for t in ((0, 1) if ty[0] == ty[1] else (0,)) for s in swaps]


def edges(shape, m):
    """the cells of a flag: marked rows and columns 0..m-1, then the free ones"""
    P, R0, C0, t = shape
    E = [x for x, e in P for _ in range(e)] + [(r, m + x) for x, r in enumerate(R0)]
    E += [(m + x, s) for x, s in enumerate(C0)]
    E += [(m + len(C0) + z, m + len(R0) + z) for z in range(t)]
    return E, len(C0) + t, len(R0) + t


# ---------- graphs and the reduction to line sums at least 2
_work = [np.empty(16, np.uint64), np.empty(32, np.uint64), np.empty(32, np.uint64), np.empty(32, np.int64),
         np.zeros(32, np.int64)]
_memo = {}


def relabel(E):
    r, s = {}, {}
    return tuple((r.setdefault(a, len(r)), s.setdefault(b, len(s))) for a, b in E)


def reduce(E):
    """I(g) for the graph with the edges E as an integer combination of graphs with all line sums >= 2"""
    if not E:
        return {(): 1}
    assert len(E) <= 11                     # the names are proved different up to 11 edges
    e = np.array(E, np.int64)
    h = int(nm(e[:, 0], e[:, 1] + 16, len(e), *_work))
    if h in _memo:
        return _memo[h]
    for side in (0, 1):
        deg = {}
        for x in E:
            deg[x[side]] = deg.get(x[side], 0) + 1
        leaf = next((x for x, z in deg.items() if z == 1), None)
        if leaf is None:
            continue
        k = next(i for i, x in enumerate(E) if x[side] == leaf)
        out = {}
        for y in deg:
            if y != leaf:
                new = (y, E[k][1]) if side == 0 else (E[k][0], y)
                for g, z in reduce(relabel(E[:k] + (new,) + E[k + 1:])).items():
                    out[g] = out.get(g, 0) - z
        _memo[h] = {g: z for g, z in out.items() if z}
        return _memo[h]
    M = [[0] * (1 + max(b for _, b in E)) for _ in range(1 + max(a for a, _ in E))]
    for a, b in E:
        M[a][b] += 1
    _memo[h] = {gs.canon(gs.nf(tuple(map(tuple, M)))): 1}
    return _memo[h]


def overlay(x, y, EA, EB, EM, m, p, q, pp, qq):
    """the edges of the product: the free rows and columns of B are identified as x and y say"""
    mr, mc, nr, nc = {f: f for f in range(m)}, {f: f for f in range(m)}, p + m, q + m
    for e, f in enumerate(x):
        if f >= 0:
            mr[m + int(f)] = m + e
    for f in range(pp):
        if m + f not in mr:
            mr[m + f] = nr
            nr += 1
    for e, f in enumerate(y):
        if f >= 0:
            mc[m + int(f)] = m + e
    for f in range(qq):
        if m + f not in mc:
            mc[m + f] = nc
            nc += 1
    return relabel(tuple(EA) + tuple((mr[a], mc[b]) for a, b in EB) + tuple(EM))


# ---------- sums over all overlays
def falling(a, k):
    return math.prod(a - i for i in range(k))


def qval(i, m, free):
    j = i - m
    return F((free - 2 * i + 1) * (-1) ** j, (free - i + 1) * math.comb(free - i, j))


def Lq(i, free):
    return math.lcm(*[qval(i, z, free).denominator for z in range(i + 1)])


def injections(a, b):
    """partial injections of a free lines into b free lines, -1 = not identified"""
    L = gs.pinj(a, b)
    return np.array([[dict(x).get(e, -1) for e in range(a)] for x in L], np.int64).reshape(len(L), a)


def weights(keys, Z, m, p, pp):
    """entries of the projection for every pair of label sets and every identification, times Lq"""
    out = np.zeros((len(keys), len(Z)), np.int64)
    for (i, la, lb), t in keys.items():
        L = Lq(i, N - m)
        A = np.array([z in la for z in range(p)], bool)
        B = np.array([z in lb for z in range(pp)] + [False], bool)
        common = (A[None, :] & B[Z]).sum(1) if p else np.zeros(len(Z), int)
        out[t] = np.array([int(qval(i, z, N - m) * L) for z in range(i + 1)], np.int64)[common]
    return out


@nb.njit(cache=True)
def _one(inv, a, b, o):
    t = 0.0
    for x in range(inv.shape[0]):
        if a[x] != 0:
            for y in range(inv.shape[1]):
                z = a[x] * b[y]
                o[inv[x, y]] += z
                t += abs(float(z))
    return t


@nb.njit(cache=True, parallel=True)
def collect(inv, WX, WY, px, py, nc):
    out = np.zeros((len(px), nc), np.int64)
    big = np.zeros(len(px))
    for s in nb.prange(len(px)):
        big[s] = _one(inv, WX[px[s]], WY[py[s]], out[s])
    return out, big.max()


class Sums:
    """Exact sums of int64 matrices times matrices of large integers. The large integers are cut
    into limbs of 14 bits and the int64 numbers at bit 25, so every product of doubles is exact.
    The partial sums are kept as int64 and moved to Python integers before they could overflow."""

    def __init__(s, columns):
        s.columns, s.index, s.first, s.total, s.load = columns, {}, [], {}, 0.0
        s.low = s.high = None

    def limbs(s, W):
        n = max(max(abs(z).bit_length() for z in row) for row in W) // 14 + 1
        s.shape = (len(W), len(W[0]), n)
        out = np.zeros(s.shape)
        for a, row in enumerate(W):
            for b, z in enumerate(row):
                sign, z, l = (1 if z >= 0 else -1), abs(z), 0
                while z:
                    out[a, b, l] = sign * (z & 16383)
                    z >>= 14
                    l += 1
        return out

    def add(s, names, C, L):
        """names[t] gets  sum_w C[w, t] L[w, column]"""
        assert len(C) < 2 ** 13 and np.abs(C).max() < 2 ** 50
        hi = C >> 25
        lo = C - (hi << 25)
        k = L.shape[2]
        if s.load + len(C) * 2.0 ** 39 > 2.0 ** 62:
            s.flush()
        s.load += len(C) * 2.0 ** 39
        top = max(names) + 1
        if s.low is None or s.low.shape[0] < top or s.low.shape[2] < k:
            old = s.low, s.high
            shape = (max(top, 1024) * 3 // 2, len(s.columns), max(k, 11))
            if old[0] is not None:
                shape = (max(shape[0], old[0].shape[0]), shape[1], max(shape[2], old[0].shape[2]))
            s.low, s.high = np.zeros(shape, np.int64), np.zeros(shape, np.int64)
            for new, o in ((s.low, old[0]), (s.high, old[1])):
                if o is not None:
                    new[:o.shape[0], :, :o.shape[2]] = o
        flat = L.reshape(len(C), -1)
        for acc, part in ((s.low, lo), (s.high, hi)):
            r = part.T.astype(float) @ flat
            acc[names, :, :k] += r.astype(np.int64).reshape(len(names), -1, k)

    def flush(s):
        if s.low is None:
            return
        used = np.argwhere(np.any(s.low != 0, axis=2) | np.any(s.high != 0, axis=2))
        for t, b in used.tolist():
            z = sum((int(x) + (int(y) << 25)) << (14 * l)
                    for l, (x, y) in enumerate(zip(s.low[t, b], s.high[t, b])))
            s.total[t, b] = s.total.get((t, b), 0) + z
        s.low[:] = 0
        s.high[:] = 0
        s.load = 0.0


def squares(kind, items, log):
    """items: (column, type, character, flags, Z), column = (file, multiplier, rho).
    Returns for every column the average of multiplier times squares: {graph: Fraction}, Gram = Z Z^T."""
    t0 = last = time.time()
    m = MARKED[kind]
    columns = sorted({it[0] for it in items})
    LG = math.lcm(*[Lq(i, N - m) for i in {int(z) for it in items for z in it[1]}])
    by, grams = {}, []
    for t, (_, ty, ch, flags, Z) in enumerate(items):
        grams.append(Z.dot(Z.T))
        number = {f: a for a, f in enumerate(flags)}
        orbit = {}
        for f in flags:
            for g in group(kind, ty):
                h = act(f, *g) if g != (0, 0) else f
                o = orbit.setdefault(h, [number[f], 0])
                assert o[0] == number[f]            # two flags of a list are never in the same orbit
                o[1] += (-1) ** (ch[0] * g[0] + ch[1] * g[1])
        for h, (a, z) in orbit.items():
            if z:
                by.setdefault(h[0], {}).setdefault(t, []).append((number.get(h, -1), a, z, h[1], h[2]))
    shapes = sorted(by, key=str)
    S = Sums(columns)
    for x, A in enumerate(shapes):
        EA, p, q = edges(A, m)
        for y in range(x, len(shapes)):
            B = shapes[y]
            W = {}
            for t in by[A].keys() & by[B].keys():
                col, ty, Q = columns.index(items[t][0]), items[t][1], grams[t]
                for u in by[A][t]:
                    for v in by[B][t]:
                        w = int(Q[u[0], v[1]]) * v[2] if u[0] >= 0 else 0
                        if x != y and v[0] >= 0:
                            w += int(Q[v[0], u[1]]) * u[2]
                        if w:
                            k = (int(ty[0]), u[3], v[3]), (int(ty[1]), u[4], v[4])
                            row = W.setdefault(k, [0] * len(columns))
                            row[col] += w
            W = {k: r for k, r in W.items() if any(r)}
            if not W:
                continue
            EB, pp, qq = edges(B, m)
            X, Y = injections(p, pp), injections(q, qq)
            free_r, free_c = p + pp - (X >= 0).sum(1), q + qq - (Y >= 0).sum(1)
            kx, ky = {}, {}
            px = np.array([kx.setdefault(a, len(kx)) for a, _ in W])
            py = np.array([ky.setdefault(b, len(ky)) for _, b in W])
            WX, WY = weights(kx, X, m, p, pp), weights(ky, Y, m, q, qq)
            scale = [(LG // Lq(a[0], N - m)) * (LG // Lq(b[0], N - m)) for a, b in W]
            big = [[z * co for z in row] for row, co in zip(W.values(), scale)]
            ea, eb = (np.array(E, np.int64).reshape(-1, 2) for E in (EA, EB))
            limbs = {}
            for EM, coefficient in PIECES[kind]:
                H = hashes(X, Y, ea, eb, np.array(EM, np.int64).reshape(-1, 2), m, m, p, q, pp, qq)
                u, first, inv = np.unique(H, return_index=True, return_inverse=True)
                names = []
                for h, f in zip(u.tolist(), first.tolist()):
                    if h not in S.index:
                        S.index[h] = len(S.first)
                        S.first.append(overlay(X[f // len(Y)], Y[f % len(Y)], EA, EB, EM, m, p, q, pp, qq))
                    names.append(S.index[h])
                used = EA + EB + EM
                ur, uc = len({r for r, _ in used if r < m}), len({s for _, s in used if s < m})
                wx = WX * np.array([falling(N - f - ur, m - ur) for f in free_r], np.int64)
                wy = WY * np.array([falling(N - f - uc, m - uc) for f in free_c], np.int64)
                assert float(np.abs(wx).max()) * float(np.abs(wy).max()) < 4e18
                C, size = collect(inv.reshape(H.shape).astype(np.int64), wx, wy, px, py, len(u))
                assert size < 4e18
                k = tuple(coefficient[col[1]] for col in columns)
                if k not in limbs:
                    limbs[k] = S.limbs([[z * co for z, co in zip(row, k)] for row in big])
                S.add(names, C, limbs[k])
        if time.time() - last > 30:
            last = time.time()
            log(f'   marked cells {m}: {x + 1} of {len(shapes)} shapes, {len(S.first)} graphs, {last - t0:.0f}s')
    S.flush()
    out = {col: {} for col in columns}
    for (t, b), z in S.total.items():
        o = out[columns[b]]
        for g, r in reduce(S.first[t]).items():
            o[g] = o.get(g, 0) + z * r
    den = (LG * falling(N, m)) ** 2
    log(f'   marked cells {m}: {len(S.first)} different graphs, {time.time() - t0:.0f}s')
    return {col: {g: F(z, den) for g, z in o.items() if z} for col, o in out.items()}


# ---------- the remainder and the lines
def components(g):
    p, q = len(g), len(g[0])
    left, count = set(range(p + q)), 0
    while left:
        todo = [left.pop()]
        count += 1
        while todo:
            a = todo.pop()
            near = [p + j for j in range(q) if g[a][j]] if a < p else [i for i in range(p) if g[i][a - p]]
            for b in near:
                if b in left:
                    left.remove(b)
                    todo.append(b)
    return count


def bound(g, vb):
    """Lemma 3.4: |I(g)| <= bound * v for every doubly stochastic A of order 11 with v <= vb"""
    assert all(sum(r) >= 2 for r in g) and all(sum(s) >= 2 for s in zip(*g))
    k = components(g)
    return F(N) ** sum(map(sum, g)) * vb ** (k - 1) * F(2 * (N - 1), N) ** (len(g) + len(g[0]) - 2 * k)


def minorant(co):
    """c0 X^2 + c1 X^3 + c2 X^4 <= the summand of H(A) minus its tangent, for -1 <= X <= 10.
    With s = X/10: G(s) - 110 (c0 + 10 c1 s + 100 c2 s^2) > 0 on [-1/10, 1], where G is replaced by the
    partial sum of s^k/((k+1)(k+2)) up to k = 41. Bernstein coefficients on subintervals."""
    D = 41
    h = [F(1, (k + 1) * (k + 2)) for k in range(D + 1)]
    for k, z in enumerate(co):
        h[k] -= N * (N - 1) * F(N - 1) ** k * z
    todo, count = [(F(-1, N - 1), F(1))], 0
    while todo:
        a, b = todo.pop()
        count += 1
        if count > 4000:
            return False
        p = [F(0)] * (D + 1)                        # the coefficients of h(a + (b - a) u)
        for z in reversed(h):
            p = [(p[i] * a if p[i] else 0) + (p[i - 1] * (b - a) if i else 0) for i in range(D + 1)]
            p[0] += z
        if all(sum(F(math.comb(i, j), math.comb(D, j)) * p[j] for j in range(i + 1)) > 0 for i in range(D + 1)):
            continue
        half = F(round((a + b) / 2 * 2 ** 20), 2 ** 20)
        todo += [(a, half), (half, b)]
    return True


def line(l):
    """P(1) - 1 >= al + be H(A): be = Z k/11 and Z/R_k <= exp(1 - (al + 1)/Z), with a partial sum of exp"""
    k, Z, al, be, w = l['k'], F(l['Z']), F(l['al']), F(l['be']), F(l['w'])
    dm = lambda j: F(math.factorial(j), j ** j) if j else F(1)
    R = dm(N - k) / dm(N) * F(N - 1, N) ** (k * (N - 1))
    x = 1 - (al + 1) / Z
    return 0 <= k <= N and Z > 0 and w >= 0 and be == Z * k / N and x >= 0 \
        and Z / R <= sum(x ** j / math.factorial(j) for j in range(30))


def finish(name, C, sums, t0):
    va, vb = F(C['va']), F(C['vb'])
    total = {r: dict(o) for r, o in sums.items()}
    seen = {}
    good = True
    for l in C['lines']:                            # weight w >= 0 times P(1) - 1 - al - be h(X)
        co = tuple(map(F, l['c']))
        if co not in seen:
            seen[co] = minorant(co)
        good = good and seen[co] and line(l)
        o = gs.coeffs(lambda k: F(1), N, N)
        o[()] = -F(l['al'])
        for i, z in enumerate(co):
            o[((i + 2,),)] = o.get(((i + 2,),), F(0)) - F(l['be']) * z
        t = total.setdefault('1', {})
        for g, z in o.items():
            t[g] = t.get(g, F(0)) + F(l['w']) * z
    n2 = N * N
    rho = {'1': {(): F(1)}, 'vb-v': {(): vb, (2,): -F(1, n2)}, 'v-va': {(): -va, (2,): F(1, n2)},
           'prod': {(): -va * vb, (2,): (va + vb) / n2, (2, 2): -F(1, n2 * n2)}}
    weight = (lambda k: 1 - F(2, 2 ** k)) if C['kind'] == 'half' else (lambda k: F(4 * k * (k - 1), 2 ** k))
    r = dict(gs.coeffs(weight, N, N))
    for reg, o in total.items():
        for g, z in gs.mulq(o, rho[reg]).items():
            r[g] = r.get(g, F(0)) - z
    e, r0 = r.pop(((2,),), F(0)) * n2, r.pop((), F(0))
    r = {g: z for g, z in r.items() if z}
    R = sum(abs(z) * bound(g, vb) for g, z in r.items())
    if va > 0:
        R += abs(r0) / va
    else:
        assert r0 == 0
    with open(os.path.join(HERE, 'certificates', f'z11c_{name}_remainder.json')) as f:
        P = json.load(f)
    same = e == F(P['e']) and r0 == F(P['r_0']) and r == {tuple(map(tuple, g)): F(z) for g, z in P['r']}
    eps = F(C['eps'])
    ok = same and good and 0 < eps <= e - R
    print(f'z11c_{name}.json: {C["kind"]}, range {va} to {vb}, lines {len(C["lines"])} correct: {good}, graph sums in '
          f'the remainder {len(r)}, e {float(e):.9f}, R {float(R):.9f}, certified {eps} = {float(eps):.6f}, '
          f'remainder as published: {same}, {time.time() - t0:.0f}s: {"CORRECT" if ok else "FAILURE"}', flush=True)
    return ok


def main(names):
    t0 = time.time()
    log = lambda s: print(s, flush=True)
    files, items = {}, {'O': [], 'F': []}
    for name in names:
        with open(os.path.join(HERE, 'certificates', f'z11c_{name}.json')) as f:
            C = files[name] = json.load(f)
        assert C['n'] == N and C['kind'] in ('half', 'curv') and 0 <= F(C['va']) < F(C['vb'])
        for b in C['blocks']:
            ty, ch, mu = b['type'], tuple(b['character']), b['mult']
            assert (KIND[mu] == 'F' or ch[0] == 0) and (ty[0] == ty[1] or ch[1] == 0)
            for reg, z in b['factor'].items():
                flags = [key(f) for f in b['flags'][reg]]
                Z = np.array([[int(x) for x in row] for row in z], object)
                assert len(set(flags)) == len(flags) == len(Z)
                assert all(len(set(la)) == len(la) == int(ty[0]) and len(set(ca)) == len(ca) == int(ty[1]) for _, la, ca in flags)
                assert all(2 * flag_degree(f) + MULT_DEGREE[mu] + RHO_DEGREE[reg] <= 11 for f in flags)
                items[KIND[mu]].append(((name, mu, reg), ty, ch, flags, Z))
    sums = {name: {} for name in names}
    for kind in 'OF':
        if items[kind]:
            for (name, mu, reg), o in squares(kind, items[kind], log).items():
                t = sums[name].setdefault(reg, {})
                for g, z in o.items():
                    t[g] = t.get(g, F(0)) + z / F(10) ** (2 * files[name]['q'])
    good = [finish(name, files[name], sums[name], t0) for name in names]
    print('ALL CORRECT' if all(good) else 'FAILURE')


if __name__ == '__main__':
    main(sys.argv[1:] or ['curv', 'half_a', 'half_b', 'half_c'])
