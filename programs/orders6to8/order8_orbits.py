"""Order 8, half at t = 1/2: reading the certificate, orbits, union of orbits per type."""
import json, sys, itertools
from fractions import Fraction as F
import numpy as np
sys.set_int_max_str_digits(0)
PATH = __file__.replace('\\', '/').rsplit('/', 1)[0] + '/certificates/order8_half.json'
N = 8
def load(path=PATH):
    d = json.load(open(path)); assert d['order'] == N and d['target'] == 'chord'; return d
def row_blocks(L, lam, axis):
    """list block-id per index 0..7: indices used by L are singletons, the rest is cut into consecutive intervals of lengths lam"""
    used = sorted({(c // N if axis == 0 else c % N) for c in L}); rest = [i for i in range(N) if i not in used]
    assert sum(lam) == len(rest) and all(x > 0 for x in lam)
    bl = [None] * N; b = 0
    for u in used: bl[u] = b; b += 1
    k = 0
    for x in lam:
        for i in rest[k:k + x]: bl[i] = b
        k += x; b += 1
    return tuple(bl)
def inj(idx, bl):
    """all injective block-preserving maps of the index list idx"""
    pools = [[i for i in range(N) if bl[i] == bl[x]] for x in idx]
    return [dict(zip(idx, t)) for t in itertools.product(*pools) if len(set(t)) == len(t)]
def orbit(m, rb, cb):
    rs = sorted({c // N for c in m}); cs = sorted({c % N for c in m}); R = inj(rs, rb); C = inj(cs, cb)
    return sorted({tuple(sorted(r[c // N] * N + q[c % N] for c in m)) for r in R for q in C})
def types(d):
    """group squares by (L, lam, mu); union of orbits, integer coefficient matrix"""
    g = {}
    for j, s in enumerate(d['squares']): g.setdefault((tuple(s[1]), tuple(s[2]), tuple(s[3])), []).append(j)
    out = []
    for (L, lam, mu), js in sorted(g.items()):
        rb, cb = row_blocks(L, lam, 0), row_blocks(L, mu, 1); reps = {}; orbs = []; canon = {}; rows = []
        for j in js:
            row = {}
            for t in d['squares'][j][4]:
                m = tuple(sorted(t[1:]))
                if m not in canon:
                    o = orbit(m, rb, cb); assert m in o
                    for x in o: canon[x] = len(orbs)
                    orbs.append(o)
                k = canon[m]; assert isinstance(t[0], int); row[k] = row.get(k, 0) + t[0]
            rows.append(row)
        A = np.zeros((len(js), len(orbs)), dtype=np.int64)
        for i, r in enumerate(rows):
            for k, v in r.items(): A[i, k] = v
        out.append(dict(L=L, lam=lam, mu=mu, js=js, rb=rb, cb=cb, orbs=orbs, A=A))
    return out
def cosets(bl):
    """all arrangements p (p[i] = image of index i) modulo permutations inside the blocks"""
    seen = {}
    for p in itertools.permutations(range(N)):
        k = tuple(tuple(sorted(p[i] for i in range(N) if bl[i] == b)) for b in range(max(bl) + 1))
        if k not in seen: seen[k] = p
    return np.array(list(seen.values()), dtype=np.int64)
if __name__ == '__main__':
    T = types(load())
    for t in T: print(t['L'], t['lam'], t['mu'], 'squares', len(t['js']), 'orbits', len(t['orbs']), 'monomials', sum(map(len, t['orbs'])), 'cosets', len(cosets(t['rb'])), len(cosets(t['cb'])), 'maxdeg', max(len(o[0]) for o in t['orbs']))
