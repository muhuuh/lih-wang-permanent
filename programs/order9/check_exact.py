"""Order 9, first program: every coefficient of the seven identities is compared, in fractions.
usage: python check_exact.py [certificate names]        (default: all seven)
Both sides are written in graph sums I(g), see ../common/graphsums.py. The tables of averages are built on the first run (some minutes).
Equal coefficients are sufficient for the identity. The program second_static.py checks that the matrices are positive definite and the lines are valid."""
import sys, os, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
from graphsums import *
HERE = os.path.dirname(os.path.abspath(__file__))
def load(name):
    c = json.load(open(os.path.join(HERE, 'certificates', f's9_{name}.json')))
    if 'regions' not in c:        # the curvature file: one flag per basis function, the only multiplier is 1
        c = dict(c, va='0', vb='8', regions={}, lines=[], blocks=[dict(b, region='1', basis=[[[M, '1']] for M in b['flags']]) for b in c['blocks']])
    return c
def right(c, D):
    """right side of (ID) in graph sums; also the number of Gram entries and how many of them would not be seen"""
    n = c['n']; T = {ty: ({r: k for k, r in enumerate(R)}, E) for ty, R, E in D.T}; reg = {k: {tuple(a): F(b) for a, b in q} for k, q in c['regions'].items()}; reg['1'] = {(): F(1)}; out = {}; zero = 0; cnt = 0; W = {}
    for b, a, e, z in c['Q']:
        B = c['blocks'][b]; w = F(z) * (1 if a == e else 2) / (F(B['d'][a]) * F(B['d'][e])); nz = {}
        if B['region'][0] == 'L':
            l = c['lines'][int(B['region'][1:])]; v = coeffs(lambda k: F(1), n, n); v[()] = -F(l['al'])
            for i, q in enumerate(l['c']): v[((i + 2,),)] = v.get(((i + 2,),), F(0)) - F(l['be']) * F(q)
            for g, x in v.items(): out[g] = out.get(g, F(0)) + w * x
            nz = v
        else:
            ix, E = T[f"{B['i']}{B['j']}"]; key = lambda M: ix[tuple(map(tuple, M))]
            for M1, c1 in B['basis'][a]:
                for M2, c2 in B['basis'][e]:
                    p, q = sorted((key(M1), key(M2))); r = W.get((B['region'], B['i'], B['j'], p, q))
                    if r is None: r = W[B['region'], B['i'], B['j'], p, q] = mulq(E[p, q], reg[B['region']])
                    for g, x in r.items(): nz[g] = nz.get(g, F(0)) + F(c1) * F(c2) * x
            for g, x in nz.items(): out[g] = out.get(g, F(0)) + w * x
        cnt += 1; zero += not any(nz.values())
    return out, cnt, zero
def left(c):
    n = c['n']; w = (lambda k: F(4 * k * (k - 1), 2 ** k)) if c['kind'] == 'curv' else (lambda k: 1 - F(2, 2 ** k))
    t = coeffs(w, n, n); t[((2,),)] = t.get(((2,),), F(0)) - F(c['eps']) / n ** 2; return t
def regions_ok(c):
    v = {(2,): F(1, 81)}; va, vb = F(c['va']), F(c['vb'])
    want = {'vb-v': {(): vb, (2,): -F(1, 81)}, 'v-va': {(): -va, (2,): F(1, 81)}, '(vb-v)(v-va)': {(): -va * vb, (2,): (va + vb) / 81, (2, 2): -F(1, 81 ** 2)}}
    have = {k: {tuple(a): F(b) for a, b in q} for k, q in c['regions'].items()}
    return all({a: b for a, b in q.items() if b} == {a: b for a, b in want[k].items() if b} for k, q in have.items() if k in want) and set(have) <= set(want)
if __name__ == '__main__':
    names = sys.argv[1:] or ['curvature', 'a', 'b', 'c', 'd', 'e', 'f']; D = Tables(9, folder=HERE); good = 0
    for name in names:
        c = load(name); R, cnt, zero = right(c, D); L = left(c); bad = sum(1 for g in set(L) | set(R) if L.get(g, 0) != R.get(g, 0)); ok = bad == 0 and regions_ok(c); good += ok
        c2 = dict(c, eps=str(F(c['eps']) + F(1, 10 ** 9))); L2 = left(c2); seen = sum(1 for g in set(L2) | set(R) if L2.get(g, 0) != R.get(g, 0))
        print(f's9_{name}.json: eps {c["eps"]}, graph sums {len(set(L) | set(R))}, different coefficients {bad}, Gram entries {cnt} (not seen by the identity: {zero}); control eps + 1e-9: {seen} different:', 'IDENTITY HOLDS' if ok else 'FAILURE', flush=True)
    print('ALL IDENTITIES HOLD' if good == len(names) else 'FAILURE')
