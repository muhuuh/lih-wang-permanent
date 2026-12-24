"""Order 8, half at t = 1/2, step 2: exact comparison of all coefficients, then controls that must be rejected.
usage: python order8_compare.py      (after order8_symbolic.py)"""
import sys, time, pickle, math
from fractions import Fraction as F
import numpy as np
import order8_orbits as orb
from order8_symbolic import FA, reduce_, avg_vec, full
F8 = FA[8] ** 2
def add(d, e, c=1):
    for g, a in e.items(): d[g] = d.get(g, 0) + c * a
    return d
def diag(*m): return tuple(tuple(m[i] if i == j else 0 for j in range(len(m))) for i in range(len(m)))
def Pcoef():
    """P(t) = per(1+tX)/8! = sum_k t^k (8-k)!/(8! k!) T(k disjoint edges)"""
    return [{g: F(a * FA[8 - k], FA[8] * FA[k]) for g, a in reduce_(diag(*[1] * k)).items()} if k else {(): F(1)} for k in range(9)]
def h2vec(c):
    """h^2, h = sum over cells of sum_a c[a] X^(a+2): pairs of cells: equal, same row, same column, disjoint"""
    d = {}
    for a in range(3):
        for b in range(3):
            q = c[a] * c[b]; x, y = a + 2, b + 2
            for M in (((x + y,),), ((x, y),), ((x,), (y,)), ((x, 0), (0, y))): add(d, reduce_(M), q)
    return d
def lhs_vec(d, eps=None, w=None, b=None, c=None):
    """phi - eps v - w (P(1)-1-b h^2) in the T basis (exact fractions)"""
    lo = d['low']; eps = F(d['eps']) if eps is None else eps; w = F(lo['weight']) if w is None else w; b = F(lo['b']) if b is None else b; c = [F(x) for x in lo['c']] if c is None else c
    P = Pcoef(); out = {(): F(1, 2) + w}
    for k in range(9): add(out, P[k], F(1, 2) - F(1, 2 ** k) - w)
    add(out, reduce_(((2,),)), -eps / 64); add(out, h2vec(c), w * b); return {g: a for g, a in out.items() if a}
def tr(g): return full(tuple(zip(*g))) if g else g
def symm(d):
    o = {}
    for g, a in d.items(): t = tr(g); k = min(g, t); o[k] = o.get(k, 0) + a
    return {g: a for g, a in o.items() if a}
def parts(n, m):
    if n == 0: yield (); return
    for a in range(min(n, m), 1, -1):
        for r in parts(n - a, a): yield (a,) + r
def relations():
    """graphs with 9 edges and 9 row vertices of degree 1: no injective map into 8 rows, T = 0; the reduction stays valid"""
    R = []
    for q in parts(9, 9): R.append(reduce_(tuple(tuple(int(j == k) for k in range(len(q))) for j, a in enumerate(q) for _ in range(a))))
    return R
class Span:
    def __init__(self, rel):
        self.p = []
        for r in rel:
            r = self.rest(dict(r))
            if r:
                k = min(r, key=repr); r = {g: F(a) / r[k] for g, a in r.items()}; self.p.append((k, r))
    def rest(self, d):
        d = dict(d)
        for k, r in self.p:
            if d.get(k): f = d[k]; add(d, r, -f)
            d = {g: a for g, a in d.items() if a}
        return d
if __name__ == '__main__':
    t0 = time.time(); say = lambda *a: print('[%6.1f]' % (time.time() - t0), *a, flush=True)
    d = orb.load(); W = [F(s[0]) for s in d['squares']]; Z = pickle.load(open('z.pkl', 'rb')); assert sorted(Z) == list(range(384)) and all(w > 0 for w in W) and F(d['eps']) > 0 and F(d['low']['weight']) > 0
    den = math.lcm(*[w.denominator for w in W]); wi = [w.numerator * (den // w.denominator) for w in W]; tot = {}
    for j in range(384): add(tot, Z[j], wi[j])
    rhs = {g: F(a, den * F8) for g, a in tot.items()}; L = lhs_vec(d); D = add(dict(L), rhs, -1); D = {g: a for g, a in D.items() if a}
    say('T functions occurring', len(set(L) | set(rhs)), '; rows/columns only: nonzero coefficients of the difference', len(D))
    rel = relations(); relT = [{tr(g): a for g, a in r.items()} for r in rel]; S1 = Span(rel + relT); say('relations', len(rel) + len(relT), 'rank', len(S1.p), '; after relations', len(S1.rest(D)))
    Ds = symm(D); S2 = Span([symm(r) for r in rel]); res = S2.rest(Ds)
    say('average also over transposition: T functions', len(set(symm(L)) | set(symm(rhs))), 'nonzero before relations', len(Ds), 'rank of relations', len(S2.p), 'nonzero after', len(res), '=> IDENTITY', 'HOLDS EXACTLY' if not res else 'FAILS')
    if res: say('sizes', sorted(((float(abs(a)), g) for g, a in res.items()), reverse=True)[:5])
    # controls
    e = F(1, 10 ** 9); say('control weights: each weight in turn times (1+1e-9): rejected', sum(bool(S2.rest(add(dict(Ds), symm(Z[j]), -e * W[j] / F8))) for j in range(384)), 'of 384')
    lo = d['low']
    for name, kw in (('b+1e-9', dict(b=F(lo['b']) + e)), ('eps*(1+1e-9)', dict(eps=F(d['eps']) * (1 + e))), ('w*(1+1e-9)', dict(w=F(lo['weight']) * (1 + e))), ('c1+1e-9', dict(c=[F(lo['c'][0]), F(lo['c'][1]) + e, F(lo['c'][2])]))):
        say('control', name, 'rejected:', bool(S2.rest(symm(add(lhs_vec(d, **kw), rhs, -1)))))
