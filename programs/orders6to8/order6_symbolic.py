#!/usr/bin/env python3
"""Order 6, second method (no evaluation at points): expand both sides into averages of monomials, reduce every monomial
with the zero line sums to the 61 graphs with all degrees >= 2, and test that the difference lies in the span of the
4 proved relations for n = 6.  Uses only canon / multigraphs / small_n_relations / orbit code of check6.py (also mine)."""
import json, sys, time
from fractions import Fraction as F
from math import factorial, perm
from itertools import combinations
import order6_points as C
t0 = time.time(); N = 6
def log(*a): print('[%6.1fs]' % (time.time()-t0), *a, flush=True)
MEMO = {}
def red(M):
    """M = tuple of rows (tuples), no zero row or column; T_M as a dict over canonical graphs"""
    M = tuple(sorted(M)); M = tuple(zip(*sorted(zip(*M))))
    if M in MEMO: return MEMO[M]
    rs = [sum(r) for r in M]; cs = [sum(c) for c in zip(*M)]
    if min(rs) >= 2 and min(cs) >= 2: out = {C.canon(M): 1}
    else:
        T = M if min(rs) == 1 else tuple(zip(*M))
        i = next(i for i, r in enumerate(T) if sum(r) == 1); c = T[i].index(1); rest = T[:i]+T[i+1:]; out = {}
        for j in range(len(rest)):
            R2 = rest[:j]+(rest[j][:c]+(rest[j][c]+1,)+rest[j][c+1:],)+rest[j+1:]
            for g, a in red(R2).items(): out[g] = out.get(g, 0)-a
        out = {g: a for g, a in out.items() if a}
    MEMO[M] = out; return out
EMPTY = (1, 1, ((0,),)); PAT = {}
def avg_mon(cells):
    """Avg of the monomial over S6 x S6 (and transposition) as a dict graph -> rational coefficient of T_graph"""
    rn, cn = {}, {}
    key = tuple((rn.setdefault(c//N, len(rn)), cn.setdefault(c % N, len(cn))) for c in cells)
    if key not in PAT:
        if not key: PAT[key] = {EMPTY: F(1)}
        else:
            M = [[0]*len(cn) for _ in rn]
            for a, b in key: M[a][b] += 1
            q = perm(N, len(rn))*perm(N, len(cn))
            PAT[key] = {g: F(a, q) for g, a in red(tuple(map(tuple, M))).items()}
    return PAT[key]
def add(u, v, s=1):
    for g, a in v.items(): u[g] = u.get(g, 0)+s*a
def tables(sqs):
    """for every type: dict graph -> integer/rational matrix of the quadratic form a -> Avg f^2 Pi"""
    ty = {}
    for m, L, lam, mu, terms in sqs: ty.setdefault((tuple(L), tuple(lam), tuple(mu), tuple(tuple(t[1:]) for t in terms)), []).append((F(m), [t[0] for t in terms]))
    return ty
def cert_vector(cert):
    tot = {}
    for (L, lam, mu, cl), sqs in tables(cert['squares']).items():
        r, c = C.used(L); rb, cb = C.blocks(r, lam), C.blocks(c, mu); orb = [C.orbit(x, rb, cb) for x in cl]
        den = 1
        for m, _ in sqs: den = den*m.denominator//__import__('math').gcd(den, m.denominator)
        ms = [int(m*den) for m, _ in sqs]
        subs = [s for k in range(len(L)+1) for s in combinations(L, k)]; part = {}
        for k in range(len(cl)):
            for l in range(k, len(cl)):
                w = sum(m*a[k]*a[l] for m, (_, a) in zip(ms, sqs))*(1 if k == l else 2)
                if not w: continue
                a, b = (k, l) if len(orb[l]) <= len(orb[k]) else (l, k)      # representative of a, whole orbit of b
                cnt = {}
                for m2 in orb[b]:
                    for s in subs:
                        rn, cn = {}, {}
                        key = tuple((rn.setdefault(x//N, len(rn)), cn.setdefault(x % N, len(cn))) for x in orb[a][0]+m2+s)
                        cnt[key] = cnt.get(key, 0)+1
                vec = {}
                for key, z in cnt.items(): add(vec, avg_mon(tuple(i*N+j for i, j in key)), z)
                add(part, vec, w*len(orb[a]))
        add(tot, {g: F(a)/den for g, a in part.items()}); log('  type', L, lam, mu, len(cl), 'terms done; monomial patterns', len(PAT))
    return tot
def target_vector(name):
    e = []                                       # P(t) = sum_k t^k e_k, e_k = (6-k)!/(6! k!) T(matching with k edges)
    for k in range(N+1):
        if k == 0: e.append({EMPTY: F(1)}); continue
        M = tuple(tuple(int(i == j) for j in range(k)) for i in range(k))
        e.append({g: F(a*factorial(N-k), factorial(N)*factorial(k)) for g, a in red(M).items()})
    u = {}
    for k in range(N+1):
        if name == 'chord': add(u, e[k], F(1 if k else 2, 2)-F(1, 2**k))
        elif k >= 2: add(u, e[k], F(k*(k-1), 2**(k-2)))
    return u
if __name__ == '__main__':
    G = [EMPTY]+C.multigraphs(7); rel = [[r.get(g, 0) for g in G] for r in C.small_n_relations(7)]
    p = 2**61-1; assert C.rank_mod(rel, p) == 4
    def in_span(vec):
        """exact: solve vec = combination of the 4 relations over Q by elimination"""
        A = [[F(x) for x in r] for r in rel]; v = [F(vec.get(g, 0)) for g in G]; assert set(vec) <= set(G)
        for i in range(4):
            c = next(c for c in range(len(G)) if A[i][c]); A[i] = [x/A[i][c] for x in A[i]]
            for k in range(4):
                if k != i and A[k][c]: f = A[k][c]; A[k] = [x-f*y for x, y in zip(A[k], A[i])]
            v = [x-v[c]*y for x, y in zip(v, A[i])]
        return sum(1 for x in v if x)
    good = True
    for name in ('chord', 'curv'):
        cert = json.load(open('%s/order6_%s.json' % (C.BASE, dict(chord='half', curv='curvature')[name]))); d = target_vector(name); T = dict(d)
        dbl = (1, 1, ((2,),)); add(d, {dbl: F(1, 36)}, -F(cert['eps'])); cv = cert_vector(cert); add(d, cv, -1)
        log(name, 'graphs on the target side', sum(1 for a in T.values() if a), '; nonzero coordinates of the difference before relations',
            sum(1 for a in d.values() if a), '; after removing the 4 relations:', in_span(d))
        good &= in_span(d) == 0
        add(d, {dbl: F(1, 10**9)}); log(name, 'control (difference disturbed by 1e-9 v): nonzero coordinates', in_span(d))
        good &= in_span(d) > 0
    log('RESULT: BOTH IDENTITIES HOLD' if good else 'FAILURE')
