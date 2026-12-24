"""Exact check of the certificates for the terms up to degree eight (part5_near_J.md, 5.3).

    python identity.py 12,13,14        (any orders n >= 12)

For every order n and its seven files: the identity (2) holds, all coefficients compared
as fractions; all Gram matrices are positive definite; the remainder is below the margin
that the file allows; the weights are those of Lemma 5.1. The files n40up_j*.json.gz are
for all n >= 40 and can be checked at each of these orders, also at very large ones. For order 12 the program also
checks the additional file, and it changes single entries of the certificate, which must
break the identity.
"""

import sys, time
from graph_sums import *
import graph_sums
from math import lcm
T0 = time.time()
GID = {}
GL = []
PD = {}
_m = {}


def gid(G):
    G = norm(G)
    if G not in GID:
        GID[G] = len(GL)
        GL.append(G)
    return GID[G]


def mlist(a, b, i):
    if (a, b, i) not in _m:
        _m[a, b, i] = [(sum((1 for y, x in enumerate(m) if x is not None and y < i and (x < i))),
            (0,) + tuple((None if x is None else x + 1 for x in m))) for m in matchings(a, b)]
    return _m[a, b, i]


def pairdata(g, h, i, j):
    k = (g, h, i, j)
    if k not in PD:
        o = {}
        for p, mr in mlist(len(g) - 1, len(h) - 1, i):
            for q, mc in mlist(len(g[0]) - 1, len(h[0]) - 1, j):
                G = overlay(g, h, mr, mc)
                for t in (0, 1):
                    if t:
                        G[0][0] += 1
                    z = gid(G) * 9 + 3 * p + q
                    o[z] = o.get(z, 0) + 1
        PD[k] = (tuple(o.keys()), tuple(o.values()))
    return PD[k]


# norm() drops nothing: empty rows and columns stay, so the factors n-q are right for every n
def check2(e, d, change=None):
    n = e.n
    x = F(1, n)
    x0, x1, dl = (F(d['x0']), F(d['x1']), d['dl'])
    assert x0 <= x <= x1 and (dl == 0) == (x0 == x1) and (n >= 8)
    z_ = (x - x0) / (x1 - x0) if dl else F(0)
    be = [comb(dl, j) * z_ ** j * (1 - z_) ** (dl - j) for j in range(dl + 1)]
    v0 = F(d['v0'])
    w = [F(z) for z in d['w']]
    a0 = F(d['a0'])
    b4, b6, b8 = (F(z) for z in d['b'][:3])
    cv = F(d['b'][3]) if len(d['b']) > 3 else F(0)
    rem = {}
    eps = F(0)
    D = prod(((1 - q * x) ** k for q, k in DD.items()))
    for kind, g, s, L in d['R']:
        c = sum((F(z) * x ** i for i, z in enumerate(L))) / x ** s / D
        g = tuple(map(tuple, g))
        E = sum(map(sum, g))
        assert all((sum(r) >= 2 for r in g)) and all((sum(r) >= 2 for r in zip(*g)))
        t = {canon(norm(g)): c * x ** E}
        if kind == 'v':
            t = {k: z * x ** 2 for k, z in times_p2(e, t).items()}
            E += 2
        else:
            assert kind == 'g'
        assert E >= 4
        eps += abs(c) * v0 ** ((E - 4) // 2)
        addto(rem, t)
    psd = True
    sq = {}
    for nb, bl in enumerate(d['blocks']):
        i, j = (bl['i'], bl['j'])
        L = len(bl['flags'])
        Ms = {}
        for z, a, b, q in bl['Q']:
            Ms.setdefault(z, {})[a, b] = q
        assert set(Ms) <= set(range(dl + 1)) and all((o % 2 for o in bl['ord']))
        M = [[F(0)] * L for _ in range(L)]
        for z, Qm in Ms.items():
            use = sorted({s for k in Qm for s in k})
            assert all((a <= b for a, b in Qm))
            A = [[Qm.get((min(a, b), max(a, b)), 0) for b in use] for a in use]
            psd = psd and pd(A)
            for (a, b), q in Qm.items():
                if change == (nb, a, b):
                    q += 1
                M[a][b] += be[z] * q
                if a != b:
                    M[b][a] += be[z] * q
        pi = (prod((1 - q * x for q in range(i, 2 * i)))
            if i else 1) * (prod((1 - q * x for q in range(j, 2 * j))) if j else 1) / prod((1 - q * x
            for q in range(1, 8)))
        assert pi > 0
        tt = [flag_reduce(e, tuple(map(tuple, f)), i, j) for f in bl['flags']]
        U = [F(2) ** bl['E2'][a] for a in range(L)]
        S = {}
        for a in range(L):
            for b in range(L):
                c = M[a][b]
                if not c:
                    continue
                c = c * U[a] * U[b] * x ** ((bl['ord'][a] + bl['ord'][b]) // 2)
                for g, p in tt[a].items():
                    for h, q in tt[b].items():
                        k = (g, h) if g <= h else (h, g)
                        S[k] = S.get(k, 0) + c * p * q
        S = {k: c for k, c in S.items() if c}
        den = lcm(*(F(c).denominator for c in S.values())) if S else 1
        cr, cc = (jcoef(n - 1, i) + [0, 0], jcoef(n - 1, j) + [0, 0])
        dn = lcm(*(F(p * q).denominator for p in cr[:3] for q in cc[:3]))
        W = [int(p * q * dn) for p in cr[:3] for q in cc[:3]]
        raw = [{} for _ in range(9)]
        tot = {}
        for (g, h), c in S.items():
            c = int(c * den)
            ks, vs = pairdata(g, h, i, j)
            for z, m in zip(ks, vs):
                tot[z] = tot.get(z, 0) + c * m
        g_ = {}
        for z, c in tot.items():
            y = W[z % 9]
            if y and c:
                g_[z // 9] = g_.get(z // 9, 0) + y * c
        t = {}
        for G, c in g_.items():
            if c:
                addto(t, e.red(GL[G]), c)
        f = pi / F(2) ** d['SH'] / n ** 2 / den / dn
        t = {k: z * f for k, z in t.items() if z}
        if bl['mode'] in 'uv':
            t = {k: z * x ** 2 for k, z in times_p2(e, t).items()}
        elif bl['mode'] == 'w':
            t1 = {k: z * x ** 2 for k, z in times_p2(e, t).items()}
            t2 = {k: z * x ** 2 for k, z in times_p2(e, t1).items()}
            t = {}
            addto(t, t1, v0)
            addto(t, t2, -1)
        else:
            assert bl['mode'] == 'a'
        addto(sq, t)
    lhs = {}
    for k in range(2, 9):
        addto(lhs, e.red([[int(p == q) for q in range(k)] for p in range(k)]), w[k - 2] * F(1,
            prod(range(n - k + 1, n + 1)) * factorial(k)))
    p2 = times_p2(e, {(): 1})
    addto(lhs, p2, -a0 * x ** 2)
    addto(lhs, times_p2(e, p2), -cv * x ** 4)
    for b, m in ((b4, 2), (b6, 3), (b8, 4)):
        if b:
            addto(lhs, powertrace(e, m), -b * x ** (2 * m))
    lhs = {k: z * x ** 2 for k, z in times_p2(e, lhs).items()}
    diff = dict(lhs)
    addto(diff, sq, -1)
    addto(diff, rem, -1)
    bad = sum((1 for z in diff.values() if z))
    return dict(ok=bad == 0 and psd and (F(d['a']) <= a0 - eps), bad=bad, num=len(diff), psd=psd, eps=eps,
        a_ok=F(d['a']) <= a0 - eps, a=F(d['a']), v0=v0, w=w)


def files(n):
    p = 'n%d' % n if n < 40 else 'n40up'
    return ['certificates/%s_j%d.json.gz' % (p, j) for j in range(7)]


if __name__ == '__main__':
    for n in map(int, sys.argv[1].split(',')):
        e = Eng(n)
        e.memo_p2 = {}
        graph_sums.flag_reduce.__defaults__[0].clear()
        al = []
        good = True
        vm = F(9)
        if n == 12:
            d = load('certificates/n12_wide_j6.json.gz')
            r = check2(e, d)
            print('additional file for order 12: identity and margins', r['ok'], r['bad'], r['num'],
                float(r['eps']), f'{time.time() - T0:.0f}s', flush=True)
            for ch in ((3, 0, 1), (6, 2, 5), (9, 0, 0)):
                r = check2(e, d, ch)
                print('   control, one entry changed by 1 in block', ch, 'identity', r['bad'] == 0, 'wrong',
                    r['bad'], f'{time.time() - T0:.0f}s', flush=True)
        for j, fn in enumerate(files(n)):
            d = load(fn)
            r = check2(e, d)
            wj = [sum((F(comb(j, i), comb(6, i) * 2 ** i) for i in range(k - 1)), F(0)) for k in range(2, 9)]
            good = good and r['ok'] and (r['w'] == wj) and all((F(z) >= 0 for z in d['b']))
            al.append(r['a'])
            vm = min(vm, r['v0'])
            if not r['ok'] or r['w'] != wj:
                print('   PROBLEM', fn, r['bad'], r['psd'], r['a_ok'], r['w'] == wj, flush=True)
        dd = [((7 - j) * (al[j] if j < 7 else 0) + F(j, 2) * (al[j - 1] if j else 0)) / 7 for j in range(8)]
        print('n', n, 'seven files: identity, positive definite, a <= a0-eps, weights:', good, '| v <=', vm,
            '| a', [float(z) for z in al], '| L(n) = min d_j', float(min(dd)), f'{time.time() - T0:.0f}s',
            flush=True)
        assert good
    print('ALL CERTIFICATES HOLD')
