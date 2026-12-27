"""Certified lower bound of  log per(A)/per(J) - (what is enough)  for all doubly stochastic A of one order n, 47 <= n <= 80 (statement and proof: part 12).

    python check.py 70                  one order
    python check.py 47 80               the orders 47 to 80
    python check.py 47 80 1/3           part 1 of 3 of the regions of each of these orders (the parts can run side by side)
    python check.py controls            damaged lists that must be refused

The bounds for the lines, the lengths of the columns and the entropy of a column, the search on intervals and the cover are the functions of
../orders81to99/check.py, which is not changed. New are two things: what is enough (enough.py), and heavy columns are looked at only up to the
squared length d* + e that they can have in the cell (Lemma 12.2).

Tables (public): limits.txt of near/ and far/, mu.py of far/, requirement_47_80.json of enough/, and the constants M_k of enough/small_H.py.
Arithmetic: see ../orders81to99/check.py and enough.py. Corners, the sums of lambda and the cover use fractions.
"""
import sys, os, json, math, time
from fractions import Fraction as Q
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import enough
C = enough.P11; GOAL, TOL, dn, up, dnv, upv = C.GOAL, C.TOL, C.dn, C.up, C.dnv, C.upv

def room(n, R, z, buckets, region, loss=0., more=0., every=False):
    """a lower bound of (11.13) for all matrices of order n in the cell z of the region R, and the number of intervals of d; None if no matrix is in the cell.
    The same steps as in part 11, with region.offset for what is enough and with the shorter range of the heavy columns. every: see enough.Region. loss, more: only for the controls"""
    (v1, v2), (h1, h2), c = R['v'], R['H'], R['c']; m1, m2 = z['m']; s1, s2 = map(Q, z['share']); pi, kap = z['pi'], z['kappa']; ds = c / n
    if m2:
        m2 = min(m2, int(Q(v2) * n / (Q(c) - 1))); s1 = max(s1, Q(m1) * (Q(c) - 1) / (n * Q(v2)))
        if m2 < m1 or s1 >= s2: return None, 0
    if not (0 <= pi <= 1 and kap >= 0 and n - m2 >= 5 and ds < 1 and (m2 or pi == 1) and (m1 or not m2)): raise ValueError('bad cell')
    if any(y[-1] < 0 for k in ('first0', 'new0', 'firstI') for x in z[k] for y in x): raise ValueError('a weight is negative')
    A0, B0 = C.rows(z['first0'], z['new0'], buckets, n - 1) if pi > 0 else C.rows([], [], [], 0); A1 = C.rows(z['firstI'], None, buckets, n - m2 - 1)[0] if pi < 1 else np.zeros((0, 4)); r1 = 1 - pi; b0, bI = z['beta_light'], z['beta_heavy']
    if (A1[:, 2] < .5).any(): raise ValueError('w >= 1/2 is needed')
    a = region.offset(kap, every)
    if a is None: return None, 0
    de = Q(c) / n - Q(1, n); e1 = float(max(Q(0), s1 * Q(v1) - m2 * de)) * (1 - 1e-15) if m2 else 0.; e2 = float(s2 * Q(v2) - m1 * de) * (1 + 1e-15) if m2 else 0.
    if m2 and e2 <= 0: return None, 0
    none = np.zeros((0, 5)); lines = lambda A, B, d1, d2, heavy: C.sums(d1, d2, heavy, A, B, float(n), ds * (1 + 1e-15), v2, m2 > 0, e1, e2, TOL, loss)
    slope = lambda b, d1, d2: upv(b * (d2 if b >= 0 else d1))
    def type0(d1, d2, heavy):
        if pi == 0: return 0 * d1
        g = lines(A0, B0, d1, d2, heavy); return dnv(dnv(np.where(g >= 0, dn(pi), up(pi)) * g) / n)
    def light(d1, d2):
        """(11.11) without a_0"""
        y = type0(d1, d2, False)
        if pi < 1: g = lines(A1, none, d1, d2, False); y = dnv(y + dnv(dnv(np.where(g >= 0, dn(r1), up(r1)) * g) / np.where(g >= 0, n - m1, n - m2)))
        return dnv(dnv(y - upv(kap * C.h_max(d2, n))) - slope(b0, d1, d2))
    def heavy(d1, d2):
        """(11.12) without a_1"""
        q = dn(dn(r1) - kap); return dnv(dnv(type0(d1, d2, True) + (dnv(q * C.h_min(d1, n)) if q >= 0 else dnv(q * C.h_max(d2, n)))) - slope(bI, d1, d2))
    a = Q(a + more); p = Q(pi); lg = lambda j: j * math.log1p(-1 / (j + 1)); Em = Q(math.fsum(lg(n - k) - lg(n - 1) for k in range(1, m2 + 1)) + 1e-10) if m2 else Q(0)
    S0 = sum((Q(r[1]) * Q(r[-1]) for r in A0.tolist() + B0.tolist()), Q(0)); S1 = sum((Q(r[1]) * Q(r[-1]) for r in A1.tolist()), Q(0)) / (n - m1 - 1); I1 = sum((Q(r[1]) * Q(r[-1]) / int(r[0]) for r in A1.tolist()), Q(0)); corners = []
    if S1 > I1: raise ValueError('sign of the cross term')
    for v in {Q(v1), Q(v2)}:
        for s in {s1, s2}:
            for m in {m1, m2}: S = s * v + Q(m, n); q = Q(0) if not m2 else Q(m2, n) if z['q'] == 0 else (m - S) / (n - m2); corners.append((p * S0 * v / (n - 1) + (1 - p) * (-Em + S1 * (v - S + q) - q * I1) + Q(b0) * (1 + v - S) + Q(bI) * S - a, n - m, m))
    D0 = C.grid(1 / n * (1 - 1e-15), ds * (1 + 1e-15), 24); y0 = light(*D0); tests = 24; y1 = np.zeros(1)
    if m2: D1 = C.grid(ds * (1 - 1e-15), min(1., (ds + e2) * (1 + 1e-14)), 20); y1 = heavy(*D1); tests += 20
    value = lambda a0, a1: float(min(x + k * Q(float(a0)) + m * Q(float(a1)) for x, k, m in corners)) - 1e-12; g0 = g1 = np.inf
    while True:
        r = value(y0.min(), y1.min())
        if r > GOAL or tests > 40000: return r, tests
        g0 = C.lowest(D0, y0, light, g0); g1 = C.lowest(D1, y1, heavy, g1) if m2 else 0.; spare = value(g0, g1) - GOAL
        if spare <= 0: return r, tests
        D0, y0, k = C.split(D0, y0, light, g0 - (.55 if m2 else .9) * spare / n); j = 0
        if m2: D1, y1, j = C.split(D1, y1, heavy, g1 - .35 * spare / m2)
        tests += k + j
        if k + j == 0: return r, tests

def load(n): return json.load(open(os.path.join(HERE, 'parameters', 'order_%d.json' % n)))
def order(n, i=1, k=1, P=None, loss=0., more=0., only=None):
    """part i of k of the regions of the order n, and the whole cover; only: at most this number of cells of a region"""
    t = time.time(); P = P or load(n); low = np.inf; where = ''; tests = bad = cells = 0
    for R in P['regions'][i - 1::k]:
        g = enough.Region(n, R['v'], *R['H'])
        for z in R['cells'][:only]:
            if z['m'][1] == 0 and tuple(z['share']) != (0, 0): raise ValueError('share of a cell without heavy columns')
            y, x = room(n, R, z, P['buckets'], g, loss, more); tests += x; cells += 1
            if y is not None and y <= 0: y, x = room(n, R, z, P['buckets'], g, loss, more, True); tests += x
            if y is None: continue
            bad += not y > 0
            if y < low: low = y; where = 'v %s, H %s, m %s, share %s' % (R['v'], R['H'], z['m'], z['share'])
    gap = C.cover_gap(n, P); ok = gap is None and not bad
    print('order %d, part %d of %d: %s, %d cells, smallest bound %.6f, %d intervals, cover %s, %.0f s' % (n, i, k, 'CERTIFIED' if ok else 'REFUSED (%d cells not positive, the worst: %s)' % (bad, where) if bad else 'REFUSED', cells, low, tests, gap or 'complete', time.time() - t), flush=True)
    return ok, cells
def controls():
    n = 70; r = []; S = dict(i=5, k=20)
    print('0. the list as it is, some regions: must be certified'); good = order(n, **S)[0]
    print('1. one cell is left out: must be refused'); P = load(n); k = max(range(len(P['regions'])), key=lambda i: len(P['regions'][i]['cells'])); del P['regions'][k]['cells'][3]; r.append(order(n, P=P, only=1, **S)[0])
    print('2. one region is left out: must be refused'); P = load(n); del P['regions'][len(P['regions']) // 2]; r.append(order(n, P=P, only=1, **S)[0])
    print('3. the list of order 70 for order 64: must be refused'); r.append(order(64, P=load(n), **S)[0])
    print('4. every new line is made smaller by .001: must be refused'); r.append(order(n, loss=.001, **S)[0])
    print('5. .02 more is needed: must be refused'); r.append(order(n, more=.02, **S)[0])
    print('6. a negative weight: must be refused'); P = load(n); z = [z for R in P['regions'][S['i'] - 1::S['k']] for z in R['cells'] if z['pi'] == 1][0]; z['new0'][-1][0][3] *= -1
    try: r.append(order(n, P=P, **S)[0])
    except ValueError as x: print('REFUSED:', x); r.append(False)
    print('controls as expected:', good and not any(r)); return good and not any(r)
if __name__ == '__main__':
    a = sys.argv[1:]
    if not a: sys.exit(__doc__)
    if a[0] == 'controls': sys.exit(0 if controls() else 1)
    i, k = map(int, a.pop().split('/')) if '/' in a[-1] else (1, 1); x = [order(n, i, k) for n in range(int(a[0]), int(a[-1]) + 1)]
    print('part %d of %d: %d orders, %d cells, all certified: %s' % (i, k, len(x), sum(y[1] for y in x), all(y[0] for y in x))); sys.exit(0 if all(y[0] for y in x) else 1)
