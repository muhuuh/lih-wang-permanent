"""Certified lower bound of  log per(A)/per(J) - need(n, H(A))  for all doubly stochastic A of the orders n1..n2 (statement and proof: part 10).

    python check.py 200 210             check the orders 200 to 210, one line per block
    python check.py all 1/8             check part 1 of 8 of all blocks (parts can run side by side)
    python check.py list                show the blocks and that they cover every order without a gap
    python check.py controls            runs that must be refused, and one that must pass with a wrong constant

Tables (public): limits.txt of near/ and far/, need.txt and requirement.json of enough/, see TABLES below.
Doubles; after every operation the result is moved by 2^-50 of its size in the safe direction. Corners and the cover use fractions.
"""
import sys, os, json, math, time
from fractions import Fraction as Q
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = os.environ.get('LW_TABLES', os.path.join(HERE, '..'))
E = 2.0 ** -50
up = lambda x: x + np.abs(x) * E + 1e-300
dn = lambda x: x - np.abs(x) * E - 1e-300

# ---------------------------------------------------------------- tables
def table(*p): return {int(z.split()[0]): float(z.split()[1]) for z in open(os.path.join(TABLES, *p)) if z.strip() and z[0] != '#'}
V1, H1 = table('near', 'limits.txt'), table('far', 'limits.txt')
_r = json.load(open(os.path.join(TABLES, 'enough', 'requirement.json'))); CELLS = _r['cells']; REQ = {int(k): x for k, x in _r['R'].items()}
LAST = [float(x) for x in open(os.path.join(TABLES, 'enough', 'need.txt')).read().split('\n1000+')[1].split()]
v_near = lambda n: V1[n] if n <= 1000 else .408
h_far = lambda n: H1[n] if n <= 1000 else 1.454
def need_line(n, v2, h1, h2, kap):
    """a with a + kap H >= need(n,H) for all H in [h1, min(h2,H_1(n))] that occur for v > V_1(n)"""
    h1 = max(h1, v_near(n) / 2); h2 = min(h2, h_far(n)); seen = h1; a = -9.
    if h2 <= h1: return a
    if n <= 1000:                                                 # linear on each cell, values at both ends given
        for x, y, r in zip(CELLS, CELLS[1:], REQ[n]):
            if y <= h1 or x >= h2: continue
            if r is None or x > seen: raise ValueError('need is not known on [%g,%g]' % (h1, h2))
            seen = y
            for H in (max(x, h1), min(y, h2)): a = max(a, r[0] + (H - x) / (y - x) * (r[1] - r[0]) - kap * H)
    else:                                                         # need(n,H) <= need(K) for H <= K = .05 (i+2); or c H with the constant c of Proposition 3
        c = .599 if v2 <= .45 else .607 if v2 <= .5 else .615 if v2 <= .55 else .6221
        for i in range(len(LAST) - 1):
            x, y = .05 * (i + 1), .05 * (i + 2)
            if y <= h1 or x >= h2: continue
            if x > seen + 1e-9: raise ValueError('need is not known')
            seen = y; X, Y = max(x, h1), min(y, h2); s = LAST[i + 1] - kap * X
            if X >= .2: s = min(s, max((c - kap) * X, (c - kap) * Y))
            a = max(a, s)
    if seen < h2: raise ValueError('need is not known up to H_1')
    return a + 1e-9

# ---------------------------------------------------------------- one column
def psi_low(l, F):
    """psi_l(F) = -log(1+x) - l log(1-x/l), x = l/(l+1) sqrt F, rounded down (psi rises in F, psi >= 0)"""
    x = np.maximum(dn(dn(l / (l + 1)) * dn(np.sqrt(np.maximum(F, 0.)))), 0.)
    return np.maximum(dn(dn(l * dn(-np.log1p(-np.maximum(dn(x / l), 0.)))) - up(np.log1p(x))), 0.)
def R_low(d1, d2, l, lam, w, kf=1.):
    """R_l(d; lam, w), rounded down, valid for all d in [d1,d2]. d1, d2: columns of intervals, l, lam, w: rows of lines. kf = 1 (other values: control)"""
    A = 1 / l; q = dn(dn(1 - up(A)) * dn(1 - up(2 * A)))
    D = up(up(up(1 + up(A)) * d2) / q); B = up(up(up(up(4 * up(A)) + up(2 * up(up(A * A) * up(A)))) * up(1 - d1)) / q)
    K = up(up(1 + D) + B) * kf; L = up(up(up(up(1 + D) * w) * w) + up(B * w)) * kf; T = up(up(2 * up(1 - w)) * d2)
    f = np.maximum(dn(d1 - up(up(1 - d1) / l)), 0.); c = np.minimum(np.maximum(T / (K - L), f), 1.)          # c: any number in [f,1]
    g1 = lambda F: up(lam * up(K * F)); g2 = lambda F: up(lam * up(up(L * F) + T)); pc = psi_low(l, c)
    first = np.minimum(dn(psi_low(l, f) - g1(f)), dn(pc - g1(c)))                                             # [f,c]: first line
    second = np.minimum(dn(pc - g2(c)), dn(psi_low(l, np.ones_like(f)) - g2(1.)))                             # [c,1]: second line
    return np.where(c >= 1, first, np.where(c <= f, second, np.minimum(first, second)))
def total_low(d1, d2, X, kf):
    """sum over the levels, rounded down"""
    l, cnt, lam, w, t = X; c = cnt * t; R = R_low(d1[:, None], d2[:, None], l[None], lam[None], w[None], kf); y = np.where(R >= 0, dn(c), up(c)) * R
    return dn(y.sum(1) - (len(l) + 5) * 2. ** -51 * np.abs(y).sum(1))
def phi(x, side):
    """phi(x) = x+(1-x)log(1-x), rounded up (side 1) or down (side -1)"""
    r = up if side > 0 else dn; s = dn if side > 0 else up; z = np.minimum(x, 1 - 1e-16)
    return np.where(x >= 1, r(np.ones_like(x)), r(x - s(s(1 - z) * s(-np.log1p(-z)))))
def n_phi(n): t = (n - 1) * -math.log1p(-1 / n); return 1 - t - 1e-14, 1 - t + 1e-14
def h_max(d, n):
    a = up(up(1 / n) + up(np.sqrt(up(up(1 - dn(1 / n)) * np.maximum(up(d - dn(1 / n)), 0.))))); b = up(up(1 - np.minimum(a, 1.)) / (n - 1))
    return np.where(a >= 1, up(1 - n_phi(n)[0]), up(up(phi(a, 1) + up((n - 1) * phi(b, 1))) - n_phi(n)[0]))
def h_min(d, n): return np.maximum(dn(dn(phi(d, -1) / d) - n_phi(n)[1]), 0.)

# ---------------------------------------------------------------- one cell
def levels(lines, nref, buckets, n1, top):
    """lines per bucket of levels -> arrays level, count, lam, w, weight for the levels 3..top. Bucket b starts at the level ceil(buckets[b] n1/nref). Up to 1.5 % (from order 400: 3 %) neighbouring levels are counted with the smallest one"""
    first = [3]
    for b in range(1, len(lines)): first.append(max(first[-1], -((-buckets[b] * n1) // nref)))
    first.append(top + 1); out = []; eta = .015 if n1 < 400 else .03
    for b, mix in enumerate(lines):
        mix = [z for z in mix if z[2] > 0]; s = sum(z[2] for z in mix); l = first[b]; hi = min(first[b + 1] - 1, top)
        if any(z[0] < 0 or not 0 <= z[1] < 1 for z in mix): raise ValueError('bad line')
        while l <= hi:
            r = min(hi, max(l, int(l * (1 + eta)))); out += [(l, r - l + 1, z[0], z[1], z[2] / s * (1 - 1e-12)) for z in mix]; l = r + 1
    return np.array(out, float).T
def sums(X):
    s = sum((Q(c) * Q(x) * Q(t) for _, c, x, _, t in X.T.tolist()), Q(0)); i = math.fsum(math.fsum(1 / k for k in range(int(l), int(l + c))) * x * t for l, c, x, _, t in X.T.tolist())
    return s, Q(i * (1 + 1e-10))
def minimum(f, a, b, tol, parts):
    """lower bound of the minimum over [a,b] of a function given by f(d1,d2) <= its values on [d1,d2]; intervals are halved until the bound is within tol of a computed value"""
    x0 = .9 * a; e = x0 + (a - x0) * ((b - x0) / (a - x0)) ** np.linspace(0, 1, parts + 1); e[0] = a; e[-1] = b; d1, d2 = e[:-1], e[1:]; best = np.inf; hi = f(e, e).min(); tests = 0
    while len(d1):
        y = f(d1, d2); tests += len(d1); ok = (y >= hi - tol) | (d2 - d1 < 1e-7 * d1); best = min(best, y[ok].min(initial=np.inf)); d1, d2 = d1[~ok], d2[~ok]
        if len(d1): c = (d1 + d2) / 2; hi = min(hi, f(c, c).min()); d1, d2 = np.r_[d1, c], np.r_[c, d2]
    return best, tests
def m_range(z, n1, n2):
    if 'm' in z: return tuple(z['m'])
    return max(1, math.ceil(Q(z['mu'][0]) * n1)), math.ceil(Q(z['mu'][1]) * n2) - 1
def room(n1, n2, R, z, P, kf=1.):
    """the certified number for all matrices of the orders n1..n2 in cell z of region R; None if no matrix is in the cell"""
    (v1, v2), (h1, h2), c = R['v'], R['H'], R['c']; m1, m2 = m_range(z, n1, n2); s1, s2 = map(Q, z['share']); pi, kap = z['pi'], z['kappa']; ds = c / n1
    if m2:
        m2 = min(m2, int(Q(v2) * n1 / (Q(c) - 1))); s1 = max(s1, Q(m1) * (Q(c) - 1) / (n1 * Q(v2)))
        if m2 < m1 or s1 >= s2: return None, 0
    if not (0 <= pi <= 1 and kap >= 0 and n1 - m2 >= 5 and ds < 1 and (m2 or pi == 1) and (m1 or not m2)): raise ValueError('bad cell')
    none = np.zeros((5, 0)); X0 = levels(z['first0'], P['nref'], P['buckets'], n1, n1 - 1) if pi > 0 else none; X1 = levels(z['firstI'], P['nref'], P['buckets'], n1, n1 - m2 - 1) if pi < 1 else none
    if pi < 1 and (X1[3][X1[2] > 0] < .5).any(): raise ValueError('w >= 1/2 is needed')
    r1 = 1 - pi; b0, bI = z['beta_light'], z['beta_heavy']; slope = lambda b, d1, d2: up(b * (d2 if b >= 0 else d1))
    def type0(d1, d2): g = total_low(d1, d2, X0, kf) if pi > 0 else 0 * d1; return dn(dn(np.where(g >= 0, dn(pi), up(pi)) * g) / np.where(g >= 0, n2, n1))
    def light(d1, d2):
        y = type0(d1, d2)
        if pi < 1: g = total_low(d1, d2, X1, kf); y = dn(y + dn(dn(np.where(g >= 0, dn(r1), up(r1)) * g) / np.where(g >= 0, n2 - m1, n1 - m2)))
        return dn(dn(y - up(kap * h_max(d2, n2))) - slope(b0, d1, d2))
    def heavy(d1, d2):
        c = dn(dn(r1) - kap); return dn(dn(type0(d1, d2) + (dn(c * h_min(d1, n1)) if c >= 0 else dn(c * h_max(d2, n2)))) - slope(bI, d1, d2))
    aO, k1 = minimum(light, 1 / n2 * (1 - 1e-15), ds * (1 + 1e-15), .12 * z['tol'] / n1, 60); aI, k2 = minimum(heavy, ds * (1 - 1e-15), 1., .12 * z['tol'] / m2, 50) if m2 else (0., 0)
    a = Q(max(need_line(n, v2, h1, h2, kap) for n in range(n1, n2 + 1))); aO, aI, b0, bI, p = Q(float(aO)), Q(float(aI)), Q(b0), Q(bI), Q(pi)
    lg = lambda j: j * math.log1p(-1 / (j + 1)); Em = Q(math.fsum(lg(n1 - k) - lg(n1 - 1) for k in range(1, m2 + 1)) + 1e-10) if m2 else Q(0)
    S0 = sums(X0)[0]; S1, I1 = sums(X1); S1 = S1 / (n2 - m1 - 1); out = []
    if S1 > I1: raise ValueError('sign of the cross term')
    for v in {Q(v1), Q(v2)}:
        for s in {s1, s2}:
            for m in {m1, m2}:
                for u in {Q(1, n1), Q(1, n2)}:                    # affine in each of v, share, m, n, u = 1/n
                    S = s * v + m * u; q = Q(0) if not m2 else Q(m2, n1) if z['q'] == 0 else (m - S) / (n1 - m2)
                    out.append(p * S0 * v / (n2 - 1) + (1 - p) * (-Em + S1 * (v - S + q) - q * I1) + min((n1 - m) * aO, (n2 - m) * aO) + b0 * (1 + v - S) + m * aI + bI * S - a)
    return float(min(out)) - 1e-12, k1 + k2

# ---------------------------------------------------------------- the cover
def region_gap(n1, n2, R):
    c = Q(R['c']); v1, v2 = map(Q, R['v']); C = [(m_range(z, n1, n2), z['share']) for z in R['cells']]
    if not any(M == (0, 0) for M, _ in C): return 'm = 0'
    for m in range(1, int(v2 * n1 / (c - 1)) + 1):
        lo = Q(m) * (c - 1) / (n1 * v2); hi = min(Q(1), Q(m) * (1 - Q(1, n2)) / v1)
        for s in sorted(s for M, s in C if M[0] <= m <= M[1]):
            if Q(s[0]) <= lo: lo = max(lo, Q(s[1]))
        if lo < hi: return 'm = %d, share %.4f' % (m, float(lo))
def cover_gap(n1, n2, P, vlo):
    """None if every matrix of the orders n1..n2 with v >= vlo and H < H_1(n) lies in a cell"""
    top = max(h_far(n) for n in range(n1, n2 + 1)); G = [(R, region_gap(n1, n2, R)) for R in P['regions']]; ve = sorted({x for R in P['regions'] for x in R['v']}); he = sorted({x for R in P['regions'] for x in R['H']})
    if ve[0] > vlo or ve[-1] < 2 * top or he[0] > vlo / 2 or he[-1] < top: return 'range of v or H'
    for a, b in zip(ve, ve[1:]):
        for x, y in zip(he, he[1:]):
            if b <= vlo or y < a / 2 or x >= top: continue        # H >= v/2
            hit = [g for R, g in G if R['v'][0] <= a and b <= R['v'][1] and R['H'][0] <= x and y <= R['H'][1]]
            if not hit or all(hit): return 'v %g to %g, H %g to %g: %s' % (a, b, x, y, hit[:1])
def block(n1, n2, name, kf=1., drop=None, vlo=None, P=None):
    t = time.time(); P = P or json.load(open(os.path.join(HERE, 'parameters', name))); vlo = vlo or min(v_near(n) for n in range(n1, n2 + 1))
    if drop is not None: R = P['regions'][drop[0]]; R['cells'] = R['cells'][:drop[1]] + R['cells'][drop[1] + 1:]
    low = np.inf; cells = tests = bad = 0
    for R in P['regions']:
        for z in R['cells']:
            y, k = room(n1, n2, R, z, P, kf); tests += k; cells += 1
            if y is not None: low = min(low, y); bad += not y > 0
    gap = cover_gap(n1, n2, P, vlo); ok = gap is None and bad == 0
    print('orders %d to %d, v >= %.3f: %s, smallest room %.5f, %d cells, %d interval tests, cover %s, %s, %.1f s' % (n1, n2, vlo, 'CERTIFIED' if ok else 'REFUSED (%d cells)' % bad, low, cells, tests, gap or 'complete', name, time.time() - t), flush=True)
    return ok
def blocks():
    o = []
    for a, b, w, name in json.load(open(os.path.join(HERE, 'parameters', 'index.json'))): o += [(n, min(b, n + w - 1), name) for n in range(a, b + 1, w)]
    return o
if __name__ == '__main__':
    a = sys.argv[1:]; B = blocks()
    if a[0] == 'list':
        for x in json.load(open(os.path.join(HERE, 'parameters', 'index.json'))): print(x)
        print('no gap:', all(p[1] + 1 == q[0] for p, q in zip(B, B[1:])), 'orders', B[0][0], 'to', B[-1][1], len(B), 'blocks')
    elif a[0] == 'all': i, k = map(int, a[1].split('/')); r = [block(*b) for b in B[i - 1::k]]; print('part %d of %d: %d blocks, all certified: %s' % (i, k, len(r), all(r)))
    elif a[0] == 'controls':
        b = next(b for b in B if b[0] <= 200 <= b[1]); print('1. a cell is left out: must be refused'); r1 = block(*b, drop=(3, 5)); lo = B[0]; n = lo[0]
        print('2. an order for which the parameters were not made, 20 % lower: must be refused'); r2 = block(int(.8 * b[0]), int(.8 * b[0]), b[2], vlo=.40)
        print('3. the same with K 10 % too large: must be refused'); r3 = block(*b, kf=1.1)
        print('controls as expected:', not r1 and not r2 and not r3)
    else:
        n, m = int(a[0]), int(a[-1] if len(a) > 1 else a[0]); r = [block(max(b[0], n), min(b[1], m), b[2]) for b in B if b[0] <= m and b[1] >= n]; print('%d blocks, all certified: %s' % (len(r), all(r)))
