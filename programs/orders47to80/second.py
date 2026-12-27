"""Second program for part 12: a certified lower bound of  log per(A)/per(J) - (what is enough)  for all doubly stochastic A of one order n, 47 <= n <= 80.

    python second.py 70                 one order
    python second.py 47 80              the orders 47 to 80
    python second.py 47 80 1/3          part 1 of 3 of the regions of each of these orders (the parts can run side by side)
    python second.py controls           damaged lists that must be refused

The bounds for the cells and the cover are the functions of ../orders81to99/second.py, which is not changed (it looks at heavy columns only up to
the length of Lemma 12.2 already). New is what is enough: second_enough.py. Both programs of part 12 read the same parameters and the same certificates.
The table requirement_47_80.json is not used here.

A line a + kappa H that reaches what is enough is found like this: the interval of v is cut into parts and the interval of H into pieces [p,q]; for
each of them a = (smallest bound at H = q) - kappa p; the piece with the largest a is halved until kappa (q-p) is small. If a cell is not positive, the
next one of four steps with more bounds and finer pieces is tried.
Arithmetic: see ../orders81to99/second.py and second_enough.py.
"""
import os, sys, json, time, heapq, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import second_enough as N
_p = importlib.util.spec_from_file_location('part11_second', os.path.join(HERE, '..', 'orders81to99', 'second.py')); C = importlib.util.module_from_spec(_p); sys.modules['part11_second'] = C; _p.loader.exec_module(C)
_v = {}
def value(kind, n, a, b, p, q):
    """what is enough for v in [a,b], H in [p,q], by one of the bounds: near = Lemma 11.11, joint = Proposition 12.8, far, mixed = Proposition 12.13"""
    k = (kind, n, a, b, q) if kind != 'near' else (kind, n, a, b, p, q)
    if k not in _v:
        x = C.near0(n, a, b, p, q, cut=1) if kind == 'near' else N.need_joint(n, a, b, q) if kind == 'joint' else N.need_far(n, a, b, q, kind == 'mixed'); _v[k] = 99. if x is None else x
    return _v[k]
def offset(n, V, h1, h2, kap, kinds, parts, tol):
    """a with a + kap H >= what is enough for every matrix with v in V, h1 <= H <= h2, H < H_1; None if there is no matrix"""
    hi = min(h2, C.H1[n]); hp = []
    def push(a, b, x, y, d):
        p, q = max(x, a / 2 * (1 - 1e-14)), min(y, hi)                              # H >= v/2
        if p < q: heapq.heappush(hp, (-(min(value(k, n, a, b, p, q) for k in kinds) - kap * p), a, b, x, y, d))
    for i in range(parts):
        a, b = V[0] + (V[1] - V[0]) * i / parts, V[0] + (V[1] - V[0]) * (i + 1) / parts
        for j in range(4): push(a * (1 - 1e-14), b * (1 + 1e-14), h1 + (h2 - h1) * j / 4, h1 + (h2 - h1) * (j + 1) / 4, 0)
    while hp:
        z, a, b, x, y, d = hp[0]
        if kap * (min(y, hi) - max(x, a / 2)) < tol or d >= 9: return -z + 1e-10
        heapq.heappop(hp); m = (x + y) / 2; push(a, b, x, m, d + 1); push(a, b, m, y, d + 1)
    return None
STEPS = ((('near', 'joint', 'far'), 6, 1.5e-3), (('near', 'joint', 'far'), 6, 2e-4), (('near', 'joint', 'mixed'), 6, 2e-4), (('near', 'joint', 'mixed'), 16, 1e-4))
def cell(n, z, buckets, loss=1., more=0., goal=1e-4):
    """(lower bound of (11.13) over the cell, number of intervals)"""
    best = -9.; tests = 0
    for kinds, parts, tol in STEPS:
        a = offset(n, tuple(map(float, z['v'])), *map(float, z['H']), float(z['kappa']), kinds, parts, tol)
        if a is None: return 9., tests
        C.offset = lambda *x, **k: a + more                                       # C.cell asks for the line here
        y, k = C.cell(n, z, buckets, None, loss, 0., goal); tests += k; best = max(best, y)
        if best > goal: break
    return best, tests
def load(n):
    """the list of the order n; every cell gets the v, H, c of its region"""
    P = json.load(open(os.path.join(HERE, 'parameters', 'order_%d.json' % n))); assert P['order'] == n
    for r in P['regions']:
        for z in r['cells']: z.update(v=r['v'], H=r['H'], c=r['c'])
    return P['regions'], P['buckets'] + [n]
def order(n, i=1, k=1, data=None, loss=1., more=0., only=None):
    """part i of k of the regions of the order n, and the whole cover; only: at most this number of cells of a region"""
    t = time.time(); R, br = data or load(n); bad = C.cover(n, R) + [('share of a cell without heavy columns',) for r in R for z in r['cells'] if z['m'][1] == 0 and tuple(z['share']) != (0, 0)]
    o = [cell(n, z, br, loss, more) for r in R[i - 1::k] for z in r['cells'][:only]]; neg = sum(not x[0] > 0 for x in o); ok = not bad and not neg; _v.clear()
    print('order %d, part %d of %d: %s, %d cells, smallest bound %.6f, %d intervals, cover %s, %.0f s' % (n, i, k, 'CERTIFIED' if ok else 'REFUSED (%d cells not positive)' % neg, len(o), min(x[0] for x in o), sum(x[1] for x in o), 'complete' if not bad else 'NOT COMPLETE %s' % (bad[0],), time.time() - t), flush=True)
    return ok, len(o)
def controls():
    n = 70; r = []; S = dict(i=5, k=20)
    print('0. the list as it is, some regions: must be certified'); good = order(n, **S)[0]
    print('1. one cell is left out: must be refused'); R, br = load(n); k = max(range(len(R)), key=lambda i: len(R[i]['cells'])); del R[k]['cells'][len(R[k]['cells']) // 2]; r.append(order(n, data=(R, br), only=1, **S)[0])
    print('2. one region is left out: must be refused'); R, br = load(n); del R[len(R) // 2]; r.append(order(n, data=(R, br), only=1, **S)[0])
    print('3. the list of order 70 for order 64: must be refused'); R, br = load(n); br = [x for x in br if x < 64] + [64]
    for z in (z for q in R for z in q['cells']):
        for key in ('first0', 'new0', 'firstI'): z[key] = z[key][:len(br) - 1]
    r.append(order(64, data=(R, br), only=4, **S)[0])
    print('4. every lambda is 3 % larger than in the gain: must be refused'); r.append(order(n, loss=1.03, only=6, **S)[0])
    print('5. .02 more is needed: must be refused'); r.append(order(n, more=.02, only=6, **S)[0])
    print('6. a weight is negative: must be refused'); R, br = load(n); z = R[S['i'] - 1]['cells'][0]; z['new0'][-1][0][3] *= -1
    try: r.append(order(n, data=(R, br), only=1, **S)[0])
    except AssertionError: print('REFUSED: a line is not allowed'); r.append(False)
    print('controls as expected:', good and not any(r)); return good and not any(r)
if __name__ == '__main__':
    a = sys.argv[1:]
    if not a: sys.exit(__doc__)
    if a[0] == 'controls': sys.exit(0 if controls() else 1)
    i, k = map(int, a.pop().split('/')) if '/' in a[-1] else (1, 1); x = [order(n, i, k) for n in range(int(a[0]), int(a[-1]) + 1)]
    print('part %d of %d: %d orders, %d cells, all certified: %s' % (i, k, len(x), sum(y[1] for y in x), all(y[0] for y in x))); sys.exit(0 if all(y[0] for y in x) else 1)
