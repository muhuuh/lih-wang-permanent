"""Second, independent program for part 10: one lower bound for every matrix, order by order.

    python second.py 200 210        orders 200 to 210
    python second.py all 1/8        part 1 of 8 of all orders (the parts can run side by side)
    python second.py controls       wrong data that must be refused

For an order n and the parameters of its file the program proves that the right side of (10.20)
is positive for every matrix with v > V_1(n) and H(A) < H_1(n). Then (LW) holds for the order n.
It was written from the text of part 10 and shares no code and no method with check.py:

* Every order is treated alone (n_1 = n_2 = n) and every level l alone. So Lemma 10.9 and the
  statements about the growth in n are not used.
* The minimum over F in (10.14) is taken exactly. Let p(F) = psi(F)-lambda K F and
  q(F) = psi(F)-lambda (L F+T), T = 2(1-w)d. The square bracket in (10.14) is max(p,q). Both are
  concave in F, and p = q at F* = 2d/((1+D)(1+w)+B), 0 <= F* <= 1. With f = max(0, d-(1-d)/l)
      R >= min(p(f), p(F*), q(1))   and   R >= min(q(f), q(1)),                              (1)
  and one of the two is an equality (the first if f <= F*, the second if f >= F*).
* The minimum over d is taken with fixed points d_0 < d_1 < ... . If g'' <= M on [d_i, d_(i+1)],
  then g is at least its chord minus M (d_(i+1)-d_i)^2/8. This is used for every number in (1):
  psi(f) is concave in d, q(1) is linear, and with c_0 = 1+w+B_1, c_1 = (1+w)D_1-B_1,
  c = min(c_0, c_0+c_1), where D = D_1 d and B = B_1 (1-d),
      (-lambda K f)'' = -2 lambda (D_1-B_1)(1+1/l),   (-lambda L f)'' = -2 lambda (w^2 D_1-w B_1)(1+1/l),
      (-lambda K F*)'' <= 4 lambda c_0 w B_1 (1+D_1)/c^3,   (psi(F*))'' <= 2 c_0 max(0,-c_1)/c^3.
  -h_+ is concave in d. h_- is convex and h_-'' <= 1/3+d/(1-d). A sum of chords is a chord, so its
  smallest value is at a point d_i.
* Arithmetic: every array of doubles carries one number e, and every entry differs from the true
  value by at most e (class Num). Only + - * / and the square root are used, which IEEE 754
  rounds correctly. The logarithm is computed from its series. The points d_i are whole multiples
  of 2^-40. The parameters are first rounded to multiples of 2^-30 (any parameters are allowed).
  Sums of lambda, the corners and the cover are computed with fractions.
"""
import os
for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_name, '1')
import copy, json, math, sys, time
from fractions import Fraction
import numpy as np

if not __debug__:
    sys.exit('run this program without -O: it uses assert')
HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = os.environ.get('LW_TABLES', os.path.join(HERE, '..'))
PARAMETERS = os.environ.get('LW_PARAMETERS', os.path.join(HERE, 'parameters'))
ONE = 2 ** 40                 # the points d are k/ONE with whole k
UNIT = 2 ** 30                # the parameters are k/UNIT with whole k
HARM = 2 ** 50                # unit for the sums of 1/l and for E(n,m)
U = 2.0 ** -53                # rounding error of one operation
UP = 1 + 2.0 ** -40           # factor that covers the rounding in the error bounds themselves


# ---------------------------------------------------------------- arrays with an error bound

class Num:
    """x: array of doubles, b >= |x|, and the true values differ from x by at most e."""
    __slots__ = ('x', 'b', 'e')

    def __init__(self, x, b=None, e=0.0):
        self.x = x
        self.b = float(np.abs(x).max()) if b is None else b
        self.e = e

    def __add__(self, o):
        o = num(o)
        b = (self.b + o.b) * UP
        return Num(self.x + o.x, b, (self.e + o.e + U * b) * UP)

    def __sub__(self, o):
        o = num(o)
        b = (self.b + o.b) * UP
        return Num(self.x - o.x, b, (self.e + o.e + U * b) * UP)

    def __mul__(self, o):
        o = num(o)
        b = self.b * o.b * UP
        return Num(self.x * o.x, b, (self.b * o.e + (o.b + o.e) * self.e + U * b) * UP)

    def __truediv__(self, o):
        o = num(o)
        low = float(np.abs(o.x).min())
        assert low > 2 * o.e
        b = self.b / low * UP
        x = self.x / o.x
        return Num(x, float(np.abs(x).max()), ((b * o.e + self.e) / (low - o.e) + U * b) * UP)

    __radd__ = __add__
    __rmul__ = __mul__

    def __rsub__(self, o):
        return num(o) - self


def num(x):
    if isinstance(x, Num):
        return x
    return Num(x, abs(x), 0.0) if isinstance(x, (int, float)) else Num(x)


def smaller(a, b):
    return Num(np.minimum(a.x, b.x), max(a.b, b.b), max(a.e, b.e))


def root(a):
    """square root of numbers that are not close to 0"""
    low = float(a.x.min())
    assert low > 2 * a.e
    b = math.sqrt(a.b) * UP
    return Num(np.sqrt(a.x), b, (a.e / math.sqrt(low) + U * b) * UP)


def exact(k, unit):
    """k/unit with one rounding, for whole numbers k below 2^53"""
    x = k / unit
    b = float(np.abs(x).max())
    return Num(x, b, U * b * UP)


def artanh(z):
    """z (1+y/3+y^2/5+...), y = z^2, for |z| < .4; the rest of the series is below 10^-18"""
    top = z.b + z.e
    assert top < .4
    last = 0
    while top ** (2 * last + 3) / ((2 * last + 3) * (1 - top * top)) > 1e-18:
        last += 1
    y = z * z
    c = 1 / (2 * last + 1)
    s, b, e = np.full_like(y.x, c), c, U
    for k in range(last - 1, -1, -1):
        c = 1 / (2 * k + 1)
        s *= y.x
        e = (b * y.e + (y.b + y.e) * e + U * b * y.b) * UP
        s += c
        b = (b * y.b + c) * UP
        e = (e + U * c + U * b) * UP
    r = z * Num(s, b, e)
    r.e = (r.e + 1e-18) * UP
    return r


LOG2 = 2 * artanh(Num(np.array([1.0]), 1.0, 0.0) / 3)


def log_of(a):
    """logarithm of positive numbers that are not close to 0"""
    low = float(a.x.min())
    assert low > 2 * a.e
    m, k = np.frexp(a.x)                                     # a = m 2^k exactly, 1/2 <= m < 1
    m = Num(m, 1.0, 0.0)
    r = 2 * artanh((m - 1.0) / (m + 1.0)) + Num(k.astype(float)) * LOG2
    r.e = (r.e + a.e / (low - a.e)) * UP
    return r


def psi(s, l):
    """psi_l(F) for s = sqrt(F); l is a column of levels.
    With x = l s/(l+1): log(1+x) = 2 artanh(x/(2+x)), -log(1-x/l) = 2 artanh(t/(2-t)), t = x/l."""
    x = s * exact(l, l + 1)
    t = s / Num(l + 1)
    return 2.0 * (Num(l) * artanh(t / (2.0 - t)) - artanh(x / (2.0 + x)))


# ---------------------------------------------------------------- tables and parameters

def number_table(name):
    out = {}
    with open(os.path.join(TABLES, name)) as f:
        for line in f:
            if line.strip() and line[0] != '#':
                a = line.split()
                out[a[0]] = [Fraction(x) for x in a[1:]]
    return out


class Tables:
    """V_1, H_1 and the function need. `more` multiplies need (for the controls only)."""

    def __init__(self, more=1):
        self.near = number_table(os.path.join('near', 'limits.txt'))
        self.far = number_table(os.path.join('far', 'limits.txt'))
        self.last = number_table(os.path.join('enough', 'need.txt'))['1000+']
        with open(os.path.join(TABLES, 'enough', 'requirement.json')) as f:
            r = json.load(f, parse_float=Fraction)
        self.edges, self.rows = [Fraction(x) for x in r['cells']], r['R']
        self.more = Fraction(more)

    def V1(self, n):
        return self.near[str(n)][0] if n <= 1000 else Fraction('.408')

    def H1(self, n):
        return self.far[str(n)][0] if n <= 1000 else Fraction('1.454')

    def need(self, n, lo, hi, v2):
        """Points (H, y) such that need(n,.)-c H is largest on [lo,hi] at one of them, for every c."""
        out = []
        if n <= 1000:
            row = self.rows[str(n)]
            for a, b, y in zip(self.edges, self.edges[1:], row):
                x1, x2 = max(a, lo), min(b, hi)
                if x1 < x2:
                    if y is None:
                        raise ValueError('need is missing')
                    y1, y2 = Fraction(y[0]), Fraction(y[1])
                    for x in (x1, x2):
                        out.append((x, y1 + (y2 - y1) * (x - a) / (b - a)))
            assert self.edges[0] <= lo and hi <= self.edges[-1]
        else:
            c = Fraction('.6221')
            for limit, value in (('.55', '.615'), ('.50', '.607'), ('.45', '.599')):
                if v2 <= Fraction(limit):
                    c = Fraction(value)
            assert Fraction('.2') <= lo and hi <= Fraction('1.71')
            for j, y in enumerate(self.last):
                x1, x2 = max(Fraction(j, 20), lo), min(Fraction(j + 1, 20), hi)
                if x1 < x2:
                    for x in (x1, x2, min(max(y / c, x1), x2)):
                        out.append((x, min(c * x, y)))
        return np.array([float(x) for x, y in out]), np.array([float(y * self.more) for x, y in out])


def whole(x):
    """a parameter as a whole multiple of 1/UNIT"""
    return round(x * UNIT)


def ceil(x):
    return -((-x.numerator) // x.denominator) if isinstance(x, Fraction) else x


def read_parameters(name):
    with open(os.path.join(PARAMETERS, name)) as f:
        return json.load(f, parse_float=Fraction)


def lines(buckets, second):
    """for each bucket (sum of weight*lambda, [(weight, lambda, w)]) in whole numbers; the weights are
    divided by their sum and rounded down, so their sum is at most 1"""
    out = []
    for bucket in buckets:
        total = sum(Fraction(a[2]) for a in bucket)
        new = []
        for lam, w, weight in bucket:
            lam, w = whole(lam), whole(w)
            if weight < 0 or lam < 0 or not 0 <= w < UNIT or (second and 2 * w < UNIT):
                raise ValueError('a parameter is not allowed')
            new.append((math.floor(weight / total * UNIT), lam, w))
        out.append((sum(a * b for a, b, _ in new), new))
    return out


def prepare(data):
    """the parameter file in exact numbers; everything that the proof asks of the parameters is checked"""
    regions = []
    for r in data['regions']:
        v1, v2, h1, h2, c = [Fraction(x) for x in r['v'] + r['H'] + [r['c']]]
        cells = []
        for x in r['cells']:
            y = {k: whole(x[k]) for k in ('pi', 'kappa', 'beta_light', 'beta_heavy')}
            y['count'] = tuple(x['m']) if 'm' in x else tuple(Fraction(t) for t in x['mu'])
            y['whole'] = 'm' in x
            y['share'] = Fraction(x['share'][0]), Fraction(x['share'][1])
            y['q'] = x['q']
            y['use'] = (lines(x['first0'], False) if y['pi'] > 0 else [],
                        lines(x['firstI'], True) if y['pi'] < UNIT else [])
            if not 0 <= y['pi'] <= UNIT or y['kappa'] < 0 or c <= 1:
                raise ValueError('a parameter is not allowed')
            cells.append(y)
        regions.append((v1, v2, h1, h2, c, cells))
    return data['nref'], data['buckets'], regions


# ---------------------------------------------------------------- one order

def points(n, cuts):
    """1/n, points with ratio about 1.05 and distance at most .02, the cuts, and 1, as whole numbers"""
    k = [ONE // n]
    while k[-1] < ONE:
        d = k[-1] / ONE
        k.append(k[-1] + int(ONE * min(.05 * d, .02, .1 * (1 - d) + .001)))
        if k[-1] > .9995 * ONE:                               # no point close to 1: the error bound of log(1-a)
            k[-1] = ONE
    for c in cuts:
        k += [math.floor(c * ONE), ceil(c * ONE)]
    k += [ceil(Fraction(ONE, l + 1)) for l in range(3, 12)]
    return np.array(sorted(set(x for x in k if ONE // n <= x <= ONE)), dtype=np.int64)


def level_sums(wanted, k, scale):
    """wanted: {(first level, lambda, w): set of last levels}. For each of these keys and each last level
    two arrays: the sums over the levels of the left and right ends of chords below R_l on [d_i, d_(i+1)]."""
    d = Num(k / ONE, 1.0, 0.0)
    rest = Num((ONE - k) / ONE, 1.0, 0.0)
    square = ((k[1:] - k[:-1]) / ONE) ** 2 / 8 * (1 + 1e-9)
    out = {}
    starts = {}
    for (lo, lam, w), tops in wanted.items():
        starts.setdefault(lo, {}).setdefault(w, {})[lam] = tops
    for lo, some in starts.items():
        tops = sorted(set(t for a in some.values() for b in a.values() for t in b))
        run = {}
        l1 = lo
        while l1 <= tops[-1]:
            l2 = min([t for t in tops if t >= l1][0], l1 + 127, l1 + l1 // 2)
            level = np.arange(l1, l2 + 1, dtype=np.int64)[:, None]
            l = level.astype(float)
            # D = D_1 d, B = B_1 (1-d), K = 1+D+B
            D1 = exact(l * (l + 1), (l - 1) * (l - 2))
            B1 = exact(4 * l * l + 2, l * (l - 1) * (l - 2))
            D, B = D1 * d, B1 * rest
            K = 1.0 + D + B
            # f = max(0, ((l+1)d-1)/l), the numerator is a whole number
            top = (level + 1) * k - ONE
            kink = (top[:, :-1] < 0) & (top[:, 1:] > 0)
            f = exact(np.maximum(top, 0).astype(float), l * ONE)
            sf = Num(np.sqrt(f.x), 1.0, 2 * U)               # f has a relative error of at most U
            psi_f = psi(sf, l)
            psi_1 = psi(Num(np.ones_like(l), 1.0, 0.0), l)
            K_f = K * f * scale
            slope = (l + 1) / l
            for w, lams in some.items():
                ww = w / UNIT
                L = ((1.0 + D) * ww + B) * ww
                T = 2 * (1 - ww) * d
                den = (1.0 + D) * (1 + ww) + B
                F = 2.0 * d / (den * scale)
                psi_F = psi(root(F), l)
                K_F = K * F * scale
                L_f = L * f * scale
                L_1 = L * scale + T
                c0 = 1 + ww + B1.x
                c1 = (1 + ww) * D1.x - B1.x
                c = np.minimum(c0, c0 + c1)
                bend_F = 4 * c0 * ww * B1.x * (1 + D1.x) / (c * c * c)
                bend_psi = 2 * c0 * np.maximum(0, -c1) / (c * c * c)
                bend_K = -2 * (D1.x - B1.x) * slope * scale
                bend_L = -2 * (ww * ww * D1.x - ww * B1.x) * slope * scale
                for lam, stop in lams.items():
                    if max(stop) < l1:
                        continue
                    la = lam / UNIT
                    # the numbers of (1) at the points d_i; r_p = p(f), r_q = q(f)+lambda T
                    r_p = psi_f - la * K_f
                    r_q = psi_f - la * L_f
                    line = -la * T
                    end = psi_1 - la * L_1
                    inner = smaller(psi_F - la * K_F, end)
                    first = smaller(r_p, inner)
                    second = smaller(r_q + line, end)
                    # right ends; if f leaves 0 inside of the interval, then r_p and r_q are 0 at the left end
                    # and at least the chord from 0 to min(0, right end)
                    first_r = np.minimum(np.where(kink, np.minimum(0, r_p.x[:, 1:]), r_p.x[:, 1:]), inner.x[:, 1:])
                    second_r = np.minimum((np.where(kink, np.minimum(0, r_q.x[:, 1:]), r_q.x[:, 1:])
                                           + line.x[1:]), end.x[:, 1:])
                    m1 = np.maximum(np.maximum(0, la * bend_K), la * bend_F + bend_psi) * (1 + 1e-9) + 1e-12
                    m2 = np.maximum(0, la * bend_L) * (1 + 1e-9) + 1e-12
                    e1, e2 = m1 * square, m2 * square
                    a1, b1 = first.x[:, :-1] - e1, first_r - e1
                    a2, b2 = second.x[:, :-1] - e2, second_r - e2
                    take = a1 + b1 >= a2 + b2
                    left, right = np.where(take, a1, a2), np.where(take, b1, b2)
                    size = max(float(np.abs(left).max()), float(np.abs(right).max()))
                    err = max(first.e, second.e) + U * (size + float(max(e1.max(), e2.max())))
                    m = len(l)
                    s = run.setdefault((w, lam), [np.zeros(len(k) - 1), np.zeros(len(k) - 1), 0.0, 0.0])
                    s[0] = s[0] + left.sum(axis=0)
                    s[1] = s[1] + right.sum(axis=0)
                    s[2] += m * size                         # bound for the sums
                    s[3] = (s[3] + m * err + (m * m * size + s[2]) * U) * UP
                    if l2 in stop:
                        out[lo, l2, lam, w] = (s[0], s[1], s[2] * UP, s[3])
            l1 = l2 + 1
    return out


class Order:
    """Everything for one order n and one parameter file."""

    def __init__(self, n, data, tables, scale=1.0):
        self.n, self.tables, self.scale = n, tables, scale
        self.nref, self.buckets, self.regions = data
        self.V1, self.H1 = tables.V1(n), tables.H1(n)

    def levels(self, use, top):
        """[(first level, last level, sum of weight*lambda, lines)] for the buckets, the last level is `top`"""
        b = [3] + [-(-x * self.n // self.nref) for x in self.buckets[1:]]
        out = []
        for j, (total, new) in enumerate(use):
            last = top if j == len(use) - 1 else min(top, b[j + 1] - 1)
            if b[j] <= last:
                out.append((b[j], last, total, new))
        return out

    def cells(self):
        """The cells of all regions that contain matrices, with all limits as fractions. Checks the cover."""
        n, out, covered = self.n, [], True
        used = []
        for v1, v2, h1, h2, c, cells in self.regions:
            low, high = max(h1, self.V1 / 2, v1 / 2), min(h2, self.H1)
            if low >= high or v2 <= self.V1 or v1 >= 2 * self.H1:
                continue
            used.append((v1, v2, h1, h2))
            most = ceil(v2 * n / (c - 1)) - 1                 # m < v n/(c-1)
            group = []
            for x in cells:
                m1, m2 = x['count']
                if not x['whole']:
                    m1, m2 = ceil(m1 * n), ceil(m2 * n) - 1
                m2 = min(m2, most)
                if m1 > m2:
                    continue
                s1, s2 = x['share']
                s1 = max(s1, m1 * (c - 1) / (n * v2))
                group.append((m1, m2, s1, s2))
                out.append((v1, v2, low, high, c, m1, m2, s1, s2, x))
            # every m in 0..most and every share between m(c-1)/(n v2) and min(1, m(1-1/n)/v1)
            cuts = sorted(set([0, most + 1] + [g[0] for g in group] + [g[1] + 1 for g in group]))
            for a, b in zip(cuts, cuts[1:]):                  # m = a..b-1 lie in the same cells
                lo = a * (c - 1) / (n * v2)
                hi = min(Fraction(1), (b - 1) * (1 - Fraction(1, n)) / v1)
                for s1, s2 in sorted((g[2], g[3]) for g in group if g[0] <= a and b - 1 <= g[1]):
                    if s1 <= lo:
                        lo = max(lo, s2)
                        if lo >= hi:
                            break
                else:
                    covered = False
        # every (v,H) with V_1 < v < 2 H_1 and v/2 <= H < H_1
        vs = sorted(set([self.V1, 2 * self.H1] + [x for r in used for x in r[:2]]))
        hs = sorted(set([self.V1 / 2, self.H1] + [x for r in used for x in r[2:]]))
        for a, b in zip(vs, vs[1:]):
            if b <= self.V1 or a >= 2 * self.H1:
                continue
            for g, h in zip(hs, hs[1:]):
                if g >= self.H1 or h <= a / 2 or h <= self.V1 / 2:
                    continue
                if not any(r[0] <= a and b <= r[1] and r[2] <= g and h <= r[3] for r in used):
                    covered = False
        return out, covered

    def run(self):
        """(smallest value of (10.20) over all cells, number of cells, cover complete)"""
        n = self.n
        cells, covered = self.cells()
        cuts = sorted(set(x[4] / n for x in cells))
        k = points(n, cuts)
        # the lines of all cells
        wanted, families = {}, []
        for x in cells:
            m1, m2, p = x[5], x[6], x[9]
            if m2 > n - 5 or (m1 == 0 and (m2 > 0 or p['pi'] != UNIT)):
                raise ValueError('a parameter is not allowed')
            two = [self.levels(p['use'][0], n - 1), self.levels(p['use'][1], n - m2 - 1)]
            for use in two:
                for lo, hi, _, new in use:
                    for weight, lam, w in new:
                        wanted.setdefault((lo, lam, w), set()).add(hi)
            families.append(two)
        sums = level_sums(wanted, k, self.scale)
        index = {key: i for i, key in enumerate(sums)}
        left = np.array([a[0] for a in sums.values()])
        right = np.array([a[1] for a in sums.values()])
        size = np.array([a[2] for a in sums.values()])
        error = np.array([a[3] for a in sums.values()])
        coef = np.zeros((2 * len(cells), len(index)))
        for i, two in enumerate(families):
            for j in (0, 1):
                for lo, hi, _, new in two[j]:
                    for weight, lam, w in new:
                        coef[2 * i + j, index[lo, hi, lam, w]] += weight / UNIT
        left, right = coef @ left, coef @ right
        size = coef @ size * UP
        error = (coef @ error + (len(index) + 3) * U * size) * UP
        # the entropy of one column at the points d_i, without the points 1/n and 1
        g = 2.0 * Num(np.array([n - 1.0])) * artanh(exact(np.array([1.0]), 2.0 * n - 1))   # -(n-1) log(1-1/n)
        inside = k[1:-1]
        a = (1.0 + root(exact((n * inside - ONE).astype(float), ONE) * float(n - 1))) / float(n)
        t = 1.0 - a
        b = t / float(n - 1)
        upper = t * log_of(t) - ((n - 2.0) + a) * 2.0 * artanh(b / (2.0 - b)) + g          # h_+
        t = Num((ONE - inside) / ONE, 1.0, 0.0)
        lower = t * log_of(t) / Num(inside / ONE) + g                                      # h_-
        h_up = np.concatenate([[0.0], upper.x + upper.e, g.x + g.e]) * (1 + 4 * U)
        h_low = np.concatenate([[0.0], lower.x - lower.e, g.x - g.e]) * (1 - 4 * U)
        d = k / ONE
        width = (k[1:] - k[:-1]) / ONE
        bend = np.zeros(len(width))
        bend[:-1] = (1 / 3 + d[1:-1] / (1 - d[1:-1])) * width[:-1] ** 2 / 8 * (1 + 1e-9)
        low_l, low_r = h_low[:-1] - bend, h_low[1:] - bend
        flat = low_r < h_low[:-1]                             # h_- rises, so h_-(d_i) is a lower bound, too
        flat[-1] = True
        low_l[flat] = low_r[flat] = h_low[:-1][flat]
        # the two tests and the corners
        smallest = None
        need = {}
        for i, (x, two) in enumerate(zip(cells, families)):
            v1, v2, low, high, c, m1, m2, s1, s2, p = x
            pi, c_H, b0, b1 = [p[q] for q in ('pi', 'kappa', 'beta_light', 'beta_heavy')]
            fp, fc, f0, f1 = pi / UNIT, c_H / UNIT, b0 / UNIT, b1 / UNIT
            part = fp / n
            j = int(np.searchsorted(k, ceil(c / n * ONE)))    # d_j >= c/n: end of the light columns
            slack = (part * error[2 * i] + 8 * U * (part * size[2 * i] + 2 * fc + abs(f0) + abs(f1) + 2))
            ends = []
            for R, h, dd in ((left, h_up[:-1], d[:-1]), (right, h_up[1:], d[1:])):
                y = part * R[2 * i, :j] - fc * h[:j] - f0 * dd[:j]
                if pi < UNIT:
                    r = (1 - fp) * R[2 * i + 1, :j]
                    y += np.minimum(r / (n - m1), r / (n - m2))
                ends.append(y.min())
            more = (error[2 * i + 1] + 8 * U * size[2 * i + 1]) / (n - m2)
            a0 = Fraction(float(min(ends) - (slack + more) * (1 + 1e-9)))
            a1 = Fraction(0)
            if m2 > 0:
                j = int(np.searchsorted(k, math.floor(c / n * ONE)))
                s = (UNIT - pi - c_H) / UNIT
                ends = []
                for R, h, dd in ((left, low_l if s >= 0 else h_up[:-1], d[:-1]),
                                 (right, low_r if s >= 0 else h_up[1:], d[1:])):
                    ends.append((part * R[2 * i, j:] + s * h[j:] - f1 * dd[j:]).min())
                a1 = Fraction(float(min(ends) - slack * (1 + 1e-9)))
            if (low, high, v2) not in need:
                need[low, high, v2] = self.tables.need(n, low, high, v2)
            xs, ys = need[low, high, v2]
            e = Fraction(float((ys - fc * xs).max()) + 1e-12)
            value = self.corners(x, two, Fraction(pi, UNIT), Fraction(b0, UNIT), Fraction(b1, UNIT), a0, a1, e)
            if smallest is None or value < smallest:
                smallest = value
        return smallest, len(cells), covered

    def corners(self, x, two, pi, b0, b1, a0, a1, e):
        """smallest value of (10.20) on the cell; it is affine in v, in the share and in m"""
        n = self.n
        v1, v2, low, high, c, m1, m2, s1, s2, p = x
        L0 = Fraction(sum(t * (hi - lo + 1) for lo, hi, t, _ in two[0]), UNIT ** 2)
        L1 = Fraction(sum(t * (hi - lo + 1) for lo, hi, t, _ in two[1]), UNIT ** 2)
        inverse = Fraction(sum(t * (HARMONIC[hi] - HARMONIC[lo - 1]) for lo, hi, t, _ in two[1]),
                           UNIT ** 2 * HARM)                  # at least the sum of lambda/l
        rho = 1 - pi
        L1 = L1 / (n - m1 - 1)
        assert L1 <= inverse or rho == 0
        # value = z + z_v v + z_S S + z_q q + z_m m
        z = n * a0 + b0 - e - rho * E_upper(n, m2)
        z_v = pi * L0 / (n - 1) + rho * L1 + b0
        z_S = b1 - b0 - rho * L1
        z_q = rho * (L1 - inverse)
        z_m = a1 - a0
        best = None
        for v in {v1, v2}:
            for s in {s1, s2}:
                for m in {m1, m2}:
                    S = s * v + Fraction(m, n)
                    q = (m - S) / (n - m2) if p['q'] else Fraction(m2, n)
                    y = z + z_v * v + z_S * S + z_q * q + z_m * m
                    if best is None or y < best:
                        best = y
        return best


HARMONIC = [0]                                                # sums of 1/l, every term rounded up
for _l in range(1, 4400):
    HARMONIC.append(HARMONIC[-1] - (-HARM // _l))


def _g():
    """whole numbers with g(n) = -(n-1) log(1-1/n) between low/HARM and high/HARM"""
    n = np.arange(2.0, 4400.0)[:, None]
    low, high = [0, 0], [0, 0]
    for i in range(0, len(n), 256):
        m = n[i:i + 256]
        y = 2.0 * Num(m - 1) * artanh(exact(np.ones_like(m), 2 * m - 1))
        low += [math.floor(Fraction(t - y.e) * HARM) - 1 for t in y.x[:, 0].tolist()]
        high += [math.ceil(Fraction(t + y.e) * HARM) + 1 for t in y.x[:, 0].tolist()]
    return low, high


G_LOW, G_HIGH = _g()
G_SUM = [0]
for _x in G_LOW:
    G_SUM.append(G_SUM[-1] + _x)                              # G_SUM[j] = G_LOW[0]+...+G_LOW[j-1]


def E_upper(n, m):
    """E(n,m) = sum of g(n)-g(j) over j = n-m+1..n, rounded up"""
    return Fraction(m * G_HIGH[n] - (G_SUM[n + 1] - G_SUM[n - m + 1]), HARM)


# ---------------------------------------------------------------- the program

def index():
    with open(os.path.join(PARAMETERS, 'index.json')) as f:
        return json.load(f)


def blocks():
    return [(a, min(a + width - 1, last), name) for first, last, width, name in index()
            for a in range(first, last + 1, width)]


def check(todo, tables):
    files, fine, start = {}, True, time.time()
    total = [0, 0, None, None]
    for a, b, name in todo:
        if name not in files:
            files = {name: prepare(read_parameters(name))}
        room, where, count, covered = None, None, 0, True
        for n in range(a, b + 1):
            y, c, ok = Order(n, files[name], tables).run()
            count, covered = count + c, covered and ok
            if room is None or y < room:
                room, where = y, n
        good = covered and room > 0
        fine = fine and good
        total[0], total[1] = total[0] + b - a + 1, total[1] + count
        if total[2] is None or room < total[2]:
            total[2], total[3] = room, where
        print('orders %4d-%4d  smallest room %.6f (order %d)  cells %5d  cover %s  %s  %.0f s'
              % (a, b, math.floor(room * 10 ** 6) / 1e6, where, count, 'complete' if covered else 'NOT COMPLETE',
                 'CERTIFIED' if good else 'REFUSED', time.time() - start), flush=True)
    print('blocks %d, orders %d, cells %d, smallest room %.6f (order %d), %.0f s' % (
        len(todo), total[0], total[1], math.floor(total[2] * 10 ** 6) / 1e6, total[3], time.time() - start))
    print('all certified: %s' % fine)
    return fine


def controls():
    """Wrong data. Every line except the first of each order must end with `refused`."""
    good = True

    def one(text, n, data, tables, scale, expected):
        nonlocal good
        try:
            y, c, ok = Order(n, prepare(data), tables, scale).run()
            result = ok and y > 0
            print('order %4d  %-46s smallest room %9.6f  cover %-12s %s' % (
                n, text, y, 'complete' if ok else 'not complete', 'certified' if result else 'refused'), flush=True)
        except ValueError as problem:
            result = False
            print('order %4d  %-46s %s: refused' % (n, text, problem), flush=True)
        good = good and result == expected

    plain, high = Tables(), Tables('1.2')
    rows = index()
    for row in (rows[0], rows[len(rows) // 2], rows[-1]):
        n, data = row[0], read_parameters(row[3])
        one('unchanged', n, data, plain, 1.0, True)
        wrong = copy.deepcopy(data)
        cells = wrong['regions'][len(wrong['regions']) // 2]['cells']
        del cells[1]                                          # some other cells are covered twice
        one('the second cell of a region is missing', n, wrong, plain, 1.0, False)
        wrong = copy.deepcopy(data)
        del wrong['regions'][len(wrong['regions']) // 2]
        one('one region is missing', n, wrong, plain, 1.0, False)
        low = n * 4 // 5
        if low <= 1000 and str(low) not in plain.rows:        # requirement.json has the orders 60, 80 and 100 to 1000
            low = 100
        one('an order about 20 % below the range of the file', low, data, plain, 1.0, False)
        one('K and L 10 % too large', n, data, plain, 1.1, False)
        one('need 20 % too large', n, data, high, 1.0, False)
        wrong = copy.deepcopy(data)
        x = [x for r in wrong['regions'] for x in r['cells'] if x['firstI'] and x['pi'] < 1][0]
        x['firstI'][-1][0][1] = Fraction('.49')
        one('one w below 1/2 in the second use', n, wrong, plain, 1.0, False)
    print('controls as expected: %s' % good)
    return good


if __name__ == '__main__':
    if len(sys.argv) == 2 and sys.argv[1] == 'controls':
        done = controls()
    elif len(sys.argv) == 3 and sys.argv[1] == 'all':
        i, parts = [int(x) for x in sys.argv[2].split('/')]
        done = check(blocks()[i - 1::parts], Tables())
    elif len(sys.argv) == 3:
        first, last = int(sys.argv[1]), int(sys.argv[2])
        todo = [(max(a, first), min(b, last), name) for a, b, name in blocks() if a <= last and b >= first]
        assert sum(b - a + 1 for a, b, name in todo) == last - first + 1, 'no parameters for some orders'
        done = check(todo, Tables())
    else:
        sys.exit(__doc__)
    sys.exit(0 if done else 1)
