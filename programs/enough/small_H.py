"""The function L(H) of section 4 of proofs/enough.md for one order n: if
log P_A(1) >= L(H), then (LW) holds for all A with H(A) <= H. Doubles with a margin.

DB(n) for n <= 24 bounds the degrees from 5 on together, by the coefficients g_(k,j) at
the nodes V = i/100. DBf(n) for larger n uses the constants M_k. There L_(n,k) is computed
with integers for m <= 60 and in doubles for m > 60, where no cancellation occurs.
"""

from constants import *


def ph(y):
    return 1.0 if y >= 1 else y + (1 - y) * math.log1p(-y)


def rho(y):
    if y >= 1:
        return 1.0
    if abs(y) < 0.02:
        return sum((y ** (k - 2) / (k * (k - 1)) for k in range(2, 14)))
    return ph(y) / (y * y)


def root(f, a, b, up):
    # f increasing; bracket end: up=True the end with f>=0
    for _ in range(100):
        m = 0.5 * (a + b)
        if f(m) < 0:
            a = m
        else:
            b = m
    return b if up else a


class DB:
    def __init__(s, n):
        s.n = n
        s.r = n / (n - 1)
        s.t = 1 / (n - 1)
        s.a4 = n ** 4 / perm(n, 4)
        M = Mk(n)
        s.k = np.array(sorted(M))
        s.lm = np.array([math.log(M[k].numerator) - math.log(M[k].denominator) + 1e-12 for k in s.k])
        s.U = True
        s.memo = {}
        if s.U:
            s.KU = min(n, 14)
            s.G = np.array([[[float(g[k][j]) for j in range(s.KU + 1)] for k in range(s.KU + 1)]
                for g in (gt(n, m) for m in range(1, n // 2 + 1))])
    def mterms(s, v):
        return 2 * np.exp(s.lm + s.k / 2 * math.log(v / 4))
    def node(s, i):
        if i in s.memo:
            return s.memo[i]
        V = i / 100
        vp = V / 4
        mt = dict(zip(s.k.tolist(), s.mterms(V)))
        K = s.KU
        bs = np.linspace(0.15, 0.5, 141) * math.sqrt(vp)
        kk = np.arange(K + 1)
        # W[b][m][k][j] = b^(k-j) g (v/4b)^j
        W = np.zeros((len(bs),) + s.G.shape)
        for q, b in enumerate(bs):
            E = b ** (kk[:, None] - kk[None, :]).clip(0) * (vp / (4 * b)) ** kk[None, :]
            W[q] = s.G * np.tril(E)
        def val(I):
            if not I:
                return (0.0, sum(mt.values()))
            X = W[:, :, sorted(I), :].sum(2).max(1).sum(1)
            return (2 * X.min(), sum((z for k, z in mt.items() if k not in I)))
        best = None
        for st in (set(), set(range(5, K + 1)), set(range(5, min(K, 6) + 1)), set(range(8, K + 1))):
            cur = set(st)
            cv = sum(val(cur))
            go = True
            while go:
                go = False
                for k in range(5, K + 1):
                    t = cur ^ {k}
                    tv = sum(val(t))
                    if tv < cv - 1e-13:
                        cur, cv, go = (t, tv, True)
            if best is None or cv < best[0]:
                best = (cv, cur)
        I = best[1]
        s.memo[i] = (val(I)[0], frozenset(I))
        return s.memo[i]
    def T5(s, v):
        mt = s.mterms(v)
        if not s.U:
            return float(mt.sum()) * (1 + 1e-10)
        i = math.ceil(v * 100 - 1e-09)
        u, I = s.node(max(i, 1))
        return (u * (v * 100 / max(i, 1)) ** 2.5 + sum((z for k, z in zip(s.k.tolist(), mt)
            if k not in I))) * (1 + 1e-10)
    def rng(s, H1, H2):
        n, r = (s.n, s.r)
        lo = root(lambda v: r * v * rho(math.sqrt(v)) - H1, 0, 4 * H1 + 1, False)
        th = r / 2 * (1 - s.t / 3)
        hi = min(H2 / th, root(lambda v: r * v / 2 * (1 + (v - 1) / (3 * (n - 1))) - H2, 0, 4 * H2 + 1, True))
        return (lo * (1 - 1e-10), hi * (1 + 1e-10))
    def F(s, v1, v2, H2):
        # sup of F over v in [v1,v2], H <= H2
        n, r = (s.n, s.r)
        q = H2 / (r * v1)
        z = min(1.0, math.sqrt(v2))
        if q < 1:
            z = min(z, root(lambda y: rho(y) - q, -s.t, 1.0, True) + 1e-12)
        return r * v2 / 4 + n / (6 * (n - 2)) * z * (v2 if z > 0 else v1) + 3 * s.a4 / 64 * v2 * v2 + s.T5(v2)
    def L(s, H1, H2=None, N=100):
        H2 = H2 or H1
        a, b = s.rng(H1, H2)
        V = np.linspace(a, b, N + 1)
        f = [s.F(x, y, H2) for x, y in zip(V, V[1:])]
        i = int(np.argmax(f))
        return (math.log1p(f[i]) * (1 + 1e-10), V[i + 1] / H2)


def L_hyb(n, K, M0=60):
    """max_m |e_k(u_m)|, k<=K: exact integers for m <= M0, doubles for m > M0 (there |d| <= 1/sqrt(M0) and no large cancellation)"""
    M1 = min(M0, n // 2)
    mx = np.zeros(K + 1)
    for m in range(1, M1 + 1):
        P = n - m
        c0, c1 = (1, 0)
        d = n - 2 * m
        lq = math.log(n * m * P)
        for k in range(2, K + 1):
            c0, c1 = (c1, -((k - 1) * d * c1 + m * P * (n - k + 2) * c0) // k)
            if c1:
                mx[k] = max(mx[k], math.exp(math.log(abs(c1)) - k / 2 * lq))
    if n // 2 > M1:
        m = np.arange(M1 + 1, n // 2 + 1, dtype=float)
        d = (n - 2 * m) / np.sqrt(n * m * (n - m))
        e0 = np.ones_like(m)
        e1 = np.zeros_like(m)
        for k in range(2, K + 1):
            e0, e1 = (e1, -((k - 1) * d * e1 + (1 - (k - 2) / n) * e0) / k)
            mx[k] = max(mx[k], np.abs(e1).max())
    return mx


def lmk(n, K=36):
    K = min(K, n)
    mx = L_hyb(n, K)
    m = np.arange(1, n // 2 + 1, dtype=float)
    d = (n - 2 * m) / np.sqrt(n * m * (n - m))
    e0 = np.ones_like(m)
    e1 = np.zeros_like(m)
    D = Dk()
    o = np.empty(n - 4)
    lA = lambda k: 0.5 * (n * math.log(n) - k * math.log(k) - ((n - k) * math.log(n - k) if k < n else 0))
    lga = lambda k: k * math.log(n) - math.lgamma(n + 1) + math.lgamma(n - k + 1)
    for k in range(2, n + 1):
        if k < 5:
            continue
        c = lA(k)
        ld = math.lgamma(k + 1) + k / 2 * math.log(1.4 * 2.71829 / k)
        if k < len(D):
            ld = min(ld, math.log(float(D[k])))
        if k <= K:
            c = min(c, lga(k) + math.log(mx[k]) + 1e-07 + ld)
        elif k < n:
            c = min(c, lA(k) - k / 2 * math.log(n) + lga(k) + ld)
        o[k - 5] = c + 1e-09
    return o


CK = np.array([1 / (k * (k - 1)) for k in range(2, 14)])


def vrho(y):
    y = np.asarray(y, float)
    ys = np.where(np.abs(y) < 0.02, 0.5, np.minimum(y, 1 - 1e-15))
    b = (ys + (1 - ys) * np.log1p(-ys)) / ys ** 2
    s = np.zeros_like(y)
    for c in CK[::-1]:
        s = s * y + c
    return np.where(np.abs(y) < 0.02, s, np.where(y >= 1, 1.0, b))


def vrinv(q, lo):
    # upper end of the bracket for rho(y)=q
    a = np.full(q.shape, lo)
    b = np.ones(q.shape)
    for _ in range(48):
        m = 0.5 * (a + b)
        t = vrho(m) < q
        a = np.where(t, m, a)
        b = np.where(t, b, m)
    return np.where(q < 1, b, 1.0) + 1e-12


class DBf(DB):
    def L(s, H1, H2=None, N=100):
        H2 = H2 or H1
        n, r = (s.n, s.r)
        a, b = s.rng(H1, H2)
        V = np.linspace(a, b, N + 1)
        v1, v2 = (V[:-1], V[1:])
        z = np.minimum(np.minimum(1.0, np.sqrt(v2)), vrinv(H2 / (r * v1), -s.t))
        t5 = 2 * np.exp(s.lm[None, :] + s.k[None, :] / 2 * np.log(v2 / 4)[:, None]).sum(1) * (1 + 1e-10)
        f = r * v2 / 4 + n / (6 * (n - 2)) * z * np.where(z > 0, v2, v1) + 3 * s.a4 / 64 * v2 * v2 + t5
        i = int(np.argmax(f))
        return (math.log1p(f[i]) * (1 + 1e-10), V[i + 1] / H2)
    def __init__(s, n, K=36):
        s.n = n
        s.r = n / (n - 1)
        s.t = 1 / (n - 1)
        s.a4 = n ** 4 / perm(n, 4)
        s.k = np.arange(5, n + 1)
        s.lm = lmk(n, K)
        s.U = False
        s.memo = {}
