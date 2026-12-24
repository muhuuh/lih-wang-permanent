"""Theorem 1 of proofs/free_columns.md, the rows of the table with n < 1000.

    python free_columns_orders.py            (everything, about two hours on one core)
    python free_columns_orders.py single     (n = 60, 80 and 151 with k2 = 0)
    python free_columns_orders.py 1 5        (rows 1 and 5 of the list ROWS)
    python free_columns_orders.py 3:0/8      (part 0 of 8 of row 3)

Every level of every order, with u = 1/(l+1), the hypergeometric law with exact integers,
and ../enough/requirement.json. Doubles choose i, theta and t. Every choice is evaluated
again with outward rounding: U and D are the next doubles above and below.
"""

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for q in ('near', 'far', 'enough'):
    sys.path.insert(0, os.path.join(HERE, '..', q))
import math, json, sys, time, numpy as np, numba as nb
from fractions import Fraction as Fr
from numba import njit


@njit(cache=True, inline='always')
def U(x):
    return np.nextafter(x, np.inf)


@njit(cache=True, inline='always')
def D(x):
    return np.nextafter(x, -np.inf)


@njit(cache=True)
def ex(x):
    """e^x with relative error < 1e-14 for |x|<700: x=k ln2+r (Cody-Waite, k*hi exact), |r|<.36, Taylor to r^16 (rest < 1e-22), Horner in doubles: relative error < (3*17+4)*2^-53*e^(2*.36) < 1.3e-14; 4e-14 is used below"""
    k = math.floor(x * 1.4426950408889634 + 0.5)
    r = x - k * 0.6931471803691238 - k * 1.9082149292705877e-10
    s = 1.0
    for j in range(16, 0, -1):
        s = 1.0 + s * r / j
    return math.ldexp(s, int(k))


@njit(cache=True)
def exU(x):
    # e^-690 < 1e-299
    if x < -690.0:
        return 1e-299
    return ex(x) * (1 + 4e-14)


@njit(cache=True)
def exL(x):
    if x < -690.0:
        return 0.0
    return ex(x) * (1 - 4e-14)


# ---------- nodes in S, root theta, c(S), W(S)
def nodes(r0=2e-05, ratio=1.03, top=400.0):
    m = int(math.log(top / r0) / math.log(ratio)) + 2
    return np.concatenate([[0.0], r0 * ratio ** np.arange(m)])


@njit(cache=True)
def pw(q, k, up):
    r = 1.0
    for _ in range(k):
        r = U(r * q) if up else D(r * q)
    return r


@njit(cache=True)
def roots(d, k, SG):
    """TH[i,s]: number with th q^2 > a q + a S, q=(1-th)^k, a=1/i, checked with outward rounding; ms[i]=last good node (7 th/2 < 1)"""
    TH = np.zeros((d, len(SG)))
    ms = np.zeros(d, nb.int64)
    for i in range(4, d):
        a = 1.0 / i
        th = a
        for s in range(1, len(SG)):
            b = a * SG[s]
            ok = False
            for _ in range(400):
                # Newton on f=th q^2-a q-b from below (f concave there)
                q = (1 - th) ** k
                f = th * q * q - a * q - b
                df = q * q - 2 * k * th * q * (1 - th) ** max(k - 1, 0) * (1.0 if k > 0 else 0.0) + a * k * (1
                    - th) ** max(k - 1, 0) * (1.0 if k > 0 else 0.0)
                if df <= 0.001:
                    break
                nt = th - f / df
                if nt >= 0.2857:
                    th = 1.0
                    break
                if abs(nt - th) < 1e-15:
                    ok = True
                    th = nt
                    break
                th = nt
            if not ok:
                break
            t = th * (1 + 3e-13)
            for _ in range(60):
                ql = pw(D(1 - t), k, False)
                qh = pw(U(1 - t), k, True)
                L = D(D(t * ql) * ql)
                R = U(U(U(1.0 / i) * qh) + U(U(1.0 / i) * SG[s]))
                if L > R:
                    break
                t *= 1 + 1e-12
            else:
                break
            if not t < 0.2857:
                # .2857 < 2/7
                break
            TH[i, s] = t
            ms[i] = s
    return (TH, ms)


@njit(cache=True)
def cW(i, s, d, k, S, th, u, Ls):
    """lower bound of c(S), upper bound of W(S) (|L|=Ls), outward rounding, S=node, u lower bound of 1/m"""
    ql = pw(D(1 - th), k, False)
    qh = pw(U(1 - th), k, True)
    rl = D(D(i / d) * ql)
    den = D(1 - U(3.5 * th))
    a = U(1.0 / i)
    if den <= 0:
        return (0.0, 0.0)
    x1 = U(1 - rl)
    X = U(U(x1 + U(S * qh)) / rl)
    g2 = U(U(U(4 * U(th * th)) * x1) * U(X / den))
    g = U(math.sqrt(g2))
    z = U(U(math.sqrt(U(1 + U(g2 / 4)))) + U(g / 2))
    lam = D(1.0 / U(z * z))
    vb = U(U(U(1 - ql) * U(1 - ql)) / D(4 * ql))
    L0 = 1.0
    b1 = U(a * U(1 + S))
    if b1 > u:
        L0 = D(1 - U(U(2.0 / 3.0) * U(b1 - u)))
    if L0 <= 0:
        return (0.0, 0.0)
    c = D(1.0 / U(U(U(1 + vb) / D(lam * L0)) + U(U(U(1 + a) * U(1 + a)) / d)))
    W = 0.0
    if k > 0:
        y = U(U(X / den) / Ls)
        ph = U(y * U(th - y)) if y < th / 2 else U(U(th * th) / 4)
        W = U(U(k / D(ql * D(1 - th))) * ph)
    return (c, W)


@njit(cache=True)
def lines(i, d, k, SG, TH, ms, u, Ls, st):
    """c0,c1,W0,W1 with c(S)>=c0-c1 S, W(S)<=W0+W1 S for all S>=0 (nodes 1,1+st,..)"""
    m = ms[i]
    if m < 3:
        return (0.0, 0.0, 0.0, 0.0)
    c0, W0 = cW(i, 1, d, k, SG[1], TH[i, 1], u, Ls)
    c1 = 0.0
    W1 = 0.0
    p = 1
    if c0 <= 0:
        return (0.0, 0.0, 0.0, 0.0)
    s = 1
    while True:
        s = p + st
        if s > m:
            break
        c, W = cW(i, s, d, k, SG[s], TH[i, s], u, Ls)
        if c <= 0:
            break
        c1 = max(c1, U(U(c0 - c) / SG[p]))
        W1 = max(W1, U(U(W - W0) / SG[p]))
        p = s
    # beyond the last used node: c0-c1 S<=0, the step is used with 0
    return (c0, max(c1, U(c0 / SG[p])), W0, max(W1, 0.0))


# ---------- sup over b of min(phi,psi(b))/b
@njit(cache=True)
def Ghi(l, N, x):
    """>= half the maximum of q(1-q), q=p e^-y/(1-p+p e^-y), 0<=y<=x, p=l/N"""
    if 2 * l <= N:
        return U(U(l * (N - l) / (float(N) * N)) / 2)
    # q rises with e
    e = exL(-x)
    nu = D(l * e)
    q = D(nu / U(N - l + nu))
    if q <= 0.5:
        return 0.125
    return min(0.125, U(U(q * U(1 - q)) / 2))


@njit(cache=True)
def supb(l, i, N, d, phi, rat):
    num = l * d - (i + 1) * N
    if num <= 0:
        return 1e+300
    Dl = D(num / (float(N) * d))
    G0 = U(U(l * (N - l) / (float(N) * N)) / 2) if 2 * l <= N else 0.125
    b = U(1.0 / d)
    sup = 0.0
    G = G0
    for h in range(20000):
        t = (Dl + math.sqrt(Dl * Dl + 8 * G * b)) / (4 * G * b)
        for _ in range(2):
            G = Ghi(l, N, U(t / d))
            t = (Dl + math.sqrt(Dl * Dl + 8 * G * b)) / (4 * G * b)
        G = Ghi(l, N, U(t / d))
        e = U(U(U(U(G * t) * U(t * b)) - D(t * Dl)) - 1)
        ps = U(exU(e) / t) if e < 600 else 1e+300
        bl = D(b * rat)
        sup = max(sup, U(min(phi, ps) / bl))
        b = bl
        tail = U(U(U(2 * G0) / Dl) * exU(U(-D(D(Dl * Dl) / U(U(4 * G0) * b)) - 1)))
        if tail <= sup or b < 1e-09:
            # tail bounds every smaller b
            return max(sup, tail)
    return 1e+300


# ---------- scan in doubles (choice only)
@njit(cache=True)
def pretab(d, k, SG, TH, ms, st):
    """doubles: Fa[i,p]=(1+Vb)/lam, Kp=K', Wq=k/(q(1-th)) at the nodes 1,1+st,..; ns[i]=number"""
    m = len(SG) // st + 2
    Fa = np.zeros((d, m))
    Kp = np.zeros((d, m))
    Wq = np.zeros((d, m))
    Sx = np.zeros(m)
    T = np.zeros((d, m))
    ns = np.zeros(d, nb.int64)
    for p in range(m):
        if 1 + p * st < len(SG):
            Sx[p] = SG[1 + p * st]
    for i in range(4, d):
        p = 0
        while 1 + p * st <= ms[i]:
            s = 1 + p * st
            th = TH[i, s]
            q = (1 - th) ** k
            r = i / d * q
            X = (1 - r + SG[s] * q) / r
            den = 1 - 3.5 * th
            if den <= 0:
                break
            g = 2 * th * math.sqrt((1 - r) * X / den)
            lam = (math.sqrt(1 + g * g / 4) - g / 2) ** 2
            Fa[i, p] = (1 + (1 - q) ** 2 / (4 * q)) / lam
            Kp[i, p] = 2 * X / den
            Wq[i, p] = k / (q * (1 - th))
            T[i, p] = th
            p += 1
        ns[i] = p
    return (Fa, Kp, Wq, Sx, T, ns)


@njit(cache=True)
def scan(N, d, k1, k2, PT, LG, istep):
    Fa, Kp, Wq, Sx, TT, ns = PT
    PI = np.ones((N, d))
    PH = np.full((N, d), 1e+300)
    SB = np.full((N, d), 1e+300)
    C = np.zeros((N, d, 4))
    E = np.zeros(d + 3)
    for l in range(1, N):
        cum = 0.0
        lc = LG[N] - LG[l] - LG[N - l]
        u = 1.0 / (l + k2 + 1)
        L = float(N - l)
        for x in range(d + 1):
            if 0 <= l - x <= N - d:
                cum += math.exp(LG[d] - LG[x] - LG[d - x] + LG[N - d] - LG[l - x] - LG[N - d - l + x] - lc)
            E[x + 1] = E[x] + cum
        for i in range(max(4, int(0.3 * l * d / N)), d, istep):
            if i * N > l * d:
                break
            b = 1.0
            for c in range(i + 2, min(i + 50, d + 1) + 1):
                b = min(b, E[c] / (c - i - 1))
            if b > 0.5:
                break
            PI[l, i] = b
            PH[l, i] = E[i + 1] / d
            SB[l, i] = supb(l, i, N, d, PH[l, i], 0.93) if N * PH[l, i] > 0.0001 else 1e+300
            ti = (1 + 1.0 / i) ** 2 / d
            c0 = c1 = W0 = W1 = 0.0
            pl = 0
            for p in range(ns[i]):
                L0 = 1 - 2.0 / 3.0 * max(0.0, (1 + Sx[p]) / i - u)
                if L0 <= 0:
                    break
                c = 1.0 / (Fa[i, p] / L0 + ti)
                W = 0.0
                if k1 > 0:
                    y = Kp[i, p] / (2 * L)
                    th = TT[i, p]
                    W = Wq[i, p] * (y * (th - y) if y < th / 2 else th * th / 4)
                if p == 0:
                    c0 = c
                    W0 = W
                else:
                    c1 = max(c1, (c0 - c) / Sx[p - 1])
                    W1 = max(W1, (W - W0) / Sx[p - 1])
                pl = p
            if pl < 3:
                continue
            C[l, i, 0] = c0
            C[l, i, 1] = max(c1, c0 / Sx[pl])
            C[l, i, 2] = W0
            C[l, i, 3] = W1
    return (PI, PH, SB, C)


@njit(cache=True)
def pick(PI, PH, SB, C, N, n, k2, B, xA, t2):
    d = PI.shape[1]
    o = np.zeros(N, nb.int64)
    A = 0.0
    L2 = 0.0
    L1 = 0.0
    for l in range(1, N):
        lt = l + k2
        al2 = (lt / (lt + 1.0)) ** 2
        chi = (lt * lt * (N - 1.0) + 2.0 * l * lt + l * (N - l)) / (N * float(lt) * lt)
        br = (2.0 * N * l + k2 * (N - 1.0)) / (2.0 * N * lt)
        bv = 0.0
        ba = be = bf = 0.0
        for i in range(4, d):
            if i * N > l * d:
                break
            c0 = C[l, i, 0]
            if c0 <= 0:
                continue
            sg = min(n * PH[l, i], B * SB[l, i])
            w = c0 * PI[l, i] + C[l, i, 1] * sg
            a = al2 * (c0 * chi - 2 * w * br)
            e = al2 * w / lt
            f = (C[l, i, 2] + C[l, i, 3] * sg) / 2
            v = xA * a / (N - 1) - t2 * e - f
            if v > bv:
                bv = v
                o[l] = i
                ba = a
                be = e
                bf = f
        A += ba
        L2 += be
        L1 += bf
    return (o, A / (N - 1), L2, L1)


# ---------- rigorous numbers for the chosen (l,i)
class Row:
    def __init__(s, n, k1, k2, d, SG, TH, ms, PT, istep=1):
        s.n, s.k1, s.k2, s.d = (n, k1, k2, d)
        s.N = N = n - k1 - k2
        assert N >= d and N >= 2
        s.SG, s.TH, s.ms = (SG, TH, ms)
        s.T = scan(N, d, k1, k2, PT, LG, istep)
        s.memo = {}
        s.Cd = [math.comb(d, x) for x in range(d + 1)]
        s.CN = [math.comb(N - d, y) for y in range(N - d + 1)]
        s.pre = {}
    def E(s, l, c):
        # exact numerator of E(c-X)_+ times C(N,l)
        if l not in s.pre:
            t = 0
            u = 0
            o = [0]
            for x in range(s.d + 1):
                if 0 <= l - x <= s.N - s.d:
                    t += s.Cd[x] * s.CN[l - x]
                u += t
                o.append(u)
            s.pre[l] = (o, math.comb(s.N, l))
        o, den = s.pre[l]
        return (o[c], den)
    def one(s, l, i):
        if (l, i) in s.memo:
            return s.memo[l, i]
        assert i * s.N <= l * s.d
        a, den = s.E(l, i + 1)
        phi = float(np.nextafter(a / (den * s.d), np.inf))
        best = None
        for c in range(i + 2, s.d + 2):
            z, _ = s.E(l, c)
            q = (z, c - i - 1)
            if best is None or q[0] * best[1] < best[0] * q[1]:
                best = q
            elif c > i + 60:
                break
        pi = min(1.0, float(np.nextafter(best[0] / (den * best[1]), np.inf))) if best else 1.0
        sb = supb(l, i, s.N, s.d, phi, 0.99)
        s.memo[l, i] = r = (pi, phi, sb) + lines(i, s.d, s.k1, s.SG, s.TH, s.ms,
            float(np.nextafter(1.0 / (l + s.k2 + 1), 0)), float(s.N - l), 1)
        return r
    def nums(s, o, B):
        """rigorous A (lower), Lambda_2, Lambda_1 (upper) for the choice o, B upper bound of B'"""
        X = np.array([s.one(l, int(o[l])) if o[l] else (0.0,) * 7 for l in range(s.N)])
        return add(X, o, s.N, s.n, s.k2, B)


@njit(cache=True)
def add(X, o, N, n, k2, B):
    A = 0.0
    L2 = 0.0
    L1 = 0.0
    for l in range(1, N):
        if o[l] == 0:
            continue
        pi, phi, sb, c0, c1, W0, W1 = X[l]
        if c0 <= 0:
            continue
        lt = float(l + k2)
        m2 = (lt + 1) * (lt + 1)
        sg = min(U(n * phi), U(B * sb))
        w = U(U(c0 * pi) + U(c1 * sg))
        chi = D((lt * lt * (N - 1.0) + 2.0 * l * lt + l * (N - l)) / (N * lt * lt))
        br = U((2.0 * N * l + k2 * (N - 1.0)) / (2.0 * N * lt))
        z = D(D(c0 * chi) - U(U(2 * w) * br))
        if z <= 0:
            continue
        A = D(A + D(D(lt * lt / m2) * z))
        L2 = U(L2 + U(U(lt / m2) * w))
        L1 = U(L1 + U(U(W0 + U(W1 * sg)) / 2))
    return (D(A / (N - 1)), L2, L1)


LG = np.array([math.lgamma(k + 1) for k in range(2200)])


def Bpr(H, k1, d):
    """rational B'>=min over r0 of (1+2H)/r0^2+k1/(d(1-r0)), one r0 chosen"""
    H = Fr(H)
    if k1 == 0:
        return 1 + 2 * H
    r = np.linspace(0.3, 0.995, 2000)
    r0 = Fr(float(r[np.argmin((1 + 2 * float(H)) / r ** 2 + k1 / d / (1 - r))]))
    return (1 + 2 * H) / r0 ** 2 + Fr(k1, d) / (1 - r0)


def fup(q):
    return float(np.nextafter(float(q), np.inf))


class Req:
    def __init__(s, f):
        d = json.load(open(f))
        s.c = d['cells']
        s.R = {int(n): r for n, r in d['R'].items()}


def check(row, kap, Rq, ratio=1.1, want=None):
    """smallest rigorous margin over all H cells and all H_K1. kap Fraction. Regions: H_K2=kap H; H_K1 from max(0,(1-kap)H-HL) to R(H)+err (above: first steps); k1=0: only H<=HL/(1-kap)."""
    n, k1, k2, d, N = (row.n, row.k1, row.k2, row.d, row.N)
    kap = Fr(kap) if k2 else Fr(0)
    c = Rq.c
    R = Rq.R[n]
    err = Fr(k1 * (k1 - 1), 4 * n * (n - k1))
    HL = (Fr(N, d) - Fr(N, n)) / (2 * (1 - Fr(1, d)))
    M = Fr(1, d)
    cells = []
    for j in range(len(c) - 1):
        if R[j] is None:
            continue
        a, b = (Fr(c[j]), Fr(c[j + 1]))
        Ra, Rb = (Fr(R[j][0]), Fr(R[j][1]))
        if k1 == 0:
            if (1 - kap) * a > HL:
                continue
            x = min(b, HL / (1 - kap))
            Rb = Ra + (Rb - Ra) * (x - a) / (b - a)
            cells.append((a, x, Ra, Rb, Fr(0), Fr(0)))
            continue
        ha, hb = ((1 - kap) * a - HL, (1 - kap) * b - HL)
        if ha < 0:
            # lower than the true lower end: safe
            ha = hb = Fr(0)
        if ha >= Ra + err and hb >= Rb + err:
            continue
        cells.append((a, b, Ra, Rb, min(ha, Ra + err), min(hb, Rb + err)))
    worst = (9.0, None, None)
    g = []
    for q in cells:
        if g and q[0] <= g[0][0] * Fr(ratio):
            g.append(q)
        else:
            if g:
                worst = min(worst, group(row, g, kap, err, M, want), key=lambda z: z[0])
            g = [q]
    if g:
        worst = min(worst, group(row, g, kap, err, M, want), key=lambda z: z[0])
    return worst


def group(row, g, kap, err, M, want):
    n, k1, k2, N = (row.n, row.k1, row.k2, row.N)
    B = Bpr(g[-1][1], k1, row.d)
    if k1 == 0:
        # sum of the light squares <= N/d
        B = min(B, Fr(N, row.d))
    Bf = fup(B)
    best = (-9.0, None, None)
    def mg(A, L2, L1, H, h, R):
        return h - err + A * ((1 - M) * (H - h - kap * H) - Fr(k1 + k2, N) * (h + kap * H)) - (kap * H
            + Fr(k2, N)) * L2 - L1 - R
    for pieces in (1, 2, 4, 8) if k1 else (1,):
        w = (9.0, None, None)
        for p in range(pieces):
            f = (Fr(p, pieces), Fr(p + 1, pieces))
            cor = [(H, hl + x * (R + err - hl), R) for a, b, Ra, Rb, ha, hb in g for H, R, hl in ((a, Ra, ha),
                (b, Rb, hb)) for x in (f if k1 else (Fr(0),))]
            bp = (-9.0, None, None)
            tr = [cor[0], cor[-1]] if k1 else [cor[-1]]
            for it in range(4):
                # choose the levels for the worst corner found so far
                H, h, R = tr[-1] if it else tr[0]
                hk = kap * H
                o, *_ = pick(*row.T, N, n, k2, Bf, float((1 - M) * (H - h - hk) - Fr(k1 + k2, N) * (h + hk)),
                    float(hk + Fr(k2, N)))
                A, L2, L1 = map(Fr, row.nums(o, Bf))
                if A <= 0:
                    break
                m = [mg(A, L2, L1, *z) for z in cor]
                j = min(range(len(m)), key=lambda q: m[q])
                z = (math.nextafter(float(m[j]), -9), float(cor[j][0]), float(cor[j][1]), float(A), float(L2),
                    float(L1))
                if z[0] > bp[0]:
                    bp = z
                if cor[j] in tr[:1 if it == 0 else 9]:
                    break
                tr.append(cor[j])
            w = min(w, bp, key=lambda q: q[0])
        best = max(best, w, key=lambda q: q[0])
        if best[0] > (0 if want is None else want):
            break
    return best


# ---------- whole ranges: N light columns and a block ka <= k2 <= kb at once
@njit(cache=True)
def addb(X, o, N, nmax, ka, kb, B):
    A = 0.0
    L2 = 0.0
    L1 = 0.0
    for l in range(1, N):
        if o[l] == 0:
            continue
        pi, phi, sb, c0, c1, W0, W1 = X[l]
        if c0 <= 0:
            continue
        la = float(l + ka)
        lb = float(l + kb)
        m2 = (la + 1) * (la + 1)
        sg = min(U(nmax * phi), U(B * sb))
        w = U(U(c0 * pi) + U(c1 * sg))
        chi = D((lb * lb * (N - 1.0) + 2.0 * l * lb + l * (N - l)) / (N * lb * lb))
        br = U((2.0 * N * l + ka * (N - 1.0)) / (2.0 * N * la))
        z = D(D(c0 * chi) - U(U(2 * w) * br))
        if z <= 0:
            continue
        A = D(A + D(D(la * la / m2) * z))
        L2 = U(L2 + U(U(la / m2) * w))
        L1 = U(L1 + U(U(W0 + U(W1 * sg)) / 2))
    return (D(A / (N - 1)), L2, L1)


def cells(Rq, ns):
    c = np.array(Rq.c)
    R = np.array([[(-9.0, -9.0) if x is None else x for x in Rq.R[n]] for n in ns]).max(0)
    return (c[:-1], c[1:], R[:, 0], R[:, 1])


def block(row, ka, kb, ns, kap, Rq, ratio=1.1):
    N, k1, d = (row.N, row.k1, row.d)
    nmax, nmin = (max(ns), min(ns))
    kap = kap if kb else 0.0
    M = 1 / d
    HL = (N / d - N / nmax) / (2 * (1 - M)) * (1 + 1e-13)
    err = k1 * (k1 - 1) / (4 * nmin * (nmin - k1))
    a, b, Ra, Rb = cells(Rq, ns)
    ok = Ra > -5
    if k1 == 0:
        ok &= (1 - kap) * a <= HL * (1 + 1e-12)
        a, b, Ra, Rb = [z[ok] for z in (a, b, Ra, Rb)]
        x = np.maximum(np.minimum(b, HL / (1 - kap) * (1 + 1e-13)), a)
        Rb = Ra + (Rb - Ra) * (x - a) / (b - a)
        b = x
        ha = hb = 0 * a
    else:
        a, b, Ra, Rb = [z[ok] for z in (a, b, Ra, Rb)]
        ha, hb = ((1 - kap) * a - HL - 1e-13, (1 - kap) * b - HL - 1e-13)
        neg = ha < 0
        ha = np.where(neg, 0, ha)
        hb = np.where(neg, 0, hb)
        q = ~((ha >= Ra + err + 1e-12) & (hb >= Rb + err + 1e-12))
        a, b, Ra, Rb, ha, hb = [z[q] for z in (a, b, Ra, Rb, ha, hb)]
        ha = np.minimum(ha, Ra + err)
        hb = np.minimum(hb, Rb + err)
    w = (9.0, 0.0, 0.0)
    s = 0
    while s < len(a):
        e = s
        while e < len(a) and a[e] <= a[s] * ratio:
            e += 1
        g = slice(s, e)
        s = e
        B = (1 + 2 * b[g][-1]) * (1 + 1e-13)
        if k1:
            r = np.linspace(0.3, 0.995, 2000)
            B = (B / r ** 2 + k1 / d / (1 - r)).min() * (1 + 1e-12)
        else:
            B = min(B, N / d * (1 + 1e-13))
        best = (-9.0, 0.0, 0.0)
        for P in (1, 2, 4, 8) if k1 else (1,):
            wp = (9.0, 0.0, 0.0)
            for p in range(P):
                f = (p / P, (p + 1) / P) if k1 else (0.0,)
                H = np.concatenate([np.concatenate([a[g], b[g]]) for x in f])
                R = np.concatenate([np.concatenate([Ra[g], Rb[g]]) for x in f])
                h = np.concatenate([np.concatenate([ha[g] + x * (Ra[g] + err - ha[g]), hb[g]
                    + x * (Rb[g] + err - hb[g])]) for x in f])
                bp = (-9.0, 0.0, 0.0)
                used = set()
                j = 0
                for it in range(4):
                    if j in used:
                        break
                    used.add(j)
                    xA = (1 - M) * (H[j] - h[j] - kap * H[j]) - (k1 + kb) / N * (h[j] + kap * H[j])
                    o, *_ = pick(*row.T, N, nmax, kb, B, xA, kap * H[j] + kb / N)
                    X = np.array([row.one(l, int(o[l])) if o[l] else (0.0,) * 7 for l in range(N)])
                    A, L2, L1 = addb(X, o, N, nmax, ka, kb, B)
                    if A <= 0:
                        break
                    m = h - err + A * ((1 - M) * (H - h - kap * H) - (k1 + kb) / N * (h + kap * H)) - (kap * H
                        + kb / N) * L2 - L1 - R - 1e-09
                    j = int(m.argmin())
                    bp = max(bp, (float(m[j]), float(H[j]), float(h[j])))
                    if bp[0] > 0:
                        break
                wp = min(wp, bp)
                if wp[0] <= 0:
                    break
            best = max(best, wp)
            if best[0] > 0:
                break
        w = min(w, best)
        if w[0] <= 0:
            return w
    return w


def split(K):
    o = [(0, 0)]
    a = 1
    while a <= K:
        b = min(K, a + a // 6)
        o.append((a, b))
        a = b + 1
    return o


ROWS = [(0, 5, '.12', 100, 105, 150, 1), (0, 5, '.115', 100, 151, 999, 1), (0, 5, '.224', 200, 210, 999, 1),
    (0, 5, '.262', 300, 315, 999, 2), (1, 3, '.026', 100, 151, 200, 1), (1, 3, '.100', 200, 207, 999, 1), (1,
    3, '.185', 300, 310, 999, 2)]
SINGLE = [(60, 1, 48), (80, 1, 61), (80, 2, 63), (151, 1, 97), (151, 3, 113)]


if __name__ == '__main__':
    Rq = Req(os.path.join(HERE, '..', 'enough', 'requirement.json'))
    SG = nodes()
    t0 = time.time()
    good = True
    arg = sys.argv[1:] or ['single'] + [str(i) for i in range(1, 8)]
    if 'single' in arg:
        for n, k1, d in SINGLE:
            TH, ms = roots(d, k1, SG)
            m = check(Row(n, k1, 0, d, SG, TH, ms, pretab(d, k1, SG, TH, ms, 3)), 0, Rq)
            good = good and m[0] > 0
            print('n = %d, k1 = %d, k2 = 0, d = %d:' % (n, k1, d), 'smallest margin %.5f' % m[0]
                if m[0] < 8 else 'only first steps are needed', 'HOLDS' if m[0] > 0 else 'FAILS', flush=True)
    for a in arg:
        if a == 'single':
            continue
        r, _, lim = a.partition(':')
        k1, e, sh, d, n1, n2, ist = ROWS[int(r) - 1]
        kap = float(sh)
        TH, ms = roots(d, k1, SG)
        PT = pretab(d, k1, SG, TH, ms, 3)
        w = (9.0,)
        seen = 0
        bad = 0
        t1 = time.time()
        # row:i/m takes every m-th N
        part = [int(z) for z in lim.split('/')] if lim else [0, 1]
        for N in range(n2 - k1 - part[0], n1 - k1 - e * n1 // 100 - 1, -part[1]):
            ks = [k for k in range(e * n2 // 100 + 1) if n1 <= N + k1 + k <= n2 and k <= e * (N + k1
                + k) // 100]
            if not ks:
                continue
            row = None
            for a_, b_ in split(max(ks)):
                q = [k for k in ks if a_ <= k <= b_]
                if not q:
                    continue
                assert q == list(range(q[0], q[-1] + 1))
                if row is None:
                    row = Row(N + k1 + ks[-1], k1, ks[-1], d, SG, TH, ms, PT, ist)
                    assert row.N == N
                m = block(row, q[0], q[-1], [N + k1 + k for k in q], kap, Rq) + (N, q[0], q[-1])
                seen += len(q)
                w = min(w, m)
                bad += m[0] <= 0
            if (N - part[0]) % (50 * part[1]) == 0:
                print('   N = %d, smallest margin so far %.5f, %.0fs' % (N, w[0], time.time() - t1),
                    flush=True)
        good = good and bad == 0
        print('n = %d to %d, k1 = %d, k2 <= .0%d n, share %s, d = %d%s: %d pairs (n,k2),' % (n1, n2, k1, e,
            sh, d, '' if part[1] == 1 else ', part %d of %d' % (part[0] + 1, part[1]), seen),
            'smallest margin %.5f at H = %.4f, N = %d' % (w[0], w[1], w[3])
            if w[0] < 8 else 'only first steps are needed', 'HOLDS' if bad == 0 else 'FAILS',
            '%.0fs' % (time.time() - t1), flush=True)
    print('ALL ROWS HOLD' if good else 'FAILURE')
