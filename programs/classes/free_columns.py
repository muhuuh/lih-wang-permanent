"""Theorem 1 of proofs/free_columns.md, the rows of the table with n >= 1000.

The two rows with one free column and k2 = 0 are in one_free_column.py.

    python free_columns.py

Doubles choose rho = i/d for every point p_j = j/J of the grid. All numbers that enter
the statement are computed again with intervals (intervals.py) and exact integers for the
binomial law. uniform(): all n >= n1 at once. exact(): one order, every level.
"""

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
for q in ('near', 'far', 'enough'):
    sys.path.insert(0, os.path.join(HERE, '..', q))
import sys, math, time
import numpy as np
from intervals import Iv, exp_up, logratio, sumlo, sumup, dn, upw
CELLS = [(0.204, 0.26, 0.6221), (0.26, 0.4, 0.6221), (0.4, 0.7, 0.6221), (0.7, 1.1, 0.6221), (1.1, 1.4545,
    0.6221)]
# S grid, up to 2500
SG = np.concatenate([[2e-05], 2e-05 * 1.045 ** np.arange(1, 425)])


# ---------- numbers of the step bound
def theta(a, S, k):
    """smallest root of th q^2 = a q + a S , q=(1-th)^k (doubles), nan if none below .285"""
    b = a * S
    if k == 0:
        th = a + b
    else:
        th = np.zeros_like(b)
        with np.errstate(all='ignore'):
            for _ in range(4000):
                q = (1 - th) ** k
                nw = np.where(th < 0.3, a / q + b / q ** 2, np.inf)
                if np.nanmax(np.where(np.isfinite(nw), np.abs(nw - th), 0)) < 1e-15:
                    th = nw
                    break
                th = nw
    return np.where(th < 0.2849, th, np.nan)


def cU(i, k, d, S, th, wrap):
    """the numbers of Proposition 3 and Lemma E with u=0; wrap=Iv for intervals, or float arrays. returns c,U,V and the slack of Lemma B"""
    a = wrap(1.0) / wrap(float(i)) if wrap is Iv else 1 / i
    q = 1.0 - th if k else Iv(np.ones_like(S.lo)) if wrap is Iv else 1.0 + 0 * S
    if k:
        q1 = q
        q = q ** k
    rho = wrap(float(i)) / float(d) if wrap is Iv else i / d
    rp = rho * q
    Sp = S * q
    den = 1.0 - 3.5 * th
    X = (1.0 - rp + Sp) / rp
    g2 = 4.0 * th * th * (1.0 - rp) * X / den
    sq = (lambda z: z.sqrt()) if wrap is Iv else np.sqrt
    s = sq(1.0 + g2 / 4.0) - sq(g2) / 2.0
    lam = s * s
    Vb = (1.0 - q) * (1.0 - q) / (4.0 * q)
    L0 = 1.0 - 2.0 * a * (1.0 + S) / 3.0
    M = wrap(1.0) / float(d) if wrap is Iv else 1 / d
    c = 1.0 / ((1.0 + Vb) / (lam * L0) + M * (1.0 + a) * (1.0 + a))
    if k:
        Kp = 2.0 * X / den
        U = float(k) * th * Kp / (2.0 * q * q1)
        V = float(k) * th * th / (4.0 * q * q1)
    else:
        U = V = 0.0 * S
    return (c, U, V, th * q - a - a * S / q)


def slopes(c, U, V, ok, S, I):
    """c(S)>=c0-c1 S, U(S)<=U0+U1 S, V(S)<=V0+V1 S for all S>=0; c falls, U,V rise in S; from the first failure on all three := 0"""
    m = int(np.argmin(ok)) if not ok.all() else len(S)
    assert m < len(S), 'grid of S too short'
    if m == 0:
        return None
    c0, U0, V0 = (c[0], U[0], V[0])
    s = S[:-1]
    if I:
        r = (Iv(c0) - Iv(c[1:m])) / Iv(s[:m - 1]) if m > 1 else Iv(np.zeros(1))
        c1 = max(0.0, r.hi.max(), float((Iv(c0) / Iv(S[m - 1])).hi))
        U1 = max(0.0, float(((Iv(U[1:m]) - Iv(U0)) / Iv(s[:m - 1])).hi.max())) if m > 1 else 0.0
        V1 = max(0.0, float(((Iv(V[1:m]) - Iv(V0)) / Iv(s[:m - 1])).hi.max())) if m > 1 else 0.0
    else:
        c1 = max([0.0, c0 / S[m - 1]] + ([((c0 - c[1:m]) / s[:m - 1]).max()] if m > 1 else []))
        U1 = max([0.0] + ([((U[1:m] - U0) / s[:m - 1]).max()] if m > 1 else []))
        V1 = max([0.0] + ([((V[1:m] - V0) / s[:m - 1]).max()] if m > 1 else []))
    return tuple((float(x) for x in (c0, c1, U0, U1, V0, V1)))


def pre_f(i, k, d):
    th = theta(1 / i, SG, k)
    ok = np.isfinite(th)
    t = np.where(ok, th, 0.1)
    c, U, V, _ = cU(i, k, d, np.where(ok, SG, 0.0), t, float)
    return slopes(c, U, V, ok & (c > 0), SG, False)


_mem = {}


def pre_i(i, k, d):
    if (i, k, d) in _mem:
        return _mem[i, k, d]
    # dummy values where the condition fails
    th = theta(1 / i, SG, k)
    ok = np.isfinite(th)
    t = np.where(ok, th * (1 + 1e-11) + 1e-13, 0.1)
    c, U, V, sl = cU(i, k, d, Iv(np.where(ok, SG, 0.0)), Iv(t), Iv)
    # strict inequality of Lemma B certified
    ok = ok & (sl.lo > 0) & (t < 0.285) & (c.lo > 0)
    _mem[i, k, d] = slopes(c.lo, U.hi, V.hi, ok, SG, True)
    return _mem[i, k, d]


# ---------- binomial law and Lemma 5
def up_ratio(a, b):
    if a == 0:
        return 0.0
    s = b.bit_length() - a.bit_length() + 62
    m = (a << s) // b + 1 if s >= 0 else a // (b << -s) + 1
    return 1e-270 if s > 950 else math.ldexp(float(upw(float(m))), -s)


def bin_i(d, j, J, il):
    """for the list il of i: upper bounds of pi and of phi=E(i+1-X)_+/d, X~Bin(d,j/J), exact integers"""
    cm = min(d + 1, max(il) + 45)
    T = (J - j) ** d
    cum = 0
    E = [0]
    for x in range(cm):
        cum += T
        E.append(E[-1] + cum)
        if x < d:
            T = T * ((d - x) * j) // ((x + 1) * (J - j))
    D = J ** d
    out = []
    for i in il:
        pi = min([1.0] + [up_ratio(E[c], D * (c - i - 1)) for c in range(i + 2, min(i + 45, d + 1) + 1)])
        out.append((pi, up_ratio(E[i + 1], D * d)))
    return out


NB = 240
RB = 0.965


def sup_i(d, J, j, i, phi):
    """arrays j,i,phi: upper bound of sup_{0<b<=1/d} min(phi,psi(b))/b; psi with own t on every cell [b_(h+1),b_h]"""
    j = np.asarray(j, float)[:, None]
    i = np.asarray(i, float)[:, None]
    phi = np.asarray(phi, float)[:, None]
    p = Iv(j) / float(J)
    num = j * d - (i + 1) * J
    assert np.all(num > 0) and np.all(np.abs(num) < 2 ** 52)
    D = Iv(num) / float(J * d)
    b = 1 / d * RB ** np.arange(NB + 1)
    bh = Iv(b[:-1], np.concatenate([[upw(b[0])], b[1:-1]]))
    pf = j / J
    Df = num / (J * d)
    t = (Df + np.sqrt(Df * Df + 4 * pf * b[:-1])) / (2 * pf * b[:-1])
    assert np.all(t * b[:-1] < 1.99)
    ex = Iv(t) * Iv(t) * p * bh / 2.0 - Iv(t) * D - 1.0
    ps = upw(exp_up(ex.hi) / t)
    s = upw(np.minimum(phi, ps) / b[1:]).max(1, keepdims=True)
    tl = (p / D * Iv(np.zeros_like(j), exp_up((-1.0 * D * D / (2.0 * p * float(b[-1])) - 1.0).hi))).hi
    return np.maximum(s, tl)[:, 0]


# ---------- choice in doubles
_LG = np.concatenate([[0.0], np.cumsum(np.log(np.arange(1, 20001)))])


class Tab:
    def __init__(s, k1, d, J=1500, jmin=0.02, jmax=None, ni=260):
        s.k1, s.d, s.J = (k1, d, J)
        ii = np.arange(4, d) if d <= ni else np.unique(np.concatenate([np.arange(4, 60),
            np.round(np.linspace(60, d - 1, ni - 56))]).astype(int))
        L = [(i, pre_f(int(i), k1, d)) for i in ii]
        L = [(i, x) for i, x in L if x]
        s.ii = np.array([i for i, _ in L])
        s.Q = np.array([x for _, x in L]).T
        s.jend = J if k1 == 0 else int(0.99 * J) if jmax is None else jmax
        s.js = []
        s.row = {}
        x = np.arange(d + 1)
        b = np.geomspace(0.0001 / d, 1 / d, 90)[None, :]
        for j in range(max(1, int(jmin * J)), s.jend):
            p = j / J
            w = s.ii * J <= p * d * J * (1 + 1e-13)
            w &= s.ii * J <= j * d
            if not w.any():
                continue
            i = s.ii[w]
            pm = np.exp(_LG[d] - _LG[x] - _LG[d - x] + x * math.log(p) + (d - x) * math.log1p(-p))
            E = np.concatenate([[0.0], np.cumsum(np.cumsum(pm))])
            m = np.arange(1, 45)[None, :]
            C = i[:, None] + 1 + m
            pi = np.minimum(1, np.where(C <= d + 1, E[np.minimum(C, d + 1)] / m, 9.0).min(1))
            phi = E[i + 1] / d
            D = p - (i + 1) / d
            g = D > 1e-09
            DD = np.where(g, D, 1)[:, None]
            t = (DD + np.sqrt(DD * DD + 4 * p * b)) / (2 * p * b)
            ps = np.exp(-t * DD + p * t * t * b / 2 - 1) / t
            sb = np.where(g, (np.minimum(phi[:, None], ps) / b).max(1), 1000000000.0)
            s.js.append(j)
            s.row[j] = (np.nonzero(w)[0], i, pi, sb)
        s.cert = {}
    def best(s, j, B, x, t2, Nf=None):
        a, i, pi, sb = s.row[j]
        Q = s.Q[:, a]
        p = j / s.J
        sg = np.minimum(B * sb, 10000000.0)
        w = Q[0] * pi + Q[1] * sg
        F = Q[0] - 2 * w
        U = Q[2] + Q[3] * sg
        u = U / (1 - p) if Nf is None else np.minimum(U / (1 - p), Nf * (Q[4] + Q[5] * sg))
        v = x * F - t2 * w / p - (u / 2 if s.k1 else 0)
        m = int(v.argmax())
        return (v[m], int(i[m]), F[m], w[m], U[m])
    def certify(s, pairs):
        need = sorted(set(pairs) - set(s.cert))
        by = {}
        for j, i in need:
            by.setdefault(j, []).append(i)
        rows = []
        for j, il in by.items():
            for i, (pi, ph) in zip(il, bin_i(s.d, j, s.J, il)):
                rows.append((j, i, pi, ph))
        for a in range(0, len(rows), 400):
            r = rows[a:a + 400]
            sb = sup_i(s.d, s.J, [z[0] for z in r], [z[1] for z in r], [z[3] for z in r])
            for z, q in zip(r, sb):
                s.cert[z[0], z[1]] = (z[2], float(q))


def Bprime(H1, k1, d):
    """upper bound of B' at H<=H1"""
    if k1 == 0:
        return float((1.0 + 2.0 * Iv(H1)).hi)
    r = np.linspace(0.3, 0.99, 300)
    r0 = float(r[((1 + 2 * H1) / r ** 2 + k1 / d / (1 - r)).argmin()])
    return float(((1.0 + 2.0 * Iv(H1)) / (Iv(r0) * Iv(r0)) + Iv(float(k1)) / float(d) / (1.0 - Iv(r0))).hi)


def choose(T, H0, H1, kap, eps, Nf=None):
    """numbers per grid point for the cell: arrays j, F(lower), w, U, V, c0 (certified), never worse than the earlier choice carried on"""
    B = Bprime(H1, T.k1, T.d)
    x = ((1 - 1 / T.d) * (1 - kap) - kap * eps) * H0
    t2 = kap * H0 + eps
    pick = []
    for j in T.js:
        v, i, F, w, U = T.best(j, B, x, t2, Nf)
        if v > 1e-05 and F > 0:
            pick.append((j, i))
    T.certify(pick)
    st = []
    cur = None
    for j, i in pick:
        q = pre_i(i, T.k1, T.d)
        pi, sb = T.cert[j, i]
        if q is None:
            continue
        assert i * T.J <= j * T.d and i >= 4
        sg = (Iv(B) * Iv(sb)).hi
        w = float((Iv(q[0]) * Iv(pi) + Iv(q[1]) * Iv(sg)).hi)
        F = float((Iv(q[0]) - 2.0 * Iv(w)).lo)
        U = float((Iv(q[2]) + Iv(q[3]) * Iv(sg)).hi) if T.k1 else 0.0
        V = float((Iv(q[4]) + Iv(q[5]) * Iv(sg)).hi) if T.k1 else 0.0
        new = (F, w, U, V, q[0])
        p = j / T.J
        val = lambda z: x * z[0] - t2 * z[1] / p - ((z[2] / (1 - p) if Nf is None else min(z[2] / (1 - p),
            Nf * z[3])) / 2 if T.k1 else 0)
        if cur is None or val(new) > val(cur):
            cur = new
        if val(cur) > 0 and cur[0] > 0:
            st.append((j,) + cur)
    # after the first entry no holes: fill with the current numbers (valid for larger p)
    full = []
    dct = {z[0]: z for z in st}
    c = None
    for j in range(st[0][0], T.jend):
        if j in dct:
            c = dct[j]
        full.append((j,) + c[1:])
    return (B, np.array(full).T)


# ---------- end check
def margin(A, L2, L1, M1, kap, kN, k2N, err, k1, H0, H1, c):
    """min over the corners of (4) - c H; all arguments Iv; affine in (H,H_K1), falling in H_K2, k/N, k2/N, L1, L2"""
    r = []
    R = Iv(6221.0) / 10000.0 if c == 0.6221 else Iv(float(c))
    for H in (Iv(H0), Iv(H1)):
        for h in [Iv(0.0), R * H + err] if k1 else [Iv(0.0)]:
            HL = H - h - kap * H
            r.append(float((h - err + A * (M1 * HL - kN * (h + kap * H)) - (kap * H + k2N) * L2 - L1
                - R * H).lo))
    return min(r)


def levelsum(st, J, jend, n, k1, k2):
    """A_M lower, Lambda_2 upper, Lambda_1 upper: every level l' of order n with these k1,k2"""
    N = n - k1 - k2
    lp = np.arange(1, N)
    jj = lp * J // N
    j0 = int(st[0][0])
    m = (jj >= j0) & (jj < jend)
    lp = lp[m].astype(float)
    z = st[:, jj[m] - j0]
    F, w, U, V, c0 = z[1:]
    assert np.all(z[0] * N <= lp * J)
    l = Iv(lp + k2)
    al = l / (l + 1.0)
    a2 = al * al
    Nm = Iv(float(N - 1))
    chi = Nm / float(N) * (1.0 + 2.0 * Iv(lp) / (l * Nm) + Iv(lp * (N - lp)) / (l * l * Nm))
    a = a2 * (Iv(c0) * chi - 2.0 * Iv(w) * (Iv(lp) / l + Iv(float(k2)) * Nm / (2.0 * l * float(N))))
    A = dn(sumlo(a.lo) / (N - 1))
    L2 = sumup((a2 * Iv(w) / l).hi)
    L1 = sumup(np.minimum((Iv(U) / Iv(N - lp)).hi, V)) / 2 if k1 else 0.0
    return (float(A), float(upw(L2)), float(upw(L1)))


def exact(T, n, k2s, kap, cells=CELLS):
    """one order n: every level is summed"""
    k1 = T.k1
    d = T.d
    worst = 9
    kp = Iv(kap[0]) / kap[1]
    for H0, H1, c in cells:
        B, st = choose(T, H0, H1, kap[0] / kap[1], max(k2s) / n, n - k1 - max(k2s))
        for k2 in k2s:
            N = n - k1 - k2
            assert d <= N
            A, L2, L1 = levelsum(st, T.J, T.jend, n, k1, k2)
            assert A > 0
            err = Iv(float(k1 * max(k1 - 1, 0))) / (4.0 * n * (n - k1))
            M1 = 1.0 - 1.0 / Iv(float(d))
            worst = min(worst, margin(Iv(A), Iv(L2), Iv(L1), M1, kp, Iv(float(k1 + k2)) / float(N),
                Iv(float(k2)) / float(N), err, k1, H0, H1, c))
    return worst


def envsums(st, J, jend):
    """envelopes and integrals: I=int F, Lf=int F/p, Lw=int w/p, Lu=int U/(1-p), and end values"""
    j = st[0]
    F = np.minimum.accumulate(st[1][::-1])[::-1]
    w = np.maximum.accumulate(st[2][::-1])[::-1]
    U = np.maximum.accumulate(st[3][::-1])[::-1]
    assert F[0] > 0
    lg = logratio(j, J)
    I = dn(sumlo(F) / J)
    Lf = sumup((Iv(F) * lg).hi)
    Lw = sumup((Iv(w) * lg).hi)
    Lu = sumup((Iv(U[J - 1 - j > 0]) * logratio((J - 1 - j)[J - 1 - j > 0], J)).hi) if U.max() > 0 else 0.0
    p0 = Iv(j[0]) / float(J)
    return (float(I), float(Lf), float(Lw), float(Lu), float(F[-1]), float(w[0]), float(U[0]), p0)


def uniform(T, n1, eps, kap, cells=CELLS):
    """all n>=n1, 0<=k2<=eps n. eps,kap = (numerator,denominator) in integers. Own boundary terms:
       sum_l' F(l'/N)>=N I-Fmax ; sum F/(l'+1)<=Lf+Fmax/(p0 N) ; sum w/(l'+1)<=Lw+w0/(p0 N) ; sum U/(N-l')<=(1+1/(em N))(Lu+U0/((1-p0)N))"""
    k1 = T.k1
    d = T.d
    J = T.J
    kp = Iv(float(kap[0])) / float(kap[1])
    e = Iv(float(eps[0])) / float(eps[1])
    worst = 9
    N = (1.0 - e) * float(n1) - float(k1)
    N = float(N.lo)
    assert d <= N
    kN = (e * float(n1) + float(k1)) / N
    k2N = e * float(n1) / N
    err = Iv(float(k1 * max(k1 - 1, 0))) / (4.0 * n1 * (n1 - k1))
    for H0, H1, c in cells:
        B, st = choose(T, H0, H1, kap[0] / kap[1], eps[0] / eps[1])
        I, Lf, Lw, Lu, Fm, w0, U0, p0 = envsums(st, J, T.jend)
        Lf2 = Iv(Lf) + Iv(Fm) / (p0 * N)
        A = Iv(I) - (Iv(Fm) + 2.0 * Lf2 + 1.0 - Iv(I)) / (Iv(N) - 1.0)
        L2 = Iv(Lw) + Iv(w0) / (p0 * N)
        em = Iv(float(J - T.jend)) / float(J)
        L1 = (Iv(Lu) + Iv(U0) / ((1.0 - p0) * N)) * (1.0 + 1.0 / (em * N)) / 2.0 if k1 else Iv(0.0)
        A = Iv(float(A.lo))
        assert A.lo > 0
        g = margin(A, L2, L1, 1.0 - 1.0 / Iv(float(d)), kp, kN, k2N, err, k1, H0, H1, c)
        worst = min(worst, g)
    return worst


def sharp_cells():
    """cells [H1,H2] with the smaller of L(H2)/H1 and need(n,H2)/H1 for all n>=1000, never above .6221"""
    from from_1000 import LU, requirement
    out = []
    H = 0.204
    while H < 1.4545:
        H2 = round(min(1.4545, H * 1.012 if H < 0.46 else H * 1.02), 4)
        a = LU(H2) if H2 < 0.47 else 9.0
        b = requirement(H2)[0] if H2 > 0.43 else 9.0
        assert b is not None
        out.append((H, H2, min(min(a, b) / H + 1e-05, 0.6221)))
        H = H2
    return out


if __name__ == '__main__':
    t = time.time()
    SC = sharp_cells()
    good = True
    def say(text, g):
        global good
        good = good and g > 0
        print(text, 'smallest margin %.5f' % g, 'HOLDS' if g > 0 else 'FAILS', '%.0fs' % (time.time() - t),
            flush=True)
    # k1, k2 <= eps n, share kappa, d, all n >= n1, table, sharp requirement
    for k1, eps, kap, d, n1, opt, sharp in ((0, (5, 100), (23, 100), 300, 1000, {}, False), (0, (1, 100),
        (9, 100), 100, 1000, {}, False), (1, (3, 100), (9, 100), 300, 1000, dict(jmin=0.03), True), (0,
        (5, 100), (29, 100), 1000, 10 ** 4, dict(jmin=0.01), False), (1, (3, 100), (25, 100), 1000, 10 ** 4, dict(jmin=0.03), True), (3, (1, 1000), (25, 100), 3000, 10 ** 6, dict(jmin=0.03), False)):
        T = Tab(k1, d, **opt)
        g = uniform(T, n1, eps, kap, SC if sharp else CELLS)
        say('every n >= %d: k1 = %d, k2 <= %.3f n, share %.2f, d = %d:' % (n1, k1, eps[0] / eps[1],
            kap[0] / kap[1], d), g)
    for k1, k2, kap, d, opt in ((0, 50, (25, 100), 300, {}), (1, 100, (16, 100), 400, dict(jmax=1499)), (2,
        200, (10, 100), 500, dict(jmax=1499))):
        T = Tab(k1, d, **opt)
        say('n = 1000: k1 = %d, k2 = %d, share %.2f, d = %d:' % (k1, k2, kap[0] / kap[1], d), exact(T, 1000,
            [k2], kap))
    print('ALL ROWS HOLD' if good else 'FAILURE')
