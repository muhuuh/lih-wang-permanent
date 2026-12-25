"""At most four different rows: the finite check of part9_few_different_rows.md, orders 22 to 99.

    python check.py                 all orders
    python check.py 22 25           only the orders from 22 to 25

For every order n and all sizes k <= l <= i <= j with k + l + i + j = n of four groups of equal
columns the program confirms  log P(A) >= enough(H(A))  between the zone near J and the zone far
from J. There are three ways:
  large group   (9.4), if the other three groups are small enough,
  chain         one order of splitting with constant errors, section 9.8,
  certificate   weights for all orders of splitting at once, Proposition 9.10 (certificates/*.json).
The program that found the certificates is not needed. All numbers are computed in double
precision, and every comparison asks for a margin. This is not exact arithmetic.
"""
import glob
import itertools
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'enough'))
import numpy as np
from numba import njit, prange
from small_H import DBf, vrinv

MARGIN = 1e-6                       # every final comparison holds with at least this margin
FIRST, LAST = 22, 99
S = np.array([1, 1.02, 1.04, 1.06, 1.08, 1.1, 1.12, 1.14, 1.18, 1.22])          # values of s in the chains


def table(*path):
    out = {}
    for line in open(os.path.join(HERE, '..', *path), encoding='utf-8'):
        if line[0].isdigit():
            z = line.split()
            out[int(z[0])] = float(z[1])
    return out


V1 = table('near', 'limits.txt')
H1 = table('far', 'limits.txt')
C6 = table('enough', 'constants.txt')
LOGD = [0.0] + [math.lgamma(m + 1) - m*math.log(m) for m in range(1, 200)]       # log d_m


def start(n):
    """H(A) is larger than this number if v(A) > V_1(n)"""
    return n/(n - 1)*V1[n]/2*(1 + (V1[n] - 1)/(3*(n - 1)))*(1 - 1e-9)


def goal(n):
    """Cells [x_i, x_(i+1)] of H and numbers y_i: log P(A) >= y_i is enough on the cell."""
    x = [start(n)]
    while x[-1] < H1[n]:
        x.append(x[-1] + (2e-4 if len(x) < 120 else 1e-3))
    x = np.array(x)
    y = C6[n]*x[1:]                                                             # Proposition 6
    if n <= 45:                                                                 # Proposition 4 with v >= V_1(n)
        D = DBf(n)
        r, t = n/(n - 1), 1/(n - 1)
        v = np.concatenate([np.arange(V1[n], .5, 2e-4), np.arange(.5, 1.1, 1e-3)])
        a, b = v[:-1], v[1:]
        t5 = np.array([D.T5(z) for z in b])
        for i, H in enumerate(x[1:]):
            if H > .5:
                break
            lo, hi = 0., 4*H + 1                                                # inequality (1) of enough.md
            for _ in range(100):
                m = (lo + hi)/2
                lo, hi = (m, hi) if r*m/2*(1 + (m - 1)*t/3) < H else (lo, m)
            hi = min(hi, H/(r/2*(1 - t/3)))*(1 + 1e-10)
            k = a <= hi
            assert b[k][-1] >= hi
            z = np.minimum(np.sqrt(b[k]), vrinv(H/(r*a[k]), -t))
            f = r*b[k]/4 + n/(6*(n - 2))*z*np.where(z > 0, b[k], a[k]) + 3*D.a4/64*b[k]**2 + t5[k]
            y[i] = min(y[i], math.log1p(f.max())*(1 + 1e-10))
    return x[:-1], np.maximum.accumulate(y)


def cut(n, k):
    """c_(n,k) of (9.2)"""
    k = min(k, n - k)
    return (n - 2)/(n - 1) if k == 1 else 1 - k/(n*(k - 1) + 1)


def loss(n, k):
    """E(n,k) of Lemma 9.4"""
    return LOGD[n] - LOGD[n - k] - k*(n - 1)*math.log1p(-1/n) + 1e-12


def large(n, k):
    """lambda of (9.4) for a merged block of size n - k"""
    c = cut(n, k)
    return c/(c + k/n/(1 - 1/(n - k)))


def e0(l, m, s):
    """E_0(s) of (9.9)"""
    d, V = np.array(LOGD), l*m/(l + m)
    i, j = np.meshgrid(np.arange(1, l + 1), np.arange(1, m + 1), indexing='ij')
    x = d[i] + d[j] - d[i + j] + s/(2*V)*(V - i*j/(i + j))
    return max(float(x.max()), s/2) - (LOGD[l] + LOGD[m] - LOGD[l + m]) + 1e-10


# ------------------------------------------------------------------ dependence, section 9.6
BIN = np.array([[float(math.comb(i, j)) for j in range(61)] for i in range(61)])


@njit(cache=True)
def rho_(a, b, c, BIN):
    """The mean of (2X-a)^2 for the law with weights C(a,x) C(b,(a+b)/2-x) C(c,c/2+x-a/2), or -1."""
    Z = 0.
    Y = 0.
    for k in range(a + 1):
        s = 2*k - a
        if abs(s) > b or abs(s) > c or (b - s) % 2 or (c + s) % 2:
            continue
        w = BIN[a, k]*BIN[b, (b - s)//2]*BIN[c, (c + s)//2]
        Z += w
        Y += w*s*s
    return Y/Z if Z > 0 else -1.


@njit(cache=True)
def J_(pA, a, pB, b, rho, q):
    """Formula (9.13)"""
    w = 1 - q
    if a + b == 0:
        return 0.
    uA = (pA*w - (a - pA)*q)/a if a else 0.
    uB = (pB*w - (b - pB)*q)/b if b else 0.
    t = rho*(uA - uB)**2 if a and b else 0.
    if a >= 2:
        t += a/(a - 1)*(1 - rho/a**2)*(pA*(w - uA)**2 + (a - pA)*(q + uA)**2)
    if b >= 2:
        t += b/(b - 1)*(1 - rho/b**2)*(pB*(w - uB)**2 + (b - pB)*(q + uB)**2)
    return .5*(t - (pA + pB)*w*w - (a + b - pA - pB)*q*q)


@njit(cache=True)
def worst(n, am, bm, cm, q, g, X, Y, P, BIN):
    """Largest J + sum g_i K_i - sum_(sets, t) P[set, t] t^size over all configurations with a <= am,
    b <= bm, c <= cm, a + b + c <= n. X[i], Y[i]: the entries 01, 02, 12 of the matrices M+, M- of
    the kernel K_i, as powers."""
    best = -1e9
    N = len(g)
    for a in range(am + 1):
        for b in range(bm + 1):
            if (a + b) % 2:
                continue
            for c in range(a % 2, cm + 1, 2):
                if a + b + c > n:
                    break
                rho = rho_(a, b, c, BIN)
                if rho < 0:
                    continue
                e = P[0, a] + P[1, b] + P[2, c] + P[3, a + b] + P[4, a + c] + P[5, b + c]
                for pA in range(a + 1):
                    for pB in range(b + 1):
                        base = J_(pA, a, pB, b, rho, q) - e
                        for pC in range(c + 1):
                            x = base
                            for i in range(N):
                                x += g[i]*X[i, 0, pA]*X[i, 1, pB]*X[i, 2, pC]*Y[i, 0, a - pA]*Y[i, 1, b - pB]*Y[i, 2, c - pC]
                            if x > best:
                                best = x
    return best


NODES = [0., .2, .35, .5, .6, .7, .8, .9, 1.15, 1.35, 1.6]                       # the values of tau in (9.14)


def powers(kernels, two):
    """The entries of the matrices M+ and M-: Gram matrices of unit vectors in the plane at the angles
    0, pi x/12, pi y/12 (two other blocks) or 0, pi x/12 (one other block)."""
    def entries(v):
        c = [math.cos(math.pi*v[0]/12), math.cos(math.pi*v[1]/12), math.cos(math.pi*(v[0] - v[1])/12)] if two else [math.cos(math.pi*v[0]/12), 1., 1.]
        c = [round(z) if abs(z - round(z)) < 1e-15 else (0. if abs(z) < 1e-15 else z) for z in c]
        return np.array([[z**p if p else 1. for p in range(62)] for z in c])
    g = np.array([k[2] for k in kernels] or [0.])
    assert (g >= 0).all()
    ks = kernels or [[[0, 0], [0, 0], 0.]]
    return g, np.array([entries(k[0]) for k in ks]), np.array([entries(k[1]) for k in ks])


def constant(q, kernels, two):
    """Delta of Lemma 9.8(b) for n <= 41"""
    g, X, Y = powers(kernels, two)
    m = 41
    return worst(41, m, m if two else 0, m if two else 0, q, g, X, Y, np.zeros((6, 90)), BIN) + 1e-9


def linear(n, l, m, others, c, delta):
    """zeta of (9.15): X <= zeta + eta S. c = certificate with eta, r, kernels, theta"""
    M, q, two = l + m, l/(l + m), len(others) == 2
    g, X, Y = powers(c['kernels'], two)
    P = np.zeros((6, 90))
    for j, t, th in c['theta']:
        assert th >= 0
        P[j] += th*np.array([NODES[t]**p if p else 1. for p in range(90)])
    k1, k2 = others if two else (others[0], 0)
    D = worst(n, 2*min(M, k1), 2*min(M, k2), 2*min(k1, k2), q, g, X, Y, P, BIN) + 1e-9
    size = np.array([min(M, k1), min(M, k2), min(k1, k2), min(M, n - M), min(k1, n - k1), min(k2, n - k2)], float)
    mean = np.array([M*k1, M*k2, k1*k2, M*(n - M), k1*(n - k1), k2*(n - k2)])/n

    def f(move):
        x = mean + move
        return D + sum(th*max(0., 1 - x[j]*(1 - NODES[t]**2)/size[j])**size[j] for j, t, th in c['theta'])
    r, eta = c['r'], c['eta']
    if two:                                                                     # corners of a polygon around the disk S = r
        Q = np.array([[1/k1 + 1/M, 1/M], [1/M, 1/k2 + 1/M]])
        lam = float(np.linalg.eigvalsh(Q)[-1])*(1 + 1e-9)
        Li = np.linalg.inv(np.linalg.cholesky(Q).T)
        far = -9.
        R = (1 + 1e-9)/math.cos(math.pi/16)
        for p in range(16):
            u, v = R*math.cos(math.pi*p/8), R*math.sin(math.pi*p/8)
            G = r*Li@(np.array([[1 + u, v], [v, 1 - u]])/2)@Li.T
            x, y, z = G[0, 0], G[1, 1], G[0, 1]
            far = max(far, f(np.array([-x - z, -y - z, z, -(x + y + 2*z), -x, -y])))
    else:
        lam = n/(M*k1)*(1 + 1e-9)
        far = f(np.array([-r/lam, 0, 0, 0, 0, 0]))
    return max(f(np.zeros(6)), far - eta*r, delta - eta*r) + 1e-9, lam


# ------------------------------------------------------------------ chains, section 9.8
def split_tables(n1, delta):
    """b_s and e_s of (9.16) for all splits of blocks with at most n1 - 1 columns"""
    b = np.zeros((n1, n1, 3, len(S)))
    e = np.full((n1, n1, 3, len(S)), 9.)
    h = lambda x: x + (1 - x)*math.log(1 - x) if x < 1 else 1.
    for l in range(2, n1//2 + 1):
        for m in range(l, n1 - l):
            M, q, w = l + m, l/(l + m), m/(l + m)
            V = l*w
            c = max(2*V*(i*h(1/i) - M*h(1/M))/(1 - i/M)**2 for i in (l, m))*(1 + 1e-12)
            R = max(.25, w*w/2)
            E = [e0(l, m, s) for s in S]
            for g in (1, 2):
                d = delta(l, m, g)
                for i, s in enumerate(S):
                    b[l, m, g, i] = min(1., s/(c*(1 + s*R/V)))
                    e[l, m, g, i] = E[i] + s/(2*V)*d
    return b, e


@njit(cache=True)
def surplus(b, x, y):
    """min of b x - y over the cells"""
    r = 1e9
    for i in range(len(x)):
        z = b*x[i] - y[i]
        if z < r:
            r = z
    return r


@njit(cache=True)
def best(b0, e0, b1, e1, b2, e2, x, y):
    """One chain: the smallest coefficient, the sum of the errors, the best choice of both s"""
    r = -9.
    for i in range(1 + len(b1) + len(b2)):
        b = b0 if i == 0 else (b1[i - 1] if i <= len(b1) else b2[i - 1 - len(b1)])
        if b > b0:
            continue
        p = q = 9.
        for j in range(len(b1)):
            if b1[j] >= b and e1[j] < p:
                p = e1[j]
        for j in range(len(b2)):
            if b2[j] >= b and e2[j] < q:
                q = e2[j]
        if e0 + p + q < r + 1e9 and p < 9 and q < 9:
            z = surplus(b, x, y) - e0 - p - q
            if z > r:
                r = z
    return r


@njit(cache=True)
def chains(n, B, E, cu, la, lo, x, y):
    """All sizes of order n: number of sizes, number closed by a large group, by a chain, smallest surplus,
    and the list of the others"""
    one, zero = np.ones(1), np.zeros(1)
    N = big = ch = 0
    low = 9.
    rest = []
    for k in range(1, n//4 + 1):
        for l in range(k, (n - k)//3 + 1):
            for i in range(l, (n - k - l)//2 + 1):
                z = (k, l, i, n - k - l - i)
                N += 1
                r = surplus(la[n - z[3]], x, y) - la[n - z[3]]*lo[n - z[3]]
                if r > 1e-6:
                    big += 1
                    low = min(low, r)
                    continue
                for a in range(4):
                    for b in range(4):
                        if b == a:
                            continue
                        c = 0
                        while c == a or c == b:
                            c += 1
                        d = 6 - a - b - c
                        u, v = min(z[c], z[d]), max(z[c], z[d])
                        if u < 2:
                            continue
                        # the blocks a, b, cd by (9.4)
                        t = z[a] + z[b]
                        r = max(r, best(la[t], la[t]*lo[t], B[u, v, 2], E[u, v, 2], one, zero, x, y))
                        # cut a from the rest, split b from cd, split c from d
                        s, t = min(z[b], u + v), max(z[b], u + v)
                        if s >= 2:
                            r = max(r, best(cu[z[a]], 0., B[u, v, 2], E[u, v, 2], B[s, t, 1], E[s, t, 1], x, y))
                        # cut ab from cd, split a from b, split c from d
                        s, t = min(z[a], z[b]), max(z[a], z[b])
                        if s >= 2:
                            r = max(r, best(cu[s + t], 0., B[u, v, 2], E[u, v, 2], B[s, t, 1], E[s, t, 1], x, y))
                if r > 1e-6:
                    ch += 1
                    low = min(low, r)
                else:
                    rest.append(z)
    return N, big, ch, low, rest


# ------------------------------------------------------------------ certificates, section 9.9
@njit(cache=True)
def D_(a, b):
    r = 0.
    if a > 0:
        r += a*math.log(a/b) if b > 0 else 1e300
    if a < 1:
        r += (1 - a)*(math.log1p(-a) - math.log1p(-b)) if b < 1 else 1e300
    return r


@njit(cache=True)
def below(a, bound, lo):
    """A lower bound for all b in [lo, a] with D(a|b) <= bound"""
    if D_(a, lo) <= bound:
        return lo
    u = max(lo, a - math.sqrt(bound/2)*(1 + 1e-9) - 1e-14)
    w = a
    for _ in range(14):
        m = (u + w)/2
        if D_(a, m) > bound:
            u = m
        else:
            w = m
    return u


@njit(cache=True)
def price(z1, z2, t1, t2, T, om, q):
    """Upper bound for the price R of Lemma 9.6 for all targets z in [z1,z2], theta in [t1,t2]"""
    d = max(abs(t1 - q), abs(t2 - q))
    v2 = T*(z2*d)**2*(1 + 1e-9) + 1e-15
    kz = 4*T/(1 - om)*(z2*d)**2
    zl = max(0., 1 - (1 - z1)/(1 - kz) - 1e-12) if kz < .9 else 0.
    if kz > .05:
        zl = max(zl, below(z1, 2*v2/(1 - om), 0.))
    kt = 2*T*z2*d
    kf = 1/(1 - kt) if kt < .9 else 1e9
    r = T*z2*d*d*(1 + 1e-9) + 1e-15
    lo, hi = t1, t2
    if t1 >= q:
        lo = min(t1, max(q, 1 - (1 - t1)*kf - 1e-12, below(t1, r, q) if t1 > q else q))
    if t2 <= q:
        hi = max(t2, min(q, t2*kf + 1e-12, 1 - below(1 - t2, r, 1 - q) if t2 < q else q))
    B = 2*d*d/(1 - om)
    o = 0.
    for j in range(5):
        x = j/5
        w = (1 - x)**2 - (1 - (j + 1)/5)**2
        a = zl + x*(z1 - zl)
        lj = lo + x*(t1 - lo) if t1 >= q else lo
        hj = hi - x*(hi - t2) if t2 <= q else hi
        A = lj*(1 - lj) if lj > .5 else (hj*(1 - hj) if hj < .5 else .25)
        z = (A + B)/(2*B) if B > 1e-300 else 2.
        z = min(max(z, a), z2)
        o += w/((z*A + z*(1 - z)*B)*(1 + 1e-12) + 1e-13)
    return 1/o


@njit(cache=True)
def beta(y, u):
    """h(y) - h(u) - h'(u)(y - u)"""
    d = y - u
    if abs(d) < 2e-3:
        return d*d/(2*(1 - u)) + d**3/(6*(1 - u)**2) + d**4/(12*(1 - u)**3) + d**5/(20*(1 - u)**4)
    hy = y + (1 - y)*math.log1p(-y) if y < 1 else 1.
    return hy - (u + (1 - u)*math.log1p(-u)) + math.log1p(-u)*d


@njit(cache=True)
def primitive(t, a, b):
    U = 1 - a + a*t
    V = 1 - b*t
    return (U*math.log(U) - U)/a + (V*math.log(V) - V)/b


@njit(cache=True, parallel=True)
def boxes(L, H, u, Bc, Bv, Bk, al, Sw, Sa, Sb, ST, So, Sq, Cw, Cb, Ca, Cd):
    """Lower bounds for the row function on the boxes [L,H] of the masses x_1, x_2, x_3 (x_4 = 1 - sum)."""
    N, d = L.shape
    out = np.empty(N)
    nb_ = len(Bc)
    for i in prange(N):
        lo, hi, mid, G = np.empty(nb_), np.empty(nb_), np.empty(nb_), np.zeros(d)
        for B in range(1, nb_):
            a = b = Bc[B]
            for j in range(d):
                v = Bv[B, j]
                a += v*(L[i, j] if v > 0 else H[i, j])
                b += v*(H[i, j] if v > 0 else L[i, j])
            mid[B] = (a + b)/2
            lo[B] = min(max(a, 0.), 1.)
            hi[B] = min(max(b, 0.), 1.)
        c0 = 0.
        for B in range(1, nb_):
            if al[B] == 0:
                continue
            K, a, b = Bk[B], lo[B], hi[B]
            if al[B] > 0:                                                       # convex: tangent
                y = min(max(mid[B], a), b)
                sl = al[B]*(-math.log1p(-min(y/K, 1 - 1e-12)) + math.log1p(-u))
                c0 += al[B]*K*beta(y/K, u) + sl*(mid[B] - y)
            else:                                                               # concave: chord
                ga, gb = K*beta(a/K, u), K*beta(b/K, u)
                sl = al[B]*(gb - ga)/(b - a) if b - a > 1e-13 else 0.
                c0 += al[B]*ga + sl*(mid[B] - a) if b - a > 1e-13 else al[B]*max(ga, gb)
            for j in range(d):
                G[j] += sl*Bv[B, j]
        for k in range(len(Cw)):                                                # the cuts, Lemma 9.3
            B, p, q = Cb[k], Ca[k], Cd[k]
            y = min(max(mid[B], lo[B]), hi[B])
            sl = Cw[k]*(math.log(1 - p + p*y) - math.log(1 - q*y))
            c0 += Cw[k]*(primitive(y, p, q) - primitive(Bk[B]*u, p, q)) + sl*(mid[B] - y)
            for j in range(d):
                G[j] += sl*Bv[B, j]
        for k in range(len(Sw)):                                                # the splits, Lemma 9.6
            A, B, q = Sa[k], Sb[k], Sq[k]
            t1 = lo[A]/(lo[A] + hi[B]) if lo[A] + hi[B] > 0 else 0.
            t2 = hi[A]/(hi[A] + lo[B]) if hi[A] + lo[B] > 0 else 1.
            R = price(lo[A | B], hi[A | B], t1, t2, ST[k], So[k], q)
            y = (1 - q)*mid[A] - q*mid[B]
            f = Sw[k]*ST[k]/(1 + 2*ST[k]*R)
            c0 += f*y*y
            for j in range(d):
                G[j] += 2*f*y*((1 - q)*Bv[A, j] - q*Bv[B, j])
        for j in range(d):
            c0 -= abs(G[j])*(H[i, j] - L[i, j])/2
        out[i] = c0 - 1e-11
    return out


class Certificate:
    """One line G(A) >= mu H(A) - K for the group sizes g, from weights for cuts, kept blocks and splits.
    A block of groups is a number: the bit a stands for the group a."""

    def __init__(s, c, delta, cov):
        s.g = g = c['g']
        s.n = n = sum(g)
        s.mu = c['mu']
        s.name = tuple(g)
        size = s.size = lambda B: sum(g[a] for a in range(4) if B >> a & 1)
        al = np.zeros(16)
        into, out = {(1, 2, 4, 8): 0.}, {}
        first = K = 0.
        cuts, splits = [], []
        for a in range(4):
            al[1 << a] -= s.mu
        for w, p in c['cut']:
            p = tuple(p)
            assert w >= 0 and p[0] ^ p[1] == 15 and p[0] & p[1] == 0
            first += w
            into[p] = into.get(p, 0.) + w
            k = size(p[0])
            if min(k, n - k) == 1:
                for B in p:
                    al[B] += w*cut(n, 1)*(1 - 1e-12)
            else:
                cuts.append((w*(1 - 1e-12), p[0], (n - 1)/(n*(n - k)), (n - 1)/(n*k)))
        for w, p, B in c['keep']:                                               # B is the merged block
            p = tuple(p)
            assert w >= 0 and B in p and size(B) >= 2 and sum(p) == 15
            first += w
            into[p] = into.get(p, 0.) + w
            K += w*loss(n, n - size(B))
            for Q in p:
                if Q != B:
                    al[Q] += w
        for w, p, A, B, sv, om, eta in c['split']:
            p = tuple(p)
            assert w >= 0 and A & B == 0 and A | B in p and sum(p) == 15 and size(A) >= 2 and size(B) >= 2 and 0 <= om < 1
            if size(A) > size(B):
                A, B = B, A
            child = tuple(sorted([Q for Q in p if Q != A | B] + [A, B]))
            out[p] = out.get(p, 0.) + w
            into[child] = into.get(child, 0.) + w
            l, m = size(A), size(B)
            others = tuple(sorted(size(Q) for Q in p if Q != A | B))
            T = sv/(2*l*m/(l + m))
            if eta == 0:
                assert om == 0
                z = delta(l, m, len(others))
            else:
                z, lam = cov(n, l, m, others, eta)
                res, u = om/len(others), T*eta*lam                              # (9.18)
                assert res > u
                x = 1/n
                sig = T*eta*res/(res - u)*2/(2*(-x - math.log1p(-x))/x**2)*(1 + 1e-9)
                for Q in p:
                    al[Q] -= w*sig
            K += w*(e0(l, m, sv) + T*z + 1e-10)
            splits.append((w, A, B, T, om, l/(l + m)))
        wrong = max(0., first - 1) + sum(max(0., v - into.get(p, 0.)) for p, v in out.items())
        assert wrong < 1e-5
        s.K = K + 3*wrong + 1e-9                                                # G(A) <= 3 may be assumed
        s.al, s.cuts, s.splits = al, cuts, splits
        s.lin = [(0., np.zeros(3))]
        for B in range(1, 16):
            s.lin.append((1., np.array([-1. if not B >> i & 1 else 0. for i in range(3)])) if B & 8
                         else (0., np.array([1. if B >> i & 1 else 0. for i in range(3)])))
        col = lambda t, i, d=float: np.array([x[i] for x in t], d)
        s.args = (1/n, np.array([x[0] for x in s.lin]), np.array([x[1] for x in s.lin]), np.array([1.] + [float(size(B)) for B in range(1, 16)]), al,
                  col(splits, 0), col(splits, 1, int), col(splits, 2, int), col(splits, 3), col(splits, 4), col(splits, 5),
                  col(cuts, 0), col(cuts, 1, int), col(cuts, 2), col(cuts, 3))

    def middle(s, rho):
        """Smallest eigenvalue of the matrix of section 9.9 for |x_a - g_a/n| <= rho, a <= 3"""
        u, Q = 1/s.n, np.zeros((3, 3))
        G = lambda y: beta(y, u)/(y - u)**2
        for B in range(1, 16):
            if s.al[B]:
                K, v = s.size(B), s.lin[B][1]
                r = rho*np.abs(v).sum()/K
                if r:
                    Q += s.al[B]/K*(G(u - r)*(1 - 1e-7) if s.al[B] > 0 else G(u + r)*(1 + 1e-7))*np.outer(v, v)
        for w, B, a, b in s.cuts:
            v = s.lin[B][1]
            r, c = rho*np.abs(v).sum(), s.size(B)/s.n
            Q += w*(a/(1 - a*(1 - c - r)) + b/(1 - b*(c - r)))/2*(1 - 1e-7)*np.outer(v, v)
        for w, A, B, T, om, q in s.splits:
            def rng(X):
                c, r = s.size(X)/s.n, rho*np.abs(s.lin[X][1]).sum()
                return max(0., c - r), min(1., c + r)
            (a1, a2), (b1, b2), (z1, z2) = rng(A), rng(B), rng(A | B)
            R = price(z1, z2, a1/(a1 + b2), a2/(a2 + b1), T, om, q)
            v = (1 - q)*s.lin[A][1] - q*s.lin[B][1]
            Q += w*T/(1 + 2*T*R)*np.outer(v, v)
        return np.linalg.eigvalsh(Q)[0]

    def rows(s):
        """(9.20) for all rows: a matrix near the mean, boxes elsewhere. Returns the number of boxes, or None."""
        rho = next((r for r in (.04, .03, .02, .014, .01, .007, .005, .0035, .0025, .0015, .001, .0005, .0002) if s.middle(r) > 1e-9), None)
        if rho is None:
            return None
        m = np.array(s.g[:3])/s.n
        L = np.array(list(itertools.product(np.arange(16)/16, repeat=3)))
        L = L[L.sum(1) < 1]
        H = L + 1/16
        total = 0
        for depth in range(13):
            k = ~((L >= m - rho) & (H <= m + rho)).all(1)
            L, H = L[k], H[k]
            total += len(L)
            if len(L):
                k = np.concatenate([boxes(L[i:i + 200000], H[i:i + 200000], *s.args) for i in range(0, len(L), 200000)]) < 0
                L, H = L[k], H[k]
            if len(L) == 0:
                return total
            if total > 2e7:
                return None
            C, a, b = (L + H)/2, [], []
            for bits in itertools.product((False, True), repeat=3):
                a.append(np.where(bits, C, L))
                b.append(np.where(bits, H, C))
            L, H = np.concatenate(a), np.concatenate(b)
            k = L.sum(1) < 1
            L, H = L[k], H[k]
        return None


def main(first, last):
    t0 = time.time()
    good = True
    say = lambda *a: print(*a, f'{time.time() - t0:.0f} s', flush=True)
    dep = json.load(open(os.path.join(HERE, 'dependence.json')))
    known, lines = {}, {}

    def delta(l, m, g):
        """Delta of Lemma 9.8: the formulas (a), or for l + m <= 40 the kernels (b)"""
        d = math.gcd(l, m)
        q = l/(l + m)
        plain = 2*q*(1 - q) if g == 2 else (q*(1 - q) + .586*q - q*q/2)/2
        if l + m > 40:
            return plain
        key = (f'{l//d}/{(l + m)//d}', g)
        if key not in known:
            known[key] = min(plain, constant(q, dep['constant'][key[0]][g - 1], g == 2))
        return known[key]

    def cov(n, l, m, others, eta):
        key = (n, l, m, others, eta)
        if key not in lines:
            c = next(c for c in dep['linear'][' '.join(map(str, (n, l, m) + others))] if c['eta'] == eta)
            lines[key] = linear(n, l, m, others, c, delta(l, m, len(others)))
        return lines[key]

    certs = {}
    for f in glob.glob(os.path.join(HERE, 'certificates', '*.json')):
        for c in json.load(open(f)):
            certs[tuple(c['g'])] = c
    small = split_tables(42, delta) if first <= 41 else None
    say(len(known), 'constants Delta for blocks of at most 40 columns confirmed,')
    formulas = lambda l, m, g: 2*l*m/(l + m)**2 if g == 2 else (l*m/(l + m)**2 + .586*l/(l + m) - (l/(l + m))**2/2)/2
    wide = split_tables(100, formulas) if last >= 42 else None
    counts = [0, 0, 0, 0]
    for n in range(first, last + 1):
        x, y = goal(n)
        B, E = small if n <= 41 else wide
        cu = np.array([0.] + [cut(n, k) for k in range(1, n)])
        la = np.array([0.] + [large(n, k) if k < n - 1 else 0. for k in range(1, n)])
        lo = np.array([0.] + [loss(n, k) for k in range(1, n)])
        N, big, ch, low, rest = chains(n, B, E, cu, la, lo, x, y)
        nb_boxes = 0
        for g in rest:
            if g not in certs:
                good = False
                say('NO CERTIFICATE for the sizes', g)
                continue
            c = Certificate(certs[g], delta, cov)
            room = float((c.mu*x - c.K - y).min())
            low = min(low, room)
            k = c.rows() if room > MARGIN else None
            if k is None:
                good = False
                say('FAILURE at the sizes', g, 'room %.6f' % room)
            else:
                nb_boxes += k
        for i, z in enumerate((N, big, ch, len(rest))):
            counts[i] += z
        say(f'order {n}: {N} sizes, {big} by a large group, {ch} by a chain, {len(rest)} by a certificate'
            + (f' ({nb_boxes} boxes)' if rest else '') + f', smallest room {low:.6f},')
    say('together', counts[0], 'sizes,', counts[1], 'by a large group,', counts[2], 'by a chain,', counts[3], 'by a certificate,')
    print('ALL CHECKS PASSED' if good else 'FAILURE')


if __name__ == '__main__':
    a = [int(z) for z in sys.argv[1:]] or [FIRST, LAST]
    main(a[0], a[-1])
