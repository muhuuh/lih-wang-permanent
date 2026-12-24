"""The two one-variable inequalities for order 8, in exact rational arithmetic (python fractions only; no floats decide anything).
(A) f(a) = (1-a)log(1-a), a = (1+X)/8, X in [-1,7], s = X/7 in [-1/7,1], 1-a = (7/8)(1-s).  The log(7/8) terms cancel:
    f(a) - f(1/8) - f'(1/8) X/8 = (7/8)[(1-s)log(1-s)+s] = (7/8) s^2 G(s),  G(s) = sum_{k>=0} s^k/((k+1)(k+2)).
    X^2(c0+c1 X+c2 X^2) = 49 s^2 (c0+7c1 s+49c2 s^2).  So claim (A) <=> G(s) >= 56(c0+7c1 s+49c2 s^2) (s != 0) and c0+c1X+c2X^2 >= 0.
    Lower bound of G by a partial sum with last index odd: s in [0,1]: all terms >= 0; s in [-1,0]: the terms 2m and 2m+1 together are >= 0.
    Positivity of the resulting polynomial on [-1/7,1]: Bernstein coefficients on subintervals, exact.
(B) exp(ell_8(x)) = max_k R_k e^{kx/8}, R_k = (d_{8-k}/d_8)(7/8)^{7k} rational, because e^{-(k/8)h_8} = (7/8)^{7k}.
    Claim: max_k R_k e^{kx/8} >= 1+b x^2 on [0,h_8].  [0,1/(8b)]: k=1, R_1 = 1, e^y >= 1+y.  Rest: subdivision, e^y >= Taylor polynomial (y>=0)."""
import sys, json, math
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
def bern(p, a, b):
    """Bernstein coefficients of the polynomial p (list, low degree first) on [a,b]"""
    n = len(p) - 1; q = [F(0)] * (n + 1)
    for c in reversed(p):                      # Horner with x = a + (b-a)t
        q = [(q[i] * a if i <= n else 0) + (q[i - 1] * (b - a) if i else 0) for i in range(n + 1)]; q[0] += c
    return [sum(F(math.comb(i, j), math.comb(n, j)) * q[j] for j in range(i + 1)) for i in range(n + 1)]
def positive(p, a, b, depth=0):
    """(True, lower bound, pieces) if p > 0 on [a,b] is proved, (False, point, value) if a point with p <= 0 is found"""
    B = bern(p, a, b)
    if min(B) > 0: return True, min(B), 1
    m = (a + b) / 2; vm = sum(c * m ** i for i, c in enumerate(p))
    if vm <= 0 or depth > 40: return False, m, vm
    l = positive(p, a, m, depth + 1)
    if not l[0]: return l
    r = positive(p, m, b, depth + 1)
    return r if not r[0] else (True, min(l[1], r[1]), l[2] + r[2])
def partA(c, K=15):
    c0, c1, c2 = c; p = [F(1, (k + 1) * (k + 2)) for k in range(K + 1)]; assert K % 2 == 1
    for i, x in enumerate((56 * c0, 56 * 7 * c1, 56 * 49 * c2)): p[i] -= x
    q = positive([c0, c1, c2], F(-1), F(7)); return positive(p, F(-1, 7), F(1)), q
def d(m): return F(math.factorial(m), m ** m if m else 1)
R = [d(8 - k) / d(8) * F(7, 8) ** (7 * k) for k in range(9)]
def elow(y, T=40):
    assert y >= 0; s = F(0); t = F(1)
    for k in range(T): s += t; t = t * y / (k + 1)
    return s
def rd(x, q=10 ** 25): return F(math.floor(x * q), q)
def h8_upper():
    """-log(7/8) = sum_k (1/8)^k/k <= partial sum + rest, rest after K terms <= (1/8)^(K+1)/(1-1/8)"""
    K = 30; return 56 * (sum(F(1, 8 ** k * k) for k in range(1, K + 1)) + F(1, 8 ** (K + 1)) * F(8, 7))
def partB(b):
    top = h8_upper(); x0 = 1 / (8 * b); cnt = 0; worst = None
    if x0 > top: x0 = top
    st = [(x0 + (top - x0) * F(i, 64), x0 + (top - x0) * F(i + 1, 64)) for i in range(64)]
    while st:
        lo, hi = st.pop(); cnt += 1; lo_ = rd(lo); L = max(rd(R[k] * elow(k * lo_ / 8)) for k in range(9)); m = L - 1 - b * hi * hi
        if m >= 0: worst = m if worst is None else min(worst, m); continue
        if hi - lo < F(1, 10 ** 7): return False, float(lo), float(m), cnt
        mid = (lo + hi) / 2; st += [(lo, mid), (mid, hi)]
    return True, float(x0), float(worst), cnt
if __name__ == '__main__':
    lo = json.load(open(__file__.replace('\\', '/').rsplit('/', 1)[0] + '/certificates/order8_half.json'))['low']; c = [F(x) for x in lo['c']]; b = F(lo['b']); print('c', c, 'b', b, 'h_8 <=', float(h8_upper()))
    print('R_k', [float(x) for x in R], 'R_1 == 1:', R[1] == 1, 'R_0 == 1:', R[0] == 1)
    a, q = partA(c); print('(A) polynomial bound for G - 56(...) > 0 on [-1/7,1]:', a[0], float(a[1]), 'pieces', a[2], '; c0+c1X+c2X^2 > 0 on [-1,7]:', q[0], float(q[1]))
    print('(B) max_k R_k e^{kx/8} >= 1+b x^2 on [0,h_8]:', partB(b))
    print('controls: (A) with c0 = 9/1000:', partA([F(9, 1000), c[1], c[2]])[0][0], '; with c2 doubled:', partA([c[0], c[1], 2 * c[2]])[0][0], '; (B) with b*1.01:', partB(b * F(101, 100)), '; b*1.001:', partB(b * F(1001, 1000)))
    # cross-check of the formulas by floats, straight from the definitions
    f = lambda a: (1 - a) * math.log(1 - a) if a < 1 else 0.; hn = -56 * math.log(7 / 8); fp = -math.log(7 / 8) - 1; mn = 9; mb = 9
    for i in range(4001):
        X = -1 + 8 * i / 4000; g = f((1 + X) / 8) - f(1 / 8) - fp * X / 8; mn = min(mn, g - X * X * float(c[0] + c[1] * F(X) + c[2] * F(X) ** 2))
        x = hn * i / 4000; ell = max(math.log(d(8 - k) / d(8)) + k / 8 * (x - hn) for k in range(9)); mb = min(mb, (math.exp(ell) - 1 - float(b) * x * x) / (x * x) if x > 0 else 9)
    print('float check from the definitions: min (A) %.3e, min of (exp(ell)-1)/x^2 - b %.4e' % (mn, mb))
