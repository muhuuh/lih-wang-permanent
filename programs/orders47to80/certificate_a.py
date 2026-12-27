"""First check of certificate_a.json (Theorem 12.9, nine functions, 1/5 <= s <= 13/20), with integers.

    python certificate_a.py                 all pieces
    python certificate_a.py FILE [first last]

This is the check of ../far/matching_bound.py for Theorem 4.1 (its functions are used, the file is not changed) with another right side:
mu(s) h(a) is replaced by mu_2(s) a^2/2 + mu_3(s) (h(a) - a^2/2). mu_2 and mu_3 are linear in s^2 between the nodes of the certificate.
A run in floating point only proposes the boxes, every decision is repeated with integers. The last line must say RESULT True.
"""
import sys, os, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'far'))
from fractions import Fraction as Q
import matching_bound as M
from matching_bound import at
from polynomials import R, s, a, X, Y, p0, q
NODES = {}
def mupoly(lo, hi, name):
    S, V = NODES['s'], NODES[name]
    for l, h, u, w in zip(S, S[1:], V, V[1:]):
        if l <= lo and hi <= h: be = (w - u) / (h * h - l * l); return q(u - be * l * l) + q(be) * s ** 2
    raise ValueError('a piece crosses a node')
def target(lo, hi):
    """lower bound of (mu_2 a^2/2 + mu_3 (h(a) - a^2/2)) / a: the series of h up to a^8"""
    return mupoly(lo, hi, 'mu2') * a * q(Q(1, 2)) + mupoly(lo, hi, 'mu3') * sum((a ** (k - 1) * q(Q(1, k * (k - 1))) for k in range(3, 9)), R(0))
def build(lo, hi, co, dg):
    """W_b, W_0, W_1, the pairs (A_i, B_i), e and the discriminant, as in matching_bound.py"""
    t = (s - q(lo)) * q(1 / (hi - lo)); it = iter(co)
    E, F2, F3, H2, H3, P2, P3, Q2, Q3 = [[(lambda c0, c1: q(c0) + q(c1) * t)(next(it), next(it)) for _ in range(d + 1)] for d in dg]
    os_ = 1 + s; x = (1 - a) * X; y = (1 - a) * Y; N = lambda v: p0 ** 2 + s * v
    def line(u, w):
        """p0^4 (1+s)^2 (sum of weight * psi)/a without the other entries, and the four slopes divided by s^2"""
        f = u + a; V = lambda L: (at(L, f), at(L, u)); (Ef, Eu), (f2, u2), (f3, u3), (h2, k2), (h3, k3), (pf2, pu2), (pf3, pu3), (qf2, qu2), (qf3, qu3) = map(V, (E, F2, F3, H2, H3, P2, P3, Q2, Q3))
        L0 = p0 ** 2 * (os_ ** 2 * s * f + (1 - f) * (s * os_ * N(f) + s ** 2 * os_ * (f - p0) * Ef) + s ** 2 * ((1 - f) * (a ** 2 * f2 + a ** 3 * f3) + pf2 * (a - a ** 2) + pf3 * (a ** 2 - a ** 3)))
        L0 += s * w * (os_ ** 2 * s * u - u * (s * os_ * N(u) + s ** 2 * os_ * (u - p0) * Eu) + s ** 2 * (-u * (a ** 2 * k2 + a ** 3 * k3) + qu2 * (a - a ** 2) + qu3 * (a ** 2 - a ** 3)))
        sl = lambda ff, fu, gf, gu: p0 ** 2 * ((1 - f) * ff - gf) - s * w * (u * fu + gu)
        return L0, sl(f2, u2, pf2, pu2), sl(f3, u3, pf3, pu3), sl(h2, k2, qf2, qu2), sl(h3, k3, qf3, qu3)
    lr, lc = line(x, y), line(y, x); Z = s * p0 ** 2 * a + N(x) * N(y)
    Wb, r = divmod(Z * (2 * s * os_ ** 2 + 4 * s ** 2 * target(lo, hi)) - lr[0] - lc[0], s ** 2); assert r == 0
    cx = (1 - a) * (1 - X); cy = (1 - a) * (1 - Y); AB = [(lr[1] * x ** 2, lr[2] * x ** 3), (lr[3] * cx ** 2, lr[4] * cx ** 3), (lc[1] * y ** 2, lc[2] * y ** 3), (lc[3] * cy ** 2, lc[4] * cy ** 3)]
    W0, W1, e, ds = at_zero(Wb, E); return Wb, W0, W1, AB, e, ds
def at_zero(Wb, E):
    """W_0 = W_b at a = 0 is the quadratic form of section 4.2 (checked as an identity); W_1 = (W_b - W_0)/a; e; the discriminant"""
    W0 = R({k: v for k, v in Wb.items() if k[1] == 0}); W1, r = divmod(Wb - W0, a); assert r == 0; ex = 1 + at(E, X); ey = 1 + at(E, Y); xi = X - p0; et = Y - p0; B = s * (X * ex + Y * ey - 2 * p0)
    assert W0 == (1 + s) * (p0 * ex * xi ** 2 + p0 * ey * et ** 2 + B * xi * et); return W0, W1, ex, 4 * p0 ** 2 * ex * ey - B ** 2
def load(name):
    J = json.load(open(name)); NODES.clear(); NODES.update({k: [Q(str(x)) for x in J['nodes'][k]] for k in ('s', 'mu2', 'mu3')}); assert all(0 <= NODES[k][0] and all(x <= y for x, y in zip(NODES[k], NODES[k][1:])) for k in ('s', 'mu2', 'mu3'))
    return J['dg'], [(Q(str(l)), Q(str(h)), [Q(round(c * 10000), 10000) for c in v]) for l, h, v in J['pieces']]
def main(piece, default):
    a_ = sys.argv[1:]; dg, P = load(a_[0] if a_ else os.path.join(HERE, default)); P = P[int(a_[1]):int(a_[2])] if len(a_) > 2 else P; good = True; e = P[0][0]; gap = False
    for lo, hi, co in P:
        t = time.time(); ok, o = piece(lo, hi, co, dg); good &= bool(ok); gap |= lo != e; e = hi; print('[%s,%s]' % (lo, hi), 'OK' if ok else 'NOT', ', '.join('%s %s %d boxes' % x for x in o), '%.0f s' % (time.time() - t), flush=True)
    if len(a_) < 3: gap |= (P[0][0], e) != (NODES['s'][0], NODES['s'][-1])
    print('cover [%s,%s] gap %s RESULT %s' % (P[0][0], e, gap, good and not gap)); return good and not gap
if __name__ == '__main__':
    M.build = build; sys.exit(0 if main(M.piece, 'certificate_a.json') else 1)
