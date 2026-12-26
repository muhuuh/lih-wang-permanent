"""Second program for Theorem 1 (every order n >= 4300), written from the formulas of
part6_large_orders.md and not from levels.py. Double precision: +, -, *, / and the square root are
rounded correctly, and after every operation the result is moved one step in the safe direction.
The program uses other intervals of H and other constants than levels.py. It does not read
thresholds.txt or price_table.txt: it makes its own table for inequality (6.3), and its numbers
tau_k are in thresholds_second.txt.

    python levels_second.py                      all intervals of H
    python levels_second.py PART PARTS           only every PARTS-th interval, PART = 0, 1, ...
    python levels_second.py search PART PARTS    finds the numbers tau_k again and prints the lines of
                                                 thresholds_second.txt. This takes much longer
"""
import math
import sys
from fractions import Fraction as Fr
from pathlib import Path
import numpy as np
from numba import njit

n0 = 4300
ROOM = .0001                            # more than what Proposition 3 needs
C0 = .6137                              # <= 2(1 - log 2) = .613705...
assert C0 < 2*(1 - math.log(2)) - 1e-9


@njit(cache=True)
def U(x): return np.nextafter(x, np.inf)            # one step up


@njit(cache=True)
def D(x): return np.nextafter(x, -np.inf)           # one step down


GAMMA = float(U(U(4/D(3*D(math.sqrt(3))))))         # >= 4/(3 sqrt 3)


# The table for (6.3): rows (z, a0, a1, a2, a3), valid for all t >= z/10

@njit(cache=True)
def power(x):
    """a lower bound for x^(2/3), x >= 0"""
    if x <= 0:
        return 0.
    y = D(x*x)
    r = y**(1/3)*(1 - 1e-15)
    while U(U(r*r)*r) > y:
        r *= 1 - 1e-15
    return r


@njit(cache=True)
def valid(a0, a1, a2, a3, s, limit):
    """x - (a0 x u)^(2/3) <= a1 (x-u)^2 + a2 (1-x)^2 + a3 (1-x)(1+su) for 0 <= x, u <= 1, by halving the
    square. For u > 1 the left side is <= 0, since a0 >= 1. The corners of the parts are exact doubles."""
    todo, parts = [(0., 1., 0., 1.)], 0
    while len(todo):
        x0, x1, u0, u1 = todo.pop()
        parts += 1
        if parts > limit:
            return False
        left = U(x1 - power(D(D(a0*x0)*u0)))
        if left <= 0:
            continue
        d, e = max(0., D(x0 - u1), D(u0 - x1)), 1. - x1
        if left <= D(D(D(a1*D(d*d)) + D(a2*D(e*e))) + D(D(a3*e)*D(1. + D(s*u0)))):
            continue
        if x1 - x0 >= u1 - u0:
            m = (x0 + x1)/2
            todo.append((x0, m, u0, u1))
            todo.append((m, x1, u0, u1))
        else:
            m = (u0 + u1)/2
            todo.append((x0, x1, u0, m))
            todo.append((x0, x1, m, u1))
    return True


def table():
    """For many a0, a1, a2 the smallest a3 for which `valid` succeeds"""
    rows = []
    q = np.linspace(.5, .9995, 3000)
    for z in range(10):
        s = float(D(z/(10. - z))) if z else 0.
        for a0 in (1.02, 1.045, 1.07, 1.1, 1.14, 1.2):
            least = float(np.interp(-a0, -3*3**.5*np.sqrt(q)*(1 + 2*q)**-1.5, 1/((1 + 2*q)*(1 - q))))
            for factor in (1.15, 1.6, 2.5, 4., 8.):
                for a2 in (0., .12, .24, .4):
                    a1, low, high = round(least*factor, 3), 0., 2.
                    if not valid(a0, a1, a2, high, s, 40000):
                        continue
                    while high - low > .02*high + .0005:
                        m = (low + high)/2
                        if valid(a0, a1, a2, m, s, 40000):
                            high = m
                        else:
                            low = m
                    rows.append((z, a0, a1, a2, high))
    return np.array(rows)


# The numbers q of Lemma P, with 4 sqrt(q) (1+2q)^(-3/2) and 1/((1+2q)(1-q)) rounded up
q_list = np.linspace(.5, .985, 24)
Q_FIRST = np.array([float(U(U(4*U(math.sqrt(q)))/D(D(1 + 2*q)*D(math.sqrt(D(1 + 2*q)))))) for q in q_list])
Q_SECOND = np.array([float(U(1/D(D(1 + 2*q)*D(1 - q)))) for q in q_list])
# the pairs (c, w) that are tried in the budget
PAIRS = np.array([(c, w) for c in (0., .3, .7, 1.1, 1.5) for w in (.06, .1, .16, .24, .34)])


@njit(cache=True)
def lam(y):
    """a lower bound for lambda(y) of (8.2), 0 <= y < 1"""
    pos, neg, pu, pl = 1., 0., 1., 1.
    for i in range(1, 10):
        pu, pl = U(pu*y), max(0., D(pl*y))
        if i % 2:
            neg = U(neg + U(2*pu/(i + 2)))
        else:
            pos = D(pos + D(2*pl/(i + 2)))
    return D(pos - neg)


@njit(cache=True)
def budget(t1, c, w, v, W, K, R0, il, S0):
    """an upper bound for the second number in the definition of Z in (7.1), with the choice (6.7)
    at t1; il >= 1/l and S0 >= t(1-t)y. Infinity if the choice is not certainly allowed."""
    cw, w2 = U(c*w), D(w*w)
    if cw >= 1 or w2 <= il:
        return np.inf
    f, f_ = U(1/D(1 - cw)), D(1/U(1 - D(c*w)))          # 1/(1-cw) from above and from below
    f0, f1 = U(U(1/D(1 + c)) + U(w*f)), U(U(2*U(1 - w))*f)
    g = c - 2 + w                                       # its rounding error is far below 1e-15
    if g < -1e-9:
        h_, h = D(D(-g - 1e-15)*f_), U(U(-g + 1e-15)*f)
        b_ = D(D(D(2*D(1 - w))*f_) - U(U(2*h)*v))
        if b_ < 0:
            return np.inf
        b1, b2, d = U(f1 - D(D(2*h_)*v)), 0., t1 - v
        b0 = U(U(f0 + U(f1*v)) - D(h_*D(v*v)))
        b0 = U(b0 + (U(b1*U(d)) if d >= 0 else -D(b_*D(-d))))
    elif g > 1e-9:
        b2 = U(U(g + 1e-15)*f)
        b0, b1 = U(U(f0 + U(f1*t1)) + U(b2*U(t1*t1))), U(f1 + U(U(2*b2)*t1))
    else:
        return np.inf
    if b0 >= 2 or b0 < 0:
        return np.inf
    x = U(U(b0*W) + U(U(2 - b0)*min(W, U(K + U(R0*U(U(w*w)/D(w2 - il)))))))
    return U(U(x + U(b1*U(math.sqrt(U(U(w*W)*S0))))) + U(U(b2*w)*S0))


@njit(cache=True)
def number(n, k, h, H, b, c, e, cells, TABLE, START, Q_FIRST, Q_SECOND, PAIRS):
    """A lower bound for the number R of (8.3) with b = b_-, c = b_+"""
    N = float(n - k)
    iV = U(1/D(2*h))
    start = D(b - U(k*k/D(D(4.*n*N)*h)))
    a = U(math.sqrt(U(U(2*H)*e)))
    u = U(U(n*a)/(n - 1))
    if u >= .999:
        return start
    s = p = 1.
    for i in range(1, 8):
        p = U(p*u)
        s = U(s + U(2*p/((i + 1)*(i + 2))))
    kappa = U(U(n/(n - 1.))*U(s + U(U(2*U(p*u))/9)))
    kb, kV = U(k*c), U(k*iV)
    y = D(D(D(1 - b)/kappa) - U(kb/N))
    if y <= 0:
        return start
    Om = U(c + U(kV/n))
    X = min(kV, U(kb + U(U(k*k*iV)/n)))
    nN = U(n/N)
    total = rise = before = 0.
    for i in range(1, cells - 1):
        t, t1 = D(i/cells), U((i + 1)/cells)
        w, w1, it = U(1 - t), D(1 - t1), U(1/t)         # 1 - t from above, 1 - t1 from below, 1/t
        l = D(t*N)
        il = U(1/l)
        ip = U(n*il)
        ap = U(a + min(a, U(math.sqrt(U(U(1 - D(l/n))*il)))))
        f = 0.
        if ap < .999:
            L = lam(ap)
            r = U(w*it)                                 # (1-t)/t
            Ph = U(U(nN*nN)*U(kb + U(y*r)))
            K = min(kV, U(U(Om*ip) + U(math.sqrt(U(U(k*Om)*Ph))))) if k else 0.
            tV, tl, il2 = U(iV*it), U(it*il), U(2*il)
            R0 = U(w*U(U(L*y)/C0))
            W = U(U(K + U(w*tV)) + R0)
            fixed = U(U(U(il2*U(tV + y)) + U(U(U(ap*ap) + il2)*y)) + U(iV*tl))
            if D(y - fixed) > 0:
                B, S0 = 2*W, U(U(y*t1)*w)
                for j in range(len(PAIRS)):
                    for v in (t1, min(1., t1 + .08)):
                        B = min(B, budget(t1, PAIRS[j, 0], PAIRS[j, 1], v, W, K, R0, il, S0))
                root = U(math.sqrt(U(U(U(2*B)*U(y*w))*il)))
                M, x0, x1 = np.inf, U(U(ip - 1)*root), U(il2*Ph)
                for j in range(len(Q_FIRST)):           # the first line of (7.2)
                    M = min(M, U(U(Q_FIRST[j]*x0) + U(Q_SECOND[j]*x1)))
                if k:                                   # the second line of (7.2)
                    g, s0, z = U(U(GAMMA*r)*root), U(y*r), 10*i//cells
                    for j in range(START[z], START[z + 1]):
                        x = U(U(U(TABLE[j, 2]*s0) + U(TABLE[j, 3]*X)) + U(TABLE[j, 4]*kV))
                        M = min(M, U(U(TABLE[j, 1]*g) + U(il2*x)))
                left = D(D(D(y - fixed) - U(B*tl)) - U(M/w1))
                if left > 0:
                    f = D(L*left)
        total = D(total + f)
        if f > before:
            rise = U(rise + U(f - before))
        before = f
    return D(D(start + D(total/cells)) - U(rise/N))


def needed(H):
    """Proposition 3, with v <= 2H"""
    for z, x in ((225, .599), (250, .607), (275, .615), (1456, .6221)):
        if Fr(H) <= Fr(z, 1000):
            return float(U(x))


def intervals():
    """[h, H] from .204 to 1.455 with the cuts .225, .25, .275"""
    ends = [float(D(.204))]
    for z, ratio in ((float(D(.225)), 1.03), (float(D(.25)), 1.03), (float(D(.275)), 1.03), (1.1, 1.02), (1.3, 1.012),
                     (1.38, 1.008), (float(U(1.455)), 1.005)):
        s = ends[-1]
        m = max(1, math.ceil(math.log(z/s)/math.log(ratio) - 1e-9))
        ends += [s*(z/s)**(j/m) for j in range(1, m)] + [z]
    return list(zip(ends, ends[1:]))


def check(h, H, goal, cells, tau, args):
    """Lemma 12. Returns how many numbers R were computed, or None if a condition fails."""
    assert tau[0] == 0. and all(x <= y for x, y in zip(tau, tau[1:])) and len(tau) < 1000
    count = 0
    for k, x in enumerate(tau):
        last = k == len(tau) - 1
        top = float(U(goal + U(k*k/D(D(4.*n0*(n0 - k))*h))))
        if x >= top:
            return count
        end = top if last else min(top, tau[k + 1])
        todo = [(0., 0.)] if k == 0 else [(x + (end - x)*i/4, x + (end - x)*(i + 1)/4 if i < 3 else end) for i in range(4)]
        while todo:
            b, c = todo.pop()
            e = float(U(1 - b))
            if k:
                e = min(e, float(U(c/k)))
            if not last:
                e = min(e, max(0., float(U(tau[k + 1] - b))))
            count += 1
            if number(n0, k, h, H, b, c, e, cells, *args) >= goal:
                continue
            if k == 0 or c - b < 1e-7:
                return None
            m = (b + c)/2
            todo += [(b, m), (m, c)]
    return count


# The search for the numbers tau_k. Nothing here has to be proved.

@njit(cache=True)
def next_tau(k, h, H, goal, x, top, parts, cells, TABLE, START, Q_FIRST, Q_SECOND, PAIRS):
    """the smallest b + e that is not covered, or 9 if everything is covered"""
    best = 9.
    for z in range(1 if k == 0 else parts):
        b, c = (0., 0.) if k == 0 else (x + (top - x)*(z/parts), x + (top - x)*((z + 1)/parts))
        if b >= best:
            break
        cap = 1. if k == 0 else min(1 - b, c/k)
        if number(n0, k, h, H, b, c, cap, cells, TABLE, START, Q_FIRST, Q_SECOND, PAIRS) >= goal:
            continue
        low, high = 0., min(cap, best - b)
        if number(n0, k, h, H, b, c, high, cells, TABLE, START, Q_FIRST, Q_SECOND, PAIRS) >= goal:
            continue
        for _ in range(13):
            m = (low + high)/2
            if number(n0, k, h, H, b, c, m, cells, TABLE, START, Q_FIRST, Q_SECOND, PAIRS) >= goal:
                low = m
            else:
                high = m
        best = min(best, b + low)
    return best


def search(h, H, goal, args):
    for cells, parts in ((256, 40), (512, 120), (1024, 240)) if H < 1.3 else ((768, 200), (1536, 400)):
        tau = [0.]
        for k in range(400):
            top = goal + k*k/(4.*n0*(n0 - k)*h)
            if tau[-1] >= top:
                break
            x = next_tau(k, h, H, goal, tau[-1], top, parts, cells, *args)
            if x == 9.:
                break
            if x <= tau[-1] + 2e-7:
                tau = None
                break
            tau.append(x - 1e-7)
        if tau and check(h, H, goal, cells, tau, args):
            return cells, tau
    return None


def main():
    words = sys.argv[1:]
    searching = bool(words) and words[0] == 'search'
    part, parts = (int(x) for x in words[-2:]) if len(words) > 1 else (0, 1)
    rows = table()
    args = (rows, np.array([np.searchsorted(rows[:, 0], z) for z in range(11)]), Q_FIRST, Q_SECOND, PAIRS)
    if searching:
        for z, (h, H) in enumerate(intervals()):
            if z % parts == part:
                found = search(h, H, float(U(needed(H) + ROOM)), args)
                print(z, *([found[0]] + [repr(x) for x in found[1][1:]] if found else ['NOT ENOUGH']), flush=True)
        return
    lines = [s.split() for s in Path(__file__).with_name('thresholds_second.txt').read_text().split('\n') if s and s[0] != '#']
    assert [int(x[0]) for x in lines] == list(range(len(intervals())))
    print(f'n >= {n0}. log P(A) >= (needed + {ROOM}) H(A) on every interval of H')
    print(f'own table for (6.3): {len(rows)} rows, all checked', flush=True)
    ok = True
    for (h, H), (z, cells, *tau) in zip(intervals(), lines):
        if int(z) % parts == part:
            count = check(h, H, float(U(needed(H) + ROOM)), int(cells), [0.] + [float(x) for x in tau], args)
            print(f'H from {h:.6f} to {H:.6f}  needed {needed(H):.4f}  k up to {len(tau):3d}  cells {int(cells):4d}  '
                  + (f'boxes {count:5d}  ok' if count else 'NOT ENOUGH'), flush=True)
            ok = ok and bool(count)
    print('ALL CHECKS PASSED' if ok else 'NOT ENOUGH')


if __name__ == '__main__':
    main()
