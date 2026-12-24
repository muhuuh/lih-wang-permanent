"""Graph sums with fractions, for the exact check of the identity (2) of part5_near_J.md at
one order n.

A graph is a matrix of edge numbers, given as a tuple of rows. inj(G) is the sum over
different rows i_1, ... and different columns j_1, ... in {1..n} of the product of
X[i_p][j_q]^G[p][q]. All line sums of X are zero, so a row or column with one edge can be
summed out: it gives minus the sum over the other rows or columns in use. Both sides of
(2) become combinations of the inj(G) in which every degree is at least 2, up to the order
of the rows, the order of the columns and transposition. If all coefficients agree, the
identity is proved for this n.
"""

import sys, gzip, json, itertools, time
from fractions import Fraction as F
from math import factorial, comb, prod


def norm(G):
    """cheap ordering"""
    for _ in range(2):
        G = sorted(G, reverse=True)
        G = list(zip(*sorted(zip(*G), reverse=True))) if G and G[0] else G
    return tuple(map(tuple, G))


_can = {}


def canon(G):
    """canonical form under row order, column order, transposition"""
    if G in _can:
        return _can[G]
    best = None
    for H in (G, tuple(zip(*G))):
        # permute the shorter side only
        if len(H) > len(H[0]):
            continue
        for p in itertools.permutations(H):
            # columns as tuples, sorted
            K = tuple(sorted(zip(*p), reverse=True))
            if best is None or K > best:
                best = K
    _can[G] = best
    return best


class Eng:
    def __init__(s, n):
        s.n = n
        s.memo = {}
    def red(s, G):
        """inj(G) as dict canonical graph (all degrees >= 2) -> integer; the empty graph is ()"""
        # G is a list/tuple of rows, may have empty rows/columns
        R = len(G)
        C = len(G[0]) if R else 0
        f = 1
        # empty lines: factor (n - number of the other lines)
        rows = [r for r in G if any(r)]
        for q in range(R - 1, len(rows) - 1, -1):
            f *= s.n - q
        cols = [c for c in zip(*rows) if any(c)] if rows else []
        for q in range(C - 1, len(cols) - 1, -1):
            f *= s.n - q
        if not rows:
            return {(): f}
        G = norm(tuple(zip(*cols)))
        if G not in s.memo:
            s.memo[G] = s._red(G)
        return s.memo[G] if f == 1 else {k: f * x for k, x in s.memo[G].items()}
    def _red(s, G):
        for H, tr in ((G, 0), (tuple(zip(*G)), 1)):
            for a, r in enumerate(H):
                if sum(r) == 1:
                    q = r.index(1)
                    rest = [list(x) for b, x in enumerate(H) if b != a]
                    out = {}
                    for b in range(len(rest)):
                        K = [list(x) for x in rest]
                        K[b][q] += 1
                        for k, x in s.red(K if not tr else list(zip(*K))).items():
                            out[k] = out.get(k, 0) - x
                    return {k: x for k, x in out.items() if x}
        return {canon(G): 1}


def matchings(a, b):
    """partial matchings of 0..a-1 with 0..b-1: list m, m[y] = partner x of y or None"""
    def rec(y, used):
        if y == b:
            yield ()
            return
        for t in rec(y + 1, used):
            yield ((None,) + t)
        for x in range(a):
            if x not in used:
                for t in rec(y + 1, used | {x}):
                    yield ((x,) + t)
    return list(rec(0, frozenset()))


def overlay(G, H, mr, mc):
    """rows of H placed on rows of G (mr) or new; the same for the columns"""
    R = len(G)
    C = len(G[0])
    rr = []
    k = R
    for x in mr:
        if x is None:
            rr.append(k)
            k += 1
        else:
            rr.append(x)
    cc = []
    l = C
    for x in mc:
        if x is None:
            cc.append(l)
            l += 1
        else:
            cc.append(x)
    M = [list(r) + [0] * (l - C) for r in G] + [[0] * l for _ in range(k - R)]
    for a, r in enumerate(H):
        for b, x in enumerate(r):
            if x:
                M[rr[a]][cc[b]] += x
    return M


def addto(D, E, c=1):
    for k, x in E.items():
        D[k] = D.get(k, 0) + c * x


def times_p2(e, D):
    """product of a combination of graph sums with sum X^2 (a double edge)"""
    out = {}
    for G, x in D.items():
        if x == 0:
            continue
        if G not in e.memo_p2:
            t = {}
            if G == ():
                addto(t, e.red([[2]]))
            else:
                for mr in matchings(len(G), 1):
                    for mc in matchings(len(G[0]), 1):
                        addto(t, e.red(overlay(G, ((2,),), mr, mc)))
            e.memo_p2[G] = t
        addto(out, e.memo_p2[G], x)
    return out


def setpart(k):
    if k == 0:
        yield []
        return
    for p in setpart(k - 1):
        for i in range(len(p)):
            yield (p[:i] + [p[i] + [k - 1]] + p[i + 1:])
        yield (p + [[k - 1]])


def powertrace(e, m):
    """tr (X X^T)^m = closed walk of 2m edges, not necessarily different vertices"""
    out = {}
    for P in setpart(m):
        for Q in setpart(m):
            G = [[0] * len(Q) for _ in P]
            pr = {x: i for i, b in enumerate(P) for x in b}
            pc = {x: i for i, b in enumerate(Q) for x in b}
            for t in range(m):
                G[pr[t]][pc[t]] += 1
                G[pr[(t + 1) % m]][pc[t]] += 1
            addto(out, e.red(G))
    return out


# ---------------- flags
def flag_reduce(e, f, i, j, memo={}):
    """flag (row 0, column 0 = cell; i labelled rows, j labelled columns; then unlabelled, all different): unlabelled lines of degree 0 or 1 are summed out"""
    key = (e.n, f, i, j)
    if key in memo:
        return memo[key]
    R = len(f)
    C = len(f[0])
    out = {}
    done = False
    for tr in (0, 1):
        H = f if not tr else tuple(zip(*f))
        lab = i if not tr else j
        for a in range(lab + 1, len(H)):
            d = sum(H[a])
            if d <= 1:
                rest = [list(x) for b, x in enumerate(H) if b != a]
                back = lambda K: tuple(map(tuple, K)) if not tr else tuple(zip(*K))
                if d == 0:
                    addto(out, flag_reduce(e, back(rest), i, j), e.n - len(rest))
                else:
                    q = H[a].index(1)
                    for b in range(len(rest)):
                        K = [list(x) for x in rest]
                        K[b][q] += 1
                        addto(out, flag_reduce(e, back(K), i, j), -1)
                done = True
                break
        if done:
            break
    if not done:
        # order of the unlabelled lines does not matter
        best = None
        for p in itertools.permutations(range(i + 1, R)):
            K = f[:i + 1] + tuple((f[x] for x in p))
            K = tuple(zip(*K))
            K = K[:j + 1] + tuple(sorted(K[j + 1:], reverse=True))
            K = tuple(zip(*K))
            if best is None or K > best:
                best = K
        out = {best: 1}
    memo[key] = {k: x for k, x in out.items() if x}
    return memo[key]


def jcoef(N, i):
    """entries of the projection on functions of i-sets of an N-set with all sums over the i-sets containing a given (i-1)-set equal to 0, by size of the intersection"""
    if i == 0:
        return [F(1)]
    if i == 1:
        return [F(-1, N), 1 - F(1, N)]
    if i == 2:
        c2 = F(N - 3, N - 1)
        c1 = -c2 / (N - 2)
        return [-2 * c1 / (N - 3), c1, c2]
    raise ValueError


def load(fn):
    return json.load(gzip.open(fn, 'rt'))


def pd(M):
    """positive definite: fraction-free elimination (Bareiss), all leading principal minors > 0"""
    M = [list(r) for r in M]
    prev = 1
    for k in range(len(M)):
        if M[k][k] <= 0:
            return False
        for a in range(k + 1, len(M)):
            for b in range(k + 1, len(M)):
                M[a][b] = (M[a][b] * M[k][k] - M[a][k] * M[k][b]) // prev
        prev = M[k][k]
    return True


DD = {1: 7, 2: 2, 3: 2, 4: 1, 5: 1, 6: 1, 7: 1}
