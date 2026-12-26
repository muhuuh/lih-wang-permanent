"""The rows of price_table.txt, with whole numbers only.

    python price_table.py                 all rows, 1 process
    python price_table.py PART PARTS      only every PARTS-th row, starting with number PART = 0, 1, ...

A row consists of a number z = 0, ..., 9 and four numbers a0, a1, a2, a3 in units of 10^-4. It is
checked that inequality (6.3) of part6_large_orders.md holds at t = z/10, hence for all t >= z/10:

    x - (a0 x u)^(2/3)  <=  a1 (x-u)^2 + a2 (1-x)^2 + a3 (1-x)(1 + u z/(10-z))     for 0 <= x <= 1, u >= 0.

For u >= 1 the left side is at most x - x^(2/3) <= 0, because a0 >= 1. The square 0 <= x, u <= 1 is
halved again and again, until on every part an upper bound of the left side is at most a lower
bound of the right side. All numbers are multiples of 2^-45.
"""
import sys
from pathlib import Path

S, D = 2**45, 10**4


def table():
    lines = Path(__file__).with_name('price_table.txt').read_text().split('\n')
    return [tuple(int(x) for x in s.split()) for s in lines if s and s[0] != '#']


def cube_root(x):                       # rounded down
    r = int(round(x**(1/3)))            # only a first guess
    while r**3 > x:
        r -= max(1, (r**3 - x)//(3*r*r + 1))
    while (r + 1)**3 <= x:
        r += 1
    return r


def certain(z, a0, a1, a2, a3, x0, x1, u0, u1):
    """True if the inequality is certain for x0 <= x <= x1 and u0 <= u <= u1"""
    y = a0*x0*u0//(D*S)
    left = x1 - cube_root(y*y*S)
    if left <= 0:
        return True
    d, e = max(0, x0 - u1, u0 - x1), S - x1
    return left <= a1*d*d//(D*S) + a2*e*e//(D*S) + a3*e*((10 - z)*S + z*u0)//(D*(10 - z)*S)


def check(z, a0, a1, a2, a3):
    """Returns whether the row is proved, and the number of parts"""
    if not (0 <= z <= 9 and a0 >= D and min(a1, a2, a3) >= 0):
        return False, 0
    todo, parts = [(0, S, 0, S, 0)], 0
    while todo:
        x0, x1, u0, u1, depth = todo.pop()
        parts += 1
        if certain(z, a0, a1, a2, a3, x0, x1, u0, u1):
            continue
        if depth >= 60 or parts > 3*10**6:
            return False, parts
        if x1 - x0 >= u1 - u0:
            m = (x0 + x1)//2
            todo += [(x0, m, u0, u1, depth + 1), (m, x1, u0, u1, depth + 1)]
        else:
            m = (u0 + u1)//2
            todo += [(x0, x1, u0, m, depth + 1), (x0, x1, m, u1, depth + 1)]
    return True, parts


def main():
    part, parts = (int(x) for x in sys.argv[1:3]) if len(sys.argv) > 2 else (0, 1)
    rows = table()
    ok, total, count = True, 0, 0
    for i, row in enumerate(rows):
        if i % parts == part:
            good, number = check(*row)
            ok, total, count = ok and good, total + number, count + 1
            if not good:
                print('row', i, row, 'NOT PROVED', flush=True)
    print(f'{count} of {len(rows)} rows checked, {total} parts of the square')
    print('ALL CHECKS PASSED' if ok else 'NOT ENOUGH')


if __name__ == '__main__':
    main()
