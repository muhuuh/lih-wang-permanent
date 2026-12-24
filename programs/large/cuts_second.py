"""Second program for sections 4 and 7 of part6_large_orders.md, written from the text only:
the stopping test and the five cuts at n = 5 10^11, in interval arithmetic with 200 bits.

    python cuts_second.py

The printed values of the tables are compared too.
"""

from mpmath import iv, mp, mpf
iv.prec = 200
mp.prec = 200
I = lambda s: iv.mpf(s)
lo = lambda x: mpf(x.a)
up = lambda x: mpf(x.b)
n = I('5e11')
rho = I('.592')
print('== Lemma 8')
for a, b, x, kap, pr in [('.204', '.225', '.060', '.599', '.60648'), ('.225', '.25', '.064', '.607',
    '.60736'), ('.25', '.275', '.100', '.615', '.61531'), ('.275', '1.455', '.182', '.6221', '.62219')]:
    X = I(x)
    vals = []
    for H in (a, b):
        h = I(H)
        assert up(I('.0625') * h) < lo(X - 1 / n)
        v = rho + (1 - rho) * (X - 1 / n - I('.0625') * h) - X ** 2 / (4 * (1 - X) * h)
        vals.append(lo(v))
    m = min(vals)
    print(a, b, [mp.nstr(z, 10) for z in vals], 'min', mp.nstr(m, 10), 'printed', pr, 'ok', m >= mpf(pr) and m
        - mpf(pr) < mpf('1e-5'), '> kappa', m > up(I(kap)))
print('== five cuts')
T = [('810', '.9054', '.0184', '.0578', '.0313', 0), ('9800', '.9833', '.0311', '.0603', '.0511', 0),
    ('28000', '.9914', '.0414', '.0774', '.0709', 1), ('36000', '.9926', '.0532', '.1051', '.0984', 1),
    ('25000', '.9907', '.0777', '.1890', '.1777', 1)]
P = [('.799365', '21.6561', '0', '.0000008', '.22175', '.22175'), ('.867170', '13.9215', '0', '.0000424',
    '.28256', '.50431'), ('.843308', '10.1828', '.078335', '.000879', '.28192', '.78624'), ('.794405',
    '7.4056', '.100225', '.012458', '.26675', '1.05300'), ('.651411', '4.1724', '.159481', '.086237',
    '.13689', '1.18990')]
eta = I('.00002')
Hm = I('1.455')
k = I(0)
Pi = mpf(0)
for t in range(5):
    d, b, de, p, q = map(I, T[t][:5])
    assert 0 < lo(de) and up(de) < lo(q) and (up(q) < lo(p)) and (up(p) < 1)
    M = (1 - de) ** 2 / d
    f = I('.95') * p * p
    eps = iv.exp(-(1 - de) / M * (p - q + q * iv.log(q / p)))
    ell = (q - de) / (1 - de)
    Bs = (q - ell + ell * iv.log(ell / q)) / ((q - ell) ** 2 * (1 - de) ** 3)
    C = b * ((1 - p) ** 2 - 2 * eps - eta)
    c1 = (1 - eta - C) / 2
    c2 = 1 - p - eps - eta - C
    th = I(0) if not T[t][5] else c1 if up(c1) < lo(c2) else c2
    assert lo(c1) >= up(th) - mpf('1e-40') and lo(c2) >= up(th) - mpf('1e-40')
    m = 2 / (M - 1 / n) ** 2
    A = k + 2 * m * M * rho
    # (6.2),(6.3) with K=k H, m0 = m H, S = m M H at H = 1.455
    K, m0, S = (k * Hm, m * Hm, m * M * Hm)
    r1 = (K + m0 + S) / (f * n)
    ok1 = up(r1) <= 1
    ok2 = up(K + d) < lo(f * n)
    ok3 = lo(n - K - m0) >= 1000000.0
    n0 = lo((n - K - m0) / n)
    ss = 4 / (1 - de) ** 4 + 3
    den = p * p * (n - K) - f * n
    ch = (2 * p ** 3 * n + 4 * p * p) / den ** 2
    ok4 = lo(den) > 0 and up(ch) <= lo(eta)
    lam = A / n * (Bs + 1 / (2 * f) + I('.52')) + (1 - b) * k / n + 1 / (I('.204') * n)
    need = (C - I('.6221') + th * iv.mpf(Pi) - lam) / (C + th)
    Bt = lo(need)
    # sum lower bound: B0..Bt with Pi inserted
    Pi_new = lo(iv.mpf(Pi) + iv.mpf(Bt))
    print('t', t, 'C', mp.nstr(lo(C), 9), 'B*', mp.nstr(up(Bs), 9), 'Th', mp.nstr(lo(th), 9), 'which', 'half'
        if up(c1) < lo(c2) else 'one', 'Lam', mp.nstr(up(lam), 7), 'Bt', mp.nstr(Bt, 8), 'sum',
        mp.nstr(Pi_new, 9))
    print('   eps', mp.nstr(up(eps), 5), 'm/n', mp.nstr(up(m / n), 6), 'k/n', mp.nstr(up(k / n), 7), 'load',
        mp.nstr(up(r1), 6), 'N0/n', mp.nstr(n0, 7), 'cheb', mp.nstr(up(ch), 6), 'ss', mp.nstr(up(ss), 6),
        '2 de B*', mp.nstr(up(2 * de * Bs), 6), 'fn', mp.nstr(lo(f * n), 6), 'M', mp.nstr(M.mid, 8))
    assert ok1 and ok2 and ok3 and ok4 and (up(ss) <= 10) and (up(2 * de * Bs) < lo(C)) and (up(m / n) < mpf('.0065')) and (n0 >= mpf('.98'))
    pr = P[t]
    chk = [lo(C) >= mpf(pr[0]) and lo(C) - mpf(pr[0]) < 1e-06, up(Bs) <= mpf(pr[1]) and mpf(pr[1])
        - up(Bs) < 0.0001, lo(th) >= mpf(pr[2]) and lo(th) - mpf(pr[2]) < 1e-06, up(lam) <= mpf(pr[3]),
        Bt >= mpf(pr[4]) and Bt - mpf(pr[4]) < 1e-05, Pi_new >= mpf(pr[5]) and Pi_new - mpf(pr[5]) < 1e-05]
    print('   printed values safe and tight:', chk, 'lam gap', mp.nstr(mpf(pr[3]) - up(lam), 4))
    k = k + A / de + 1 / I('.204')
    Pi = Pi_new
print('k5/n', mp.nstr(up(k / n), 8), up(k / n) < mpf('.0616'), 'k5/n * 1.455', mp.nstr(up(k / n * Hm), 6),
    '2rho', mp.nstr(up(2 * rho), 6))
print('ALL CHECKS PASSED')
