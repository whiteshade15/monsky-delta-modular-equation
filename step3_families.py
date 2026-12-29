#!/usr/bin/env python3
"""Étape 3 rendue vérifiable : pour chaque l in {3,5,7,13}, une famille de Weierstrass explicite
E_t : y^2 = f_t(x) sur F_l[[t]], de fibre spéciale supersingulière de j = j0, telle que
 (i)  l'invariant de Hasse A(t) = coeff. de x^(l-1) dans f_t(x)^((l-1)/2) ait un zéro SIMPLE en t = 0
      (donc la famille est universelle : t est un paramètre de l'anneau de déformation R) ;
 (ii) v_t(j(E_t) - j0) = e = |Aut(E0)|/2.
On calcule aussi |Aut(E0)| directement (changements de variables x -> u^2 x + r, y -> u^3 y sur F_{l^2},
pour une équation y^2 = cubique ; suffisant car l est impair).
Usage : python3 step3_families.py      (calcul exact, sans graine)
"""
P = 40  # précision des séries en t

def smul(a, b, l):
    c = [0] * P
    for i, x in enumerate(a):
        if x:
            for j in range(P - i):
                c[i + j] = (c[i + j] + x * b[j]) % l
    return c
def sinv(a, l):
    assert a[0] % l
    inv0 = pow(a[0], l - 2, l); r = [0] * P; r[0] = inv0
    for n in range(1, P):
        s = sum(a[k] * r[n - k] for k in range(1, n + 1)) % l
        r[n] = (-s * inv0) % l
    return r
def const(c, l): return [c % l] + [0] * (P - 1)
def tser(l): return [0, 1] + [0] * (P - 2)
def val(a):
    return next((i for i, x in enumerate(a) if x), None)

def poly_x(coeffs_series, l):
    """f(x) = sum_k coeffs_series[k] x^k, coefficients séries en t"""
    return coeffs_series
def pmul(f, g, l):
    h = [[0] * P for _ in range(len(f) + len(g) - 1)]
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            ab = smul(a, b, l)
            h[i + j] = [(u + v) % l for u, v in zip(h[i + j], ab)]
    return h

def j_of(a2, a4, a6, l):
    # y^2 = x^3 + a2 x^2 + a4 x + a6
    b2 = [4 * x % l for x in a2]; b4 = [2 * x % l for x in a4]; b6 = [4 * x % l for x in a6]
    b8 = [(u - v) % l for u, v in zip(smul(const(4, l), smul(a2, a6, l), l), smul(a4, a4, l))]
    c4 = [(u - v) % l for u, v in zip(smul(b2, b2, l), [24 * x % l for x in b4])]
    t1 = smul(smul(b2, b2, l), b8, l); t2 = smul(smul(b4, b4, l), b4, l); t3 = smul(b6, b6, l); t4 = smul(smul(b2, b4, l), b6, l)
    disc = [(-a - 8 * b - 27 * c + 9 * d) % l for a, b, c, d in zip(t1, t2, t3, t4)]
    return smul(smul(smul(c4, c4, l), c4, l), sinv(disc, l), l), disc

def aut_count(a2, a4, a6, l):
    """|Aut| de y^2 = x^3 + a2 x^2 + a4 x + a6 sur F_{l^2} (l impair) : (x,y) -> (u^2 x + r, u^3 y)"""
    nr = next(a for a in range(2, l) if pow(a, (l - 1) // 2, l) == l - 1)
    def m(a, b): return ((a[0]*b[0] + nr*a[1]*b[1]) % l, (a[0]*b[1] + a[1]*b[0]) % l)
    def ad(a, b): return ((a[0]+b[0]) % l, (a[1]+b[1]) % l)
    els = [(a, b) for a in range(l) for b in range(l)]
    def ev(c, x):  # cubique monique de coefficients c=[a6,a4,a2,1] (dans F_l) en x in F_{l^2}
        r = (0, 0)
        for k in range(3, -1, -1): r = ad(m(r, x), (c[k] % l, 0))
        return r
    c = [a6, a4, a2, 1]
    cnt = 0
    for u in els:
        if u == (0, 0): continue
        u2 = m(u, u); u6 = m(m(u2, u2), u2)
        for r in els:
            # (u^3 y)^2 = F(u^2 x + r) doit être u^6 F(x) identiquement : tester sur 4 points distincts de F_{l^2} suffit (degré <= 3)
            if all(ev(c, ad(m(u2, x), r)) == m(u6, ev(c, x)) for x in ((0, 0), (1, 0), (2, 0), (0, 1))):
                cnt += 1
    return cnt

CASES = {  # l : (j0, a2(t), a4(t), a6(t)) comme listes de coefficients en t (constante, linéaire)
    3: (0, [0, 1], [-1], [0]),          # y^2 = x^3 + t x^2 - x
    5: (0, [0], [0, 1], [1]),           # y^2 = x^3 + t x + 1
    7: (1728, [0, 1], [1], [0]),        # y^2 = x^3 + t x^2 + x
    13: (5, None, None, None),          # cherché ci-dessous : y^2 = x^3 + (a + t) x + b avec j = 5
}

def series(lst, l):
    s = [0] * P
    for i, c in enumerate(lst): s[i] = c % l
    return s

for l in (3, 5, 7, 13):
    j0, A2, A4, A6 = CASES[l]
    if l == 13:
        found = None
        for a in range(1, 13):
            for b in range(1, 13):
                d = (4 * a**3 + 27 * b * b) % 13
                if d and (1728 * 4 * a**3 * pow(d, 11, 13)) % 13 == 5:
                    found = (a, b); break
            if found: break
        a, b = found
        A2, A4, A6 = [0], [a, 1], [b]
    a2, a4, a6 = series(A2, l), series(A4, l), series(A6, l)
    f = [a6, a4, a2, const(1, l)]
    fp = [const(1, l)]
    for _ in range((l - 1) // 2): fp = pmul(fp, f, l)
    hasse = fp[l - 1]
    j, disc = j_of(a2, a4, a6, l)
    jm = [(x - (j0 if i == 0 else 0)) % l for i, x in enumerate(j)]
    aut = aut_count(A2[0], A4[0], A6[0], l)
    print(f"l={l:2d} famille a2={A2} a4={A4} a6={A6} : disc(0) != 0 : {disc[0] != 0} ; j(0) = {j[0]} (j0 = {j0 % l}) ; "
          f"ord_t Hasse = {val(hasse)} ; v_t(j - j0) = {val(jm)} ; |Aut E0| = {aut} ; e = {aut // 2}")
