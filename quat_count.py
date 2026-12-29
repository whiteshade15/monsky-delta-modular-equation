#!/usr/bin/env python3
"""Relecture mo-153787 (programme indépendant).

Calcule, pour l in {3,5,7,13} et N premier != l, le multiensemble {c_C} prédit par la preuve publiée :
c(alpha) = abar^(e(1-l)), alpha parcourant les éléments de norme réduite N d'un ordre maximal O de
l'algèbre de quaternions ramifiée en l et l'infini, abar = réduction modulo l'unique premier au-dessus de l,
e = |O^x|/2. Chaque sous-groupe C compte |O^x| fois, d'où la division par |O^x|.
Le programme vérifie d'abord que O est un ordre (stable par produit) de discriminant réduit l.

Usage : python3 quat_count.py l N [N ...]
"""
import sys, json, itertools
from fractions import Fraction as Fr
from math import isqrt

ALG = {  # l : (i^2, j^2, base de O en coordonnées (1,i,j,k))
    3:  (-1, -3, [(1, 0, 0, 0), (0, 1, 0, 0), (Fr(1, 2), 0, Fr(1, 2), 0), (0, Fr(1, 2), 0, Fr(1, 2))]),
    7:  (-1, -7, [(1, 0, 0, 0), (0, 1, 0, 0), (Fr(1, 2), 0, Fr(1, 2), 0), (0, Fr(1, 2), 0, Fr(1, 2))]),
    5:  (-2, -5, [(1, 0, 0, 0), (Fr(1, 2), 0, Fr(1, 2), Fr(1, 2)), (0, Fr(1, 4), Fr(1, 2), Fr(1, 4)), (0, 0, 0, 1)]),
    13: (-2, -13, [(1, 0, 0, 0), (Fr(1, 2), 0, Fr(1, 2), Fr(1, 2)), (0, Fr(1, 4), Fr(1, 2), Fr(1, 4)), (0, 0, 0, 1)]),
}

def qmul(x, y, A, B):
    a1, b1, c1, d1 = x; a2, b2, c2, d2 = y
    # i^2=A, j^2=B, k=ij, k^2=-AB, ij=-ji
    return (a1*a2 + A*b1*b2 + B*c1*c2 - A*B*d1*d2,
            a1*b2 + b1*a2 - B*c1*d2 + B*d1*c2,
            a1*c2 + c1*a2 + A*b1*d2 - A*d1*b2,
            a1*d2 + d1*a2 + b1*c2 - c1*b2)

def nrd(x, A, B):
    a, b, c, d = x
    return a*a - A*b*b - B*c*c + A*B*d*d

def trd(x): return 2 * x[0]

def solve_coords(x, basis):
    """coordonnées rationnelles de x dans la base (Gauss exact)"""
    M = [[Fr(basis[j][i]) for j in range(4)] + [Fr(x[i])] for i in range(4)]
    for col in range(4):
        piv = next(r for r in range(col, 4) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        for r in range(4):
            if r != col and M[r][col] != 0:
                f = M[r][col] / M[col][col]
                M[r] = [a - f * b for a, b in zip(M[r], M[col])]
    return [M[i][4] / M[i][i] for i in range(4)]

def check_order(l):
    A, B, basis = ALG[l]
    for x in basis:
        for y in basis:
            cs = solve_coords(qmul(x, y, A, B), basis)
            assert all(c.denominator == 1 for c in cs), (x, y, cs)
    # discriminant : det(trd(e_i e_j)) = disc^2 pour un ordre de discriminant réduit disc
    G = [[Fr(trd(qmul(x, y, A, B))) for y in basis] for x in basis]
    def det(M):
        M = [r[:] for r in M]; n = len(M); d = Fr(1)
        for c in range(n):
            p = next((r for r in range(c, n) if M[r][c] != 0), None)
            if p is None: return 0
            if p != c: M[c], M[p] = M[p], M[c]; d = -d
            d *= M[c][c]
            for r in range(c + 1, n):
                f = M[r][c] / M[c][c]
                M[r] = [a - f * b for a, b in zip(M[r], M[c])]
        return d
    return abs(det(G))

def elements_of_norm(n, l):
    """tous les x de O avec nrd(x) = n (énumération sur les coordonnées dans la base, bornes via (1,i,j,k))"""
    A, B, basis = ALG[l]
    # nrd = a^2 + |A| b^2 + |B| c^2 + |AB| d^2 ; coordonnées standard dans (1/4)Z
    res = []
    ra = isqrt(16 * n) + 1
    for a4 in range(-ra, ra + 1):
        a = Fr(a4, 4); r1 = n - a*a
        if r1 < 0: continue
        rb = isqrt(int(16 * r1 / (-A))) + 1
        for b4 in range(-rb, rb + 1):
            b = Fr(b4, 4); r2 = r1 + A*b*b
            if r2 < 0: continue
            rc = isqrt(int(16 * r2 / (-B))) + 1
            for c4 in range(-rc, rc + 1):
                c = Fr(c4, 4); r3 = r2 + B*c*c
                if r3 < 0: continue
                # d^2 = r3 / (AB)
                d2 = r3 / (A * B)
                num, den = d2.numerator, d2.denominator
                sn, sd = isqrt(num), isqrt(den)
                if sn * sn != num or sd * sd != den: continue
                for d in ({Fr(sn, sd), -Fr(sn, sd)} if sn else {Fr(0)}):
                    x = (a, b, c, d)
                    if all(t.denominator == 1 for t in solve_coords(x, basis)):
                        res.append(x)
    return res

class GF2:
    def __init__(s, p):
        s.p = p
        s.nr = next(a for a in range(2, p) if pow(a, (p - 1) // 2, p) == p - 1)
    def mul(s, a, b):
        p = s.p
        return ((a[0]*b[0] + s.nr*a[1]*b[1]) % p, (a[0]*b[1] + a[1]*b[0]) % p)
    def pw(s, a, e):
        e %= s.p * s.p - 1
        r = (1, 0)
        while e:
            if e & 1: r = s.mul(r, a)
            a = s.mul(a, a); e >>= 1
        return r
    def roots_quad(s, t, n):
        """racines de X^2 - tX + n dans F_{p^2}"""
        p = s.p
        return [(a, b) for a in range(p) for b in range(p)
                if s.mul((a, b), (a, b)) == ((t*a - n) % p, (t*b) % p)]

def reduction_map(l):
    """renvoie phi : O -> F_{l^2} (homomorphisme d'anneaux), défini par réduction modulo le radical"""
    A, B, basis = ALG[l]
    F = GF2(l)
    def red_int(q): return int(q) % l
    # un z de O dont le polynôme réduit est irréductible mod l
    z = None
    for co in itertools.product(range(-2, 3), repeat=4):
        x = tuple(sum(Fr(co[m]) * basis[m][i] for m in range(4)) for i in range(4))
        t, n = trd(x), nrd(x, A, B)
        if (t * t - 4 * n) % l and pow(int(t*t - 4*n) % l, (l - 1)//2, l) == l - 1:
            z = x; break
    t, n = int(trd(z)), int(nrd(z, A, B))
    zeta = F.roots_quad(t % l, n % l)[0]
    def phi(alpha):
        # trouver a, b in F_l avec alpha - a - b z dans le radical (trd((alpha - a - bz) y) = 0 mod l pour y dans la base)
        for a in range(l):
            for b in range(l):
                w = tuple(alpha[i] - (a if i == 0 else 0) - b * z[i] for i in range(4))
                if all(int(trd(qmul(w, y, A, B))) % l == 0 for y in basis):
                    return ((a + b * zeta[0]) % l, (b * zeta[1]) % l)
        raise RuntimeError("pas de réduction")
    return phi, F, z, zeta

def run(l, N):
    A, B, basis = ALG[l]
    phi, F, z, zeta = reduction_map(l)
    units = elements_of_norm(1, l)
    e = len(units) // 2
    els = elements_of_norm(N, l)
    # contrôle : phi multiplicatif sur un échantillon
    for x in els[:20]:
        for y in els[:5]:
            assert phi(qmul(x, y, A, B)) == F.mul(phi(x), phi(y))
    cnt = {}
    for x in els:
        c = F.pw(phi(x), e * (1 - l))
        cnt[c] = cnt.get(c, 0) + 1
    assert all(v % len(units) == 0 for v in cnt.values())
    mult = {f"{a}+{b}t": v // len(units) for (a, b), v in sorted(cnt.items())}
    out = {"l": l, "N": N, "|O^x|": len(units), "e": e, "#nrd=N": len(els),
           "nonresidue_t2": F.nr, "c_multiplicities": mult, "total": sum(mult.values())}
    if l == 7:
        np_ = cnt.get((1, 0), 0) // len(units); nm = cnt.get((l - 1, 0), 0) // len(units)
        out["n+"], out["n-"] = np_, nm
        if np_ + nm == N + 1:
            out["a-b"] = (np_ - nm) // 2 if (np_ - nm) % 2 == 0 else None
    if l == 13:
        expo = {}
        for (a, b), v in cnt.items():
            m = v // len(units)
            cinv = F.pw((a, b), -1)
            ssum = (a + cinv[0]) % l
            s = (-ssum) % l
            expo[s] = expo.get(s, 0) + m
        # g(s) = x^2 + s x y + y^2 ; chaque paire {c, 1/c} donne g(s) une fois ; c = 1/c compte double
        out["exposants_g(s)"] = {str(s if s <= 6 else s - 13): v // 2 for s, v in sorted(expo.items())}
    return out

if __name__ == "__main__":
    l = int(sys.argv[1])
    print(json.dumps({"l": l, "discriminant_trace_form_abs_det": str(check_order(l)), "attendu": l * l}), flush=True)
    for N in map(int, sys.argv[2:]):
        print(json.dumps(run(l, N)), flush=True)
