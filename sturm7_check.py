#!/usr/bin/env python3
"""Relecture mo-153787, étape 6 (l = 7), programme indépendant.

1) T(n) = sum_{x,y in O_K, N(x)+N(y)=n} Teich((xbar + i ybar)^12), K = Q(sqrt(-7)), xbar = x mod sqrt(-7) in F_7,
   calcul dans F_49 = F_7[i] (i^2 = -1), relèvement de Teichmüller mu_4 -> {1, I, -1, -I}.
2) a_n(f), f = série thêta du caractère de Hecke psi((x)) = (A/7) x, x = (A + B sqrt(-7))/2.
3) Contrôle croisé : a_p(f) = p + 1 - #E(F_p) pour E : y^2 + xy = x^3 - x^2 - 2x - 1 (courbe 49a1 attendue ;
   on recalcule son discriminant et son invariant j).
4) Bornes de Sturm pour Gamma(49) et Gamma_1(49), et genre de X_0(49).
Usage : python3 sturm7_check.py [NMAX]   (défaut 400)
"""
import sys
from fractions import Fraction as Fr
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 400
p = 7

def leg(a, q=7):
    a %= q
    if a == 0: return 0
    return 1 if pow(a, (q - 1) // 2, q) == 1 else -1

# éléments de O_K de norme <= NMAX : (A, B) avec A = B mod 2
elts = {}
import math
for B in range(-int(math.isqrt(4 * NMAX // 7)) - 1, int(math.isqrt(4 * NMAX // 7)) + 2):
    for A in range(-int(math.isqrt(4 * NMAX)) - 1, int(math.isqrt(4 * NMAX)) + 2):
        if (A - B) % 2: continue
        n4 = A * A + 7 * B * B
        if n4 % 4 or n4 // 4 > NMAX: continue
        elts.setdefault(n4 // 4, []).append((A, B))

def red(A):  # x mod sqrt(-7) = A/2 mod 7
    return (A * 4) % 7

# F_49 = F_7[i]
def fmul(a, b): return ((a[0]*b[0] - a[1]*b[1]) % 7, (a[0]*b[1] + a[1]*b[0]) % 7)
def fpow(a, e):
    r = (1, 0)
    for _ in range(e): r = fmul(r, a)
    return r
TEICH = {(1, 0): (1, 0), (6, 0): (-1, 0), (0, 1): (0, 1), (0, 6): (0, -1), (0, 0): (0, 0)}

# poids w(u, v) = Teich((u + i v)^12)
W = {(u, v): TEICH[fpow((u, v), 12)] for u in range(7) for v in range(7)}

# comptage par classe : cnt[n][u] = #{x : N(x) = n, xbar = u}
cnt = {n: [0] * 7 for n in range(NMAX + 1)}
for n, L in elts.items():
    for (A, B) in L: cnt[n][red(A)] += 1

T = []
for n in range(NMAX + 1):
    re = im = 0
    for m in range(n + 1):
        c1, c2 = cnt[m], cnt[n - m]
        for u in range(7):
            if not c1[u]: continue
            for v in range(7):
                if not c2[v]: continue
                w = W[(u, v)]
                re += w[0] * c1[u] * c2[v]; im += w[1] * c1[u] * c2[v]
    T.append((re, im))

# a_n(f) : (1/2) sum_{N(x)=n} (A/7) x ; partie réelle (1/2) sum (A/7) A/2, partie imaginaire doit être nulle
a = [Fr(0)] * (NMAX + 1); aim = [Fr(0)] * (NMAX + 1)
for n, L in elts.items():
    for (A, B) in L:
        a[n] += Fr(leg(A) * A, 4); aim[n] += Fr(leg(A) * B, 4)

# courbe E : [a1,a2,a3,a4,a6] = [1,-1,0,-2,-1]
a1, a2, a3, a4, a6 = 1, -1, 0, -2, -1
b2 = a1*a1 + 4*a2; b4 = 2*a4 + a1*a3; b6 = a3*a3 + 4*a6
b8 = a1*a1*a6 + 4*a2*a6 - a1*a3*a4 + a2*a3*a3 - a4*a4
c4 = b2*b2 - 24*b4
disc = -b2*b2*b8 - 8*b4**3 - 27*b6*b6 + 9*b2*b4*b6
jE = Fr(c4**3, disc)
def ap_curve(q):
    s = 0
    for x in range(q):
        for y in range(q):
            if (y*y + a1*x*y + a3*y - (x**3 + a2*x*x + a4*x + a6)) % q == 0: s += 1
    return q - s   # q + 1 - (s + 1)
primes = [q for q in range(2, NMAX + 1) if all(q % d for d in range(2, int(q**0.5) + 1))]

bad_T = [n for n in range(NMAX + 1) if T[n] != (4 * a[n], 0)]
bad_im = [n for n in range(NMAX + 1) if aim[n] != 0]
bad_int = [n for n in range(NMAX + 1) if a[n].denominator != 1]
bad_curve = [q for q in primes if q != 7 and ap_curve(q) != a[q]]
# énoncé de Monsky : a_p = 2r pour p = r^2 + 7 s^2, r = 1, 2, 4 mod 7
bad_r = []
for q in primes:
    if q in (2, 7) or leg(q) != 1: continue
    r = None
    for s in range(1, q):
        t = q - 7*s*s
        if t < 0: break
        rr = math.isqrt(t)
        if rr*rr == t: r = rr if rr % 7 in (1, 2, 4) else -rr; break
    if a[q] != 2*r: bad_r.append(q)

idx_Gamma49 = 49**3 * Fr(48, 49)        # [SL2(Z) : Gamma(49)]
psl_Gamma49 = idx_Gamma49 / 2
sturm_Gamma49 = 2 * psl_Gamma49 / 12     # en puissances de q^(1/49)
idx_G1 = 49**2 * Fr(48, 49)             # [SL2(Z) : Gamma_1(49)]
sturm_G1 = 2 * (idx_G1 / 2) / 12        # largeur 1 en l'infini
mu0 = 49 * Fr(8, 7); nu2 = 1 + leg(-4); nu3 = 1 + leg(-3); cusps = 1 + 6 + 1
genus = 1 + mu0/12 - Fr(nu2, 4) - Fr(nu3, 3) - Fr(cusps, 2)

print(f"NMAX = {NMAX}")
print(f"T(n) = 4 a_n(f) pour tout n <= NMAX : {not bad_T}  (écarts : {bad_T[:10]})")
print(f"a_n(f) entiers : {not bad_int} ; parties imaginaires nulles : {not bad_im}")
print(f"courbe E : discriminant = {disc}, j = {jE} ; a_p(E) = a_p(f) pour p <= NMAX, p != 7 : {not bad_curve} ({bad_curve[:10]})")
print(f"a_p(f) = 2r (r = 1,2,4 mod 7) pour p <= NMAX, (p/7) = 1 : {not bad_r} ({bad_r[:10]})")
print(f"a_n(f), n = 1..20 : {[int(x) for x in a[1:21]]}")
print(f"T(n), n = 1..12 : {T[1:13]}")
print(f"[PSL2(Z) : Gamma(49)/±1] = {psl_Gamma49} ; borne de Sturm poids 2 = {sturm_Gamma49} en q^(1/49) = {sturm_Gamma49/49} en q")
print(f"[PSL2(Z) : ±Gamma_1(49)] = {idx_G1/2} ; borne de Sturm poids 2 = {sturm_G1} en q")
print(f"genre de X_0(49) = {genus}")
