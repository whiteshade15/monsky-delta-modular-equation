#!/usr/bin/env python3
"""Vérifie Delta * (j - j0) = E4^3 - j0 Delta = 1 mod l (q-développements, précision P), pour
(l, j0) = (2,0), (3,0), (5,0), (7,-1), (13,5) : énoncé de l'étape 1 (et de Monsky). Usage : python3 delta_j_check.py [P]"""
import sys
P = int(sys.argv[1]) if len(sys.argv) > 1 else 600
def sigma3(n): return sum(d**3 for d in range(1, n + 1) if n % d == 0)
def mul(a, b, m):
    c = [0] * P
    for i, x in enumerate(a):
        if x:
            for j in range(P - i): c[i + j] = (c[i + j] + x * b[j]) % m
    return c
for l, j0 in ((2, 0), (3, 0), (5, 0), (7, -1), (13, 5)):
    E4 = [1] + [240 * sigma3(n) % l for n in range(1, P)]
    E43 = mul(mul(E4, E4, l), E4, l)
    # Delta = q prod (1-q^n)^24
    e = [1] + [0] * (P - 1)
    for n in range(1, P):
        for _ in range(24):
            e = [(e[k] - (e[k - n] if k >= n else 0)) % l for k in range(P)]
    D = [0] + e[:P - 1]
    lhs = [(E43[k] - j0 * D[k]) % l for k in range(P)]
    print(l, j0, "E4^3 - j0*Delta = 1 + O(q^%d) mod l :" % P, lhs == [1] + [0] * (P - 1))
