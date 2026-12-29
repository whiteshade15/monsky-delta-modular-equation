#!/usr/bin/env python3
"""Étape 3, cas l = 2 : famille y^2 + t x y + y = x^3 sur F_2[[t]].
Invariant de Hasse en caractéristique 2 = a1 = t (zéro simple) ; on calcule v_t(j) et Delta(0) mod 2."""
P = 30
def mul(a, b):
    c = [0] * P
    for i, x in enumerate(a):
        if x:
            for j in range(P - i): c[i + j] ^= (x & b[j])
    return c
def inv(a):
    assert a[0] == 1
    r = [0] * P; r[0] = 1
    for n in range(1, P):
        s = 0
        for k in range(1, n + 1): s ^= a[k] & r[n - k]
        r[n] = s
    return r
t = [0, 1] + [0] * (P - 2); one = [1] + [0] * (P - 1); zero = [0] * P
a1, a2, a3, a4, a6 = t, zero, one, zero, zero
# formules générales, réduites mod 2 : b2 = a1^2, b4 = a1 a3, b6 = a3^2, b8 = a1^2 a6 + a1 a3 a4 + a2 a3^2 + a4^2 (mod 2)
b2 = mul(a1, a1); b4 = mul(a1, a3); b6 = mul(a3, a3)
b8 = [x ^ y ^ z ^ w for x, y, z, w in zip(mul(b2, a6), mul(mul(a1, a3), a4), mul(a2, b6), mul(a4, a4))]
c4 = mul(b2, b2)  # c4 = b2^2 - 24 b4 = b2^2 mod 2
# Delta = -b2^2 b8 - 8 b4^3 - 27 b6^2 + 9 b2 b4 b6 = b2^2 b8 + b6^2 + b2 b4 b6 mod 2
disc = [x ^ y ^ z for x, y, z in zip(mul(b2, b8), mul(b6, b6), mul(mul(b2, b4), b6))]
j = mul(mul(mul(c4, c4), c4), inv(disc))
v = next(i for i, x in enumerate(j) if x)
print(f"l=2 famille y^2 + t xy + y = x^3 : Delta(0) mod 2 = {disc[0]} ; Hasse = a1 = t (zéro simple) ; v_t(j - 0) = {v} (e attendu = 12)")
