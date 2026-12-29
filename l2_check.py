#!/usr/bin/env python3
"""Cas l = 2 (clause de l'énoncé Lean, résultat antérieur de Monsky) : H* = (x+y)^(N+1) mod 2 ?
Réutilise les fonctions de hn_direct.py (même dossier). Usage : python3 l2_check.py N [N ...]"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from math import comb
from hn_direct import eta24_delta, nullspace_mod
p = 2
for N in map(int, sys.argv[1:]):
    deg = N + 1
    mons = [(i, j) for i in range(deg + 1) for j in range(i, deg + 1 - i)]
    P = N * deg + 4 * len(mons) + 50
    F = eta24_delta(p, P); G = np.zeros(P, dtype=np.int64); G[::N] = F[:(P + N - 1) // N]
    Fp = [np.zeros(P, dtype=np.int64)]; Fp[0][0] = 1; Gp = [Fp[0].copy()]
    for _ in range(deg):
        Fp.append(np.convolve(Fp[-1], F)[:P] % p); Gp.append(np.convolve(Gp[-1], G)[:P] % p)
    cols = []
    for (i, j) in mons:
        v = np.convolve(Fp[i], Gp[j])[:P]
        if i != j: v = v + np.convolve(Fp[j], Gp[i])[:P]
        cols.append(v % p)
    ker = nullspace_mod(np.array(cols, dtype=np.int64).T, p)
    h = ker[0]; H = {}
    for (i, j), c in zip(mons, h):
        if c % p: H[(i, j)] = 1; H[(j, i)] = 1
    top = [H.get((k, deg - k), 0) for k in range(deg + 1)]
    print(N, "noyau", len(ker), "degré", max(i + j for (i, j) in H), "H* = (x+y)^(N+1) :", top == [comb(deg, k) % 2 for k in range(deg + 1)])
