#!/usr/bin/env python3
"""Relecture mo-153787 (programme indépendant, écrit sans lire les scripts d'origine).

Calcule directement, à partir des q-développements mod l, la relation H_N(Delta(q), Delta(q^N)) = 0
de degré total <= N+1, symétrique, puis sa partie homogène de degré N+1 (H*), et la factorise
en facteurs linéaires x - c y sur F_{l^2}.

Usage : python3 hn_direct.py l N [N ...]      (sortie : une ligne JSON par N)
Aucune graine (calcul exact, déterministe).
"""
import sys, json
import numpy as np

def eta24_delta(p, P):
    """coefficients de Delta = q prod (1-q^n)^24 mod p, indices 0..P-1"""
    e = np.zeros(P, dtype=np.int64)
    k = 0
    while True:  # Euler : prod(1-q^n) = sum (-1)^k q^{k(3k-1)/2}, k in Z
        done = True
        for kk in (k, -k) if k else (0,):
            g = kk * (3 * kk - 1) // 2
            if g < P:
                e[g] = (e[g] + (-1) ** (abs(kk) % 2)) % p
                done = False
        if done and k > 0:
            break
        k += 1
    def mul(a, b):
        return np.convolve(a, b)[:P] % p
    r = np.zeros(P, dtype=np.int64); r[0] = 1
    b = e.copy(); n = 24
    while n:
        if n & 1: r = mul(r, b)
        b = mul(b, b); n >>= 1
    d = np.zeros(P, dtype=np.int64); d[1:] = r[:P - 1]
    return d

def nullspace_mod(A, p):
    """noyau à droite de A (lignes = équations) mod p ; renvoie liste de vecteurs"""
    A = A.copy() % p
    m, n = A.shape
    piv_cols = []; row = 0
    for col in range(n):
        if row >= m: break
        nz = np.nonzero(A[row:, col])[0]
        if len(nz) == 0: continue
        r = row + nz[0]
        if r != row: A[[row, r]] = A[[r, row]]
        inv = pow(int(A[row, col]), p - 2, p)
        A[row] = (A[row] * inv) % p
        f = A[:, col].copy(); f[row] = 0
        nzr = np.nonzero(f)[0]
        if len(nzr):
            A[nzr] = (A[nzr] - np.outer(f[nzr], A[row])) % p
        piv_cols.append(col); row += 1
    free = [c for c in range(n) if c not in set(piv_cols)]
    basis = []
    for fc in free:
        v = np.zeros(n, dtype=np.int64); v[fc] = 1
        for i, pc in enumerate(piv_cols):
            v[pc] = (-A[i, fc]) % p
        basis.append(v)
    return basis

# ---- F_{p^2} = F_p[t]/(t^2 - nr)
def gf2(p):
    nr = next(a for a in range(2, p) if pow(a, (p - 1) // 2, p) == p - 1) if p > 2 else None
    def mul(a, b): return ((a[0]*b[0] + nr*a[1]*b[1]) % p, (a[0]*b[1] + a[1]*b[0]) % p)
    els = [(a, b) for a in range(p) for b in range(p)]
    return nr, mul, els

def roots_with_mult(coeffs, p):
    """coeffs[k] = coeff de X^k (dans F_p) ; racines dans F_{p^2} avec multiplicités"""
    nr, mul, els = gf2(p)
    def add(a, b): return ((a[0]+b[0]) % p, (a[1]+b[1]) % p)
    def neg(a): return ((-a[0]) % p, (-a[1]) % p)
    poly = [(c % p, 0) for c in coeffs]
    res = {}
    for c in els:
        if c == (0, 0): continue
        while len(poly) > 1:
            # division synthétique par (X - c)
            q = [None] * (len(poly) - 1); acc = (0, 0)
            for k in range(len(poly) - 1, -1, -1):
                acc = add(mul(acc, c), poly[k])
                if k > 0: q[k - 1] = acc
            if acc == (0, 0):
                poly = q; res[c] = res.get(c, 0) + 1
            else:
                break
    return res, poly

def run(p, N):
    deg = N + 1
    mons = [(i, j) for i in range(deg + 1) for j in range(i, deg + 1 - i)]  # i <= j, i + j <= deg
    P = N * deg + 4 * len(mons) + 50
    F = eta24_delta(p, P)
    G = np.zeros(P, dtype=np.int64); G[::N] = F[:(P + N - 1) // N]
    Fp = [np.zeros(P, dtype=np.int64)]; Fp[0][0] = 1
    Gp = [Fp[0].copy()]
    for _ in range(deg):
        Fp.append(np.convolve(Fp[-1], F)[:P] % p)
        Gp.append(np.convolve(Gp[-1], G)[:P] % p)
    cols = []
    for (i, j) in mons:
        v = np.convolve(Fp[i], Gp[j])[:P]
        if i != j: v = v + np.convolve(Fp[j], Gp[i])[:P]
        cols.append(v % p)
    A = np.array(cols, dtype=np.int64).T
    ker = nullspace_mod(A, p)
    out = {"l": p, "N": N, "precision": P, "kernel_dim": len(ker)}
    if len(ker) != 1:
        return out
    h = ker[0]
    H = {}
    for (i, j), c in zip(mons, h):
        if c % p:
            H[(i, j)] = int(c) % p
            if i != j: H[(j, i)] = int(c) % p
    out["total_degree"] = max(i + j for (i, j) in H)
    top = [H.get((k, deg - k), 0) for k in range(deg + 1)]   # coeff de x^k y^(deg-k)
    lead = top[deg]
    inv = pow(lead, p - 2, p)
    top = [(c * inv) % p for c in top]
    out["Hstar_coeffs_x^k_y^(N+1-k)"] = top
    res, rest = roots_with_mult(top, p)
    out["roots"] = {f"{a}+{b}t": m for (a, b), m in sorted(res.items())}
    out["roots_total"] = sum(res.values())
    out["nonresidue_t2"] = gf2(p)[0]
    # vérifications : c^(p+1) = 1 pour chaque racine
    nr, mul, _ = gf2(p)
    def pw(a, e):
        r = (1, 0)
        for _ in range(e): r = mul(r, a)
        return r
    out["all_roots_in_mu_(l+1)"] = all(pw(c, p + 1) == (1, 0) for c in res)
    if True:
        leg = pow(N, (p - 1) // 2, p); leg = -1 if leg == p - 1 else leg
        out["legendre"] = leg
        m = {2: 1, 3: 1, 5: 1, 7: 2, 13: 7}[p]   # énoncé : c^m = (N/l)
        out["c^m == (N/l) for all roots (m=1,1,2,7 for l=3,5,7,13)"] = all(pw(c, m) == (leg % p, 0) for c in res)
    out["H_full"] = {f"{i},{j}": c for (i, j), c in sorted(H.items())} if N <= 3 else None
    return out

if __name__ == "__main__":
    p = int(sys.argv[1])
    for N in map(int, sys.argv[2:]):
        print(json.dumps(run(p, N)), flush=True)
