#!/usr/bin/env python3
"""Compare les racines de H* calculées directement (hn_direct.py) au multiensemble prédit (quat_count.py),
et aux formes conjecturées par Monsky. Usage : python3 compare.py  (lit sorties/*.jsonl)"""
import json, os
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sorties")

def load(f):
    out = {}
    for L in open(os.path.join(D, f)):
        d = json.loads(L)
        if "N" in d: out[d["N"]] = d
    return out

def r7(N):
    """r signé avec N = r^2 + 7 s^2 et r = 1, 2, 4 mod 7"""
    for s in range(0, 100):
        t = N - 7 * s * s
        if t < 0: break
        r = int(round(t ** 0.5))
        if r * r == t:
            return r if r % 7 in (1, 2, 4) else -r
    return None

bad = 0; n = 0
for l in (3, 5, 7, 13):
    H = load(f"hn_l{l}.jsonl"); Q = load(f"quat_l{l}.jsonl")
    for N in sorted(H):
        h = H[N]; n += 1
        ok = h["kernel_dim"] == 1 and h["total_degree"] == N + 1 and h["roots_total"] == N + 1
        same = N in Q and Q[N]["c_multiplicities"] == h["roots"]
        leg = h["legendre"]
        conj = None
        if l in (3, 5):
            want = {"1+0t": N + 1} if leg == 1 else {f"{l-1}+0t": N + 1}
            conj = h["roots"] == want
        if l == 7 and N > 2:
            if leg == -1:
                conj = set(h["roots"]) <= {"0+3t", "0+4t"} and len(set(h["roots"].values())) == 1  # c = ±i, mult. égales
                # i dans F_49 = F_7[t], t^2 = 3 : i = ±2t ? on vérifie c^2 = -1 directement ci-dessous
            else:
                npl = h["roots"].get("1+0t", 0); nmi = h["roots"].get("6+0t", 0)
                conj = (npl + nmi == N + 1 and npl % 2 == 0 and nmi % 2 == 0 and (npl - nmi) // 2 == r7(N))
        if l == 13 and N > 2:
            conj = h["c^m == (N/l) for all roots (m=1,1,2,7 for l=3,5,7,13)"]
        flag = ok and same and conj is not False
        bad += not flag
        extra = ""
        if l == 7 and N > 2 and leg == 1: extra = f" a-b={(h['roots'].get('1+0t',0)-h['roots'].get('6+0t',0))//2} r={r7(N)}"
        if l == 13 and N in Q: extra = f" exposants {Q[N].get('exposants_g(s)')}"
        print(f"l={l:2d} N={N:3d} (N/l)={leg:+d} noyau1&deg={ok} H*=quaternions:{same} conjecture:{conj}{extra}")
print(f"{n} cas, {bad} écarts")
