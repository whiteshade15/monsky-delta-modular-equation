# Independent re-check: Monsky's conjecture on the level-N modular equation for Δ

Signed: Cyrus White (whiteshade15)

These scripts accompany the revised proof posted as a comment on
[lefttosolve2/open-math-agents#335178](https://github.com/lefttosolve2/open-math-agents/issues/335178)
(MathOverflow question [153787](https://mathoverflow.net/questions/153787), P. Monsky).
They were written with an AI assistant, independently of the scripts of the first version.
No expert has reviewed them. Comments in the code are in French.

Requirements: Python 3 and NumPy. All computations are exact (integers and arithmetic mod ℓ); there is no random seed.
Expected outputs are in `sorties/`.

| Script | What it checks | Command |
|---|---|---|
| `hn_direct.py` | H_N mod ℓ computed directly from the q-expansions of Δ(q) and Δ(q^N) (kernel of a linear system, dimension 1 checked); roots of H* in F_{ℓ²} | `python3 hn_direct.py 7 37 43` |
| `quat_count.py` | the multiset {c_C} of the proof, by enumerating norm-N elements of an explicit maximal order (order and discriminant checked) | `python3 quat_count.py 13 7 499` |
| `compare.py` | compares the two, and Monsky's predicted shapes, on the saved outputs | `python3 compare.py` → `54 cas, 0 écarts` |
| `l2_check.py` | ℓ = 2: H* = (x + y)^{N+1} | `python3 l2_check.py 3 5 7 11 13 17 19 23` |
| `sturm7_check.py` | ℓ = 7: T(n) = 4 a_n(f) for n ≤ 400, a_p(f) = a_p(49a1), Sturm bound 196, genus of X_0(49) | `python3 sturm7_check.py 400` |
| `step3_families.py` | step 3: Hasse invariant with a simple zero, ord_t(j − j0) = e, \|Aut E_0\| for ℓ = 3, 5, 7, 13 | `python3 step3_families.py` |
| `l2_family.py` | step 3 for ℓ = 2: y² + txy + y = x³, ord_t j = 12 | `python3 l2_family.py` |
| `delta_j_check.py` | E4³ − j0·Δ ≡ 1 mod ℓ up to q^300 | `python3 delta_j_check.py 300` |

To regenerate the inputs of `compare.py`:

```
python3 hn_direct.py 3 2 5 7 11 13 17 19 23 29 31 37 41 43 > sorties/hn_l3.jsonl
python3 hn_direct.py 5 2 3 7 11 13 17 19 23 29 31 37 41 43 > sorties/hn_l5.jsonl
python3 hn_direct.py 7 2 3 5 11 13 17 19 23 29 31 37 41 43 47 53 > sorties/hn_l7.jsonl
python3 hn_direct.py 13 2 3 5 7 11 17 19 23 29 31 37 41 43 > sorties/hn_l13.jsonl
python3 quat_count.py 3 2 5 7 11 13 17 19 23 29 31 37 41 43 > sorties/quat_l3.jsonl
python3 quat_count.py 5 2 3 7 11 13 17 19 23 29 31 37 41 43 > sorties/quat_l5.jsonl
python3 quat_count.py 7 2 3 5 11 13 17 19 23 29 31 37 41 43 47 53 > sorties/quat_l7.jsonl
python3 quat_count.py 13 2 3 5 7 11 17 19 23 29 31 37 41 43 499 > sorties/quat_l13.jsonl
python3 compare.py
```

The ℓ = 7 run of `hn_direct.py` takes a few minutes; the others take seconds.
