# AUDIT — Round 2, Target 3: is Z[X_1..X_n] (Jucys–Murphy / Gelfand–Tsetlin) saturated in Z[S_n] for n ≤ 8?

Auditor's position: the claim was assumed false until reproduced. The solver's `verify_win.py` and its logs were **not** used as evidence. Every check below comes from my own code.

## 0. What is being claimed, and the logic I checked

**Claim.** For n = 3..8, A_n = Z[X_1..X_n], with X_k = Σ_{a<k}(a k), is saturated in Z[S_n]. Equivalently, it is a Z-direct summand. That in turn is equivalent to Grinberg's "GZ_n is a direct addend of k[S_n] / has a characteristic-free basis".

**Proof logic (I checked it myself; it is sound):**
1. G is a set of JM monomials, so G ⊂ A_n.
2. Suppose r = #G = dim_Q(A_n⊗Q), and an r×r minor d = det(G|_S) ≠ 0. Then sat(Z G)/Z G is killed by d. So sat(A_n)/A_n is killed by d, and only primes p | d matter.
3. For each p | d, suppose some set of elements of A_n has F_p-rank r. Then A_n/pA_n → F_p^{n!} is injective, so A_n is p-saturated.

**The dimension r.** dim_Q(A_n⊗Q) = #SYT = #involutions is the classical Okounkov–Vershik / Jucys fact. It is also stated in Grinberg's MO question.
- For n ≤ 7 I verified exactly, without that theorem, that X_k·G ⊂ Q-span(G) for all k. This holds over Q on all n! coordinates (the check scales by a common denominator). So Q-span(G) is the algebra, and its dimension is r.
- For n = 8 the theorem is still needed. That is acceptable: it is a standard, published result.

## 1. Independent reproduction (`audit_verify.py`)

My implementation shares no code with the solver:
- permutations come from `itertools.permutations`, indexed by a tuple dict;
- X_k acts by value-swap gathers;
- exact determinant via `flint.fmpz_mat.det`;
- d is factored by my own trial division, and the cofactor must be 1;
- F_p ranks via `flint.nmod_mat.rank`.

| n | how the primes p \| d were checked |
|---|---|
| ≤ 7 | Full rank of G ∪ X_kG mod p over all n! coordinates. |
| 8 | Determinant mod p of the solver-supplied 764×764 minor (`gt_n8_p{2,3,5}.json`). I rebuilt every row myself from the labels (g_i or X_k·g_i). |

Command: `timeout 180 nice -n 10 python3 -u audit_verify.py main` with 4 threads. Wall time 26.7 s, max RSS 586 MB.

```
PASS n=3 r=4 d=-1 SATURATED [0.0s]
PASS n=4 r=10 d=-1 SATURATED [0.0s]
PASS n=5 r=26 d=2^3 SATURATED [0.0s]
PASS n=6 r=76 d=-2^13 SATURATED [0.4s]
PASS n=7 r=232 d=-2^60*5^6 SATURATED [14.3s]       (includes exact Q-closure check)
PASS n=8 r=764 d=-2^281*3^4*5^24 SATURATED [11.8s]
```

- My exact d values match the solver's claimed d. For n = 7 and n = 8 the claimed d is checked for equality inside the code.
- The prime sets match: {2} for n=5,6; {2,5} for n=7; {2,3,5} for n=8.
- The ranks are full at every relevant prime.

## 2. Negative controls (`audit_controls.py`). All 9 were rejected; wall time about 25 s.

```
CONTROL-OK NC1 n=6 tampered last monomial word -> rejected: d=0 (G not independent on S)
CONTROL-OK NC2 n=6 Z[X_1..X_5, 2X_6] (claimed d removed; genuine mod-2 rank test) -> rejected: NOT p-saturated at p=2: rank_Fp 26 < 76
CONTROL-OK NC3 n=5 Z[X_1..X_4, 3X_5] (genuine mod-3 test) -> rejected: NOT p-saturated at p=3: rank_Fp 10 < 26
CONTROL-OK NC4 n=7 Coxeter generators s_k in place of X_k -> rejected: d=0
CONTROL-OK NC5 n=6 off-by-one letters (1-based interpretation) -> rejected: bad letter
CONTROL-OK NC6 n=6 duplicated pivot column -> rejected: size mismatch
CONTROL-OK NC7 n=7 wrong claimed d (extra factor 5) -> rejected: claimed d != recomputed
CONTROL-OK NC8 n=8 missing mod-5 certificate -> rejected: no mod-5 certificate
CONTROL-OK NC9 n=8 mod-3 minor: row g_0 replaced by X_1*g_0 -> rejected: mod-3 minor singular (rank 763)
ALL CONTROLS REJECTED
```

- NC2 and NC3 are genuinely non-saturated algebras. My rank test itself catches them.
- NC9 is a semantic test: it produces a singular minor, not just a malformed file. This fixes the weakness the solver admitted in its own NC9.

## 3. Literature / priority

Searches: WebSearch, plus the Stack Exchange API, because mathoverflow.net blocks direct fetch.

**The relevant record is MathOverflow Q497831**, "Does the Gelfand--Tsetlin subalgebra have a characteristic-free basis?", posted by Darij Grinberg in July 2025.
- It asks, among equivalent forms: *"Is GZ_n a direct addend of k[S_n] as a k-module?"*
- It states verbatim: **"I know that the answer is 'yes' for all n≤6, but brute-force computations become forbiddingly hard after that."**
- When I queried the API it had answer_count = 0.
- The comments contain no integrality result for n ≥ 7. They include partial bases for n=4, failed leading-term attempts, and Kirillov's dimensions of the associated graded algebra, which are over a field and not about integrality.

Other searches found no paper (arXiv 2025–2026 or older; Ryom-Hansen arXiv:1107.3076 is about integral Specht modules) that settles n = 7 or 8.

**Correction to the solver's priority claim.** VERDICT.md says n = 6 had "only mod-p evidence" and presents n = 6 as newly proved. That is wrong against the published record: Grinberg already states n ≤ 6 as known. The solver compared only against its local seed baseline.

**What is new relative to everything I found is n = 7 and n = 8.**
- n = 7 is fully certificate-checked, including the exact dimension.
- n = 8 relies on the standard Okounkov–Vershik dimension theorem.

It is a finite verification and not an all-n theorem; Grinberg's general question remains open. I cannot rule out unpublished computations.

## 4. Conclusion

- The mathematical claim (A_n is saturated / a direct addend of Z[S_n] for n ≤ 8) is independently reproduced with exact arithmetic.
- The certificate logic is sound.
- Every negative control was rejected.
- n = 7 and 8 go beyond the published state (Grinberg, MO 497831: "yes for all n ≤ 6"). The n = 6 novelty claim must be dropped when this is promoted.

AUDIT_VERDICT: PROMOTE
