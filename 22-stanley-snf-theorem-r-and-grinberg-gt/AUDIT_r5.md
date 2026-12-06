# AUDIT — stanley_snf_3corner_intermed, round 5 (Corollary G / Theorem G21)

## 0. What is claimed
**Corollary G.** Take k = p+1 with p an odd prime, and any shape λ. On every lattice stable under X_k and S_p:
- rank_Fp X_k ≤ f − T, where T = B + (A−t0)^+ + (C−s0)^+;
- Conjecture 7.4 fails whenever T > O.

**Theorem G21.** For λ = (m,2,1), Conjecture 7.4 fails at k = p+1 for every odd p and every m ≥ p+2.

## 1. Statement of the conjecture (checked against the source)
I extracted the text of arXiv:1602.00166 (Stanley, "Smith Normal Form in Combinatorics"). It reads:
> "Conjecture 7.4. Let λ⊢n, 1≤k≤n, and W_{λ,k} →snf (α_1,…,α_f). Fix 1≤r≤f. Let S_r be the set of positions (i,j) that k occupies in at least r of the SYT's of shape λ. Then α_{f−r+1} = ∏_{(i,j)∈S_r} (j−i)."

The paper says this is based on SNF data for n ≤ 7. The conjecture therefore predicts that exactly O = max{occ(x) : p | c(x)} SNF entries are divisible by p, i.e. rank_Fp W = f − O. This is the Lemma that the round-4 audit accepted.

## 2. Independent verifier (`audit_verify.py`, log in `audit_run.log`, 6.3 s)
None of the solver's code is used.
- **Specht lattice.** This is the Z-span of the standard polytabloids, built explicitly as signed sums over each tableau's column group in the tabloid module M^λ.
- **Action of X_k.** X_k = Σ_{j<k} (j k), applied by swapping the rows of the entries j and k in each tabloid.
- **Rank.** rank_Fp W = rank_Fp(X_k E), which is valid because rank_Fp E = f (checked).
- **Integrity check on X_k.** For every content c, rank over F_1000003 of (X_k E − cE) must equal f − m_c. This fixes the full spectrum and its multiplicities.
- **Combinatorial data.** The skew-SYT numbers come from a box-removal DP, cross-checked against brute-force SYT enumeration (C1).

Results:
- **C1:** occ from the DP equals brute-force enumeration (6 shapes, all k). PASS.
- **C2:** The G21 closed forms A = 2C(x,3), C = 0, t0 = x and B = (p−1)x + [p≥5]·C(p−1,2), with x = m+2−p, match the DP. So does the criterion "T > O ⇔ m ≥ p+2", for p ∈ {3,5,7,11,13} and p+1 ≤ m ≤ p+15. PASS.
- **C3:** 2C(x,3) > x ⇔ x ≥ 4, checked for x < 2000. Algebraically it reduces to (x−1)(x−2) > 3. PASS.
- **C4:** Specht-lattice ranks reproduce exactly:

| Shape | p | f | rank_Fp | f−T | Conj. 7.4 prediction f−O | Outcome |
|---|---|---|---|---|---|---|
| (4,2,1) | 3 | 35 | 29 | 29 | 29 | boundary, conjecture holds |
| (5,2,1) | 3 | 64 | 51 | 52 | 56 | conjecture fails |
| (6,2,1) | 3 | 105 | 79 | 80 | 85 | conjecture fails |
| (6,2,1) | 5 | 105 | 87 | 87 | 87 | boundary, conjecture holds |
| (7,2,1) | 5 | 160 | 133 | 134 | 138 | conjecture fails |
| (8,2,1) | 5 | 231 | 189 | 190 | 205 | conjecture fails |
| (8,2,1) | 7 | 231 | 198 | 198 | 198 | boundary, conjecture holds |
| (9,2,1) | 7 | 320 | 276 | 277 | 281 | conjecture fails |

  The cases (8,2,1) at p=5 and the p=7 boundary are new; the solver did not compute them.
- **C5 (falsification sweep of Corollary G):** I checked the Specht rank against f − T for every partition with p=3, n=5..8 and with p=5, n=7..8 (92 shapes). There were 0 violations; the criterion flags 11 shapes as failures.
- **Extra run (`extra_run.log`):**
  - p=11 (the case the solver dropped): (12,2,1) has rank 640 = f−T = f−O, so the boundary holds. (13,2,1) has f = 896, rank 806 ≤ f−T = 807 < f−O = 811, so the conjecture **fails**.
  - p=7, n=9 sweep: 30 shapes, 0 violations of Corollary G.

## 3. Negative controls (all must be rejected; all were)
- **NC1:** A single X_k matrix entry was changed by +1. The integrity check REJECTED it.
- **NC2:** X_k + p·I, which is invisible mod p. REJECTED, because the spectrum is wrong over the large prime.
- **NC3:** Off by one: X_{k−1} presented as X_k. REJECTED.
- **NC4:** A false claim of failure at the boundary (6,2,1), p=5. REJECTED, since rank 87 equals the prediction 87.
- **NC5:** The closed-form value A was increased by 1. REJECTED, since the DP gives A = 8.
- **NC6:** The naive bound T' = A + B, without the Peel correction, is contradicted by the true rank (133 > 130). REJECTED.
- **NC7:** A false claim of failure at the boundary (8,2,1), p=7. REJECTED, since rank 198 equals the prediction.

## 4. Proof review
Corollary G applies round-4 Theorem N, which was audited and promoted.
- The p-divisible contents available at k = p+1 are −p, 0 and p.
- V_p is trivial-isotypic and V_{−p} is sign-isotypic as S_p-modules.
- Every non-hook ν ⊢ p is a p-core, so it has no p-hook. Its Specht module is therefore simple and projective, and lies outside the principal block, so it has no trivial or sign factor.
- By Peel, a hook S^{(p−j,1^j)} has composition factors D_{j−1} and D_j. So trivial appears only for ν = (p) and (p−1,1), and sign only for (1^p) and (2,1^{p−2}).
- Adding a diagonal box gives the multiplicities t0 = f^{λ/(p−1,2)} and s0 = f^{λ/(2,2,1^{p−3})}.
- The resulting sum is B + (A−t0)^+ + (C−s0)^+. I find it correct, and the 122-shape sweep (C5 plus p=7) shows no counterexample.
- The case split in G21 (A ≥ B versus A < B) is correct.
- Cited and not re-derived: Peel's theorem, Nakayama's conjecture (blocks), Brauer–Nesbitt.

## 5. Literature and priority
- **Searches (2026-12-06):**
  - "Smith normal form Jucys-Murphy element Specht module Stanley conjecture counterexample"
  - "Grinberg Smith normal form Jucys-Murphy X_k Specht module eigenvalues contents conjecture"
- **What came back:**
  - Only Stanley's arXiv:1602.00166 states the conjecture. It describes it as open and supported by data for n ≤ 7.
  - Grinberg, arXiv:2507.20706 (v2, 20 Nov 2026), is lecture notes on the symmetric group algebra. Its abstract does not mention SNF or Conjecture 7.4.
  - I found no published paper or table giving counterexamples or failure families, so there is no published "record" to compare against.
- **The novelty claim is relative to the in-repo baseline:**
  - Round 4 gave k=4, p=3 3-corner families and hook families at k=p+1.
  - clank-lab, as cited by the solver, gave k=3, p=2. I did not independently re-inspect that PR.
- The new contribution is an infinite 3-corner failure family at k = p+1 for **every** odd prime p, holding on every X_k, S_p-stable lattice. It beats the local baseline; no published world record exists to beat.

**Caveats:**
- Stanley defines W_{λ,k} via "an integral basis" of ZS_n. The lattice-independence claim covers only lattices stable under X_k and S_{k−1}, which includes the Specht lattice and every Z S_n-invariant lattice.
- Sharpness at m = p+1 is verified only on the Specht lattice, for p = 3, 5, 7, 11.
- The other 3-corner families listed in the solver's "further evidence" remain unproved.

## Verdict
- Every numerical claim reproduces with my own code, and I added p=7 and p=11 instances that the solver did not compute.
- All 7 planted corruptions are rejected.
- The proof of Corollary G and G21 holds up on review, and a 122-shape falsification sweep found no counterexample.
- I found no prior publication of this family.

AUDIT_VERDICT: PROMOTE
