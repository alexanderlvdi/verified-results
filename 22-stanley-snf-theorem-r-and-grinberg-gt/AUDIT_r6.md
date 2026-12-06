# AUDIT — round 6, Theorem R (stanley_snf_3corner_intermed)
(updated incrementally)

## 0. Scope read
Read ../VERDICT.md, ../THEOREM_R.md, ../verify_win.py, round_5/THEOREM_G.md (Corollary G), round_4/THEOREM_N.md (Lemma, Theorem N).
Lemma R proof re-derived by hand: needs only B >= (p-1)*t0 (term nu=(p-1,2) in occ(2,2): f^{(p-1,1)}*f^{lam/(p-1,2)}) and B >= s0; case split O in {A, C, occ(i,i)} checks out.

## 1. Independent verifier (audit_verify.py, log: audit_verify.log; 30.7 s wall, `timeout 180 nice -n 10`, ≤4 threads)
It shares no code with ../verify_win.py, and the methods differ:
- **Skew SYT counts.** Computed with the Aitken determinant f^{λ/μ} = N!·det[1/(λ_i−μ_j−i+j)!] in exact Fractions. The solver used corner-removal DP.
- **Specht lattice.** Built from standard polytabloids in the **full tabloid space** M^λ. rank_Fp(P) = f shows that S^λ_Z is pure in M^λ_Z at p. Then rank_Fp W = rank_Fp(X_k·P), so no standard-tabloid triangular solve is used (the solver relied on that solve).
- **Integrity check.** The rational spectrum is checked with rank(X_k·P − c·P) = f − mult(c) mod 30011, where mult(c) comes from brute-force SYT enumeration.
- **occ table.** Brute-force SYT counts are cross-checked against the ν-sum formula.

Results:
- **Part 1.**
  - 875 (p, λ=(m,μ)) rows, p ∈ {3,5,7,11}, r ≤ 7. In every row these hold with 0 errors:
    - A = C(y+r,r)·f^μ and t0 = C(y+r,r−2)·f^{μ/(2)};
    - B ≥ (p−1)·t0 and B ≥ s0;
    - (A > t0 ≥ 1) ⇔ y ≥ y0(μ);
    - criterion ⇒ T > O;
    - y0 ≤ r−1, and y0 ≤ r−2 when ℓ(μ) ≥ 2.
  - The y0 table in THEOREM_R matches for all 7 rows.
  - Lemma R was checked on all partitions with n ≤ 11, p ∈ {3,5,7}: 73 instances, 0 violations.
- **Part 2 (Specht lattice, exact ranks over F_p).** Every case has pure=True, spec=True and occ_match=True:

| λ | p | f | rank_Fp W | Conj 7.4 predicts f−O | Corollary G bound f−T | Outcome |
|---|---|---|---|---|---|---|
| (5,2,2) | 3 | 120 | 95 | 100 | 100 | conjecture fails; criterion silent, as the solver said |
| (6,2,2) | 3 | 225 | 174 | 195 | 180 | **conjecture fails** |
| (7,3,1) | 5 | 550 | 440 | 440 | 440 | conjecture consistent at the boundary |
| (8,3,1) | 5 | 891 | 714 | 735 | 720 | **conjecture fails** |

  All of the solver's reported numbers are reproduced exactly. The Corollary G bound is respected in every case.

## 2. Negative controls (all REJECTED by my verifier)
- NC1: one entry of X_k·P incremented by 1 — spectrum check fails.
- NC2: X_k + 3I — invisible mod 3, but caught by the rational spectrum check.
- NC3: X_{k−1} data presented as X_k (off-by-one k) — rejected.
- NC4: closed form A tampered to A+1 — rejected.
- NC5: hypothesis violated (μ = (3,1) at p = 3, μ_1 = p) — the closed form fails, so the hypothesis is necessary.
- NC6: a false claim that the conjecture fails at (7,3,1), p = 5 — rejected (rank 440 = predicted).
- NC7: threshold lowered to y0−1 for μ = (3,2), p = 7 — the criterion is silent there.
- NC8: occ table tampered by −1 — disagrees with the independent count.

## 3. Proof review
- **Lemma R.** The case analysis is correct. The only inputs are B ≥ (p−1)t0 ≥ 2t0 (proved by exhibiting the ν = (p−1,2) term of occ(2,2)) and B ≥ s0.
- **Theorem R closed forms.** The skew shapes λ/(p+1) and λ/(p−1,2) split into a row plus μ (or μ/(2)) that are not edge-adjacent, because μ_1 ≤ p−1. A disjoint union gives a multinomial count. This is correct, and confirmed numerically above.
- **Monotone threshold and y0 bounds.** Correct.
- **"Every lattice" claim.** This rests on round-5 Corollary G and round-4 Theorem N and Lemma, all previously promoted. They are cited, not re-proved here. Corollary G was consistent with all 4 exact Specht ranks above.

## 4. Literature / priority
- WebSearch (2026-12-06) used two queries on SNF, Jucys–Murphy, Specht and Conjecture 7.4.
- It returned only the source survey: Stanley, "Smith Normal Form in Combinatorics", arXiv:1602.00166, §7, Conjecture 7.4. The conjecture is based on Grinberg's SNF data for n ≤ 7. The search also returned unrelated SNF papers (arXiv:1502.00922, 1508.04746, 1704.03539, 1311.6123).
- I found no published counterexample to Conjecture 7.4, and no published treatment of k = p+1 families. All failures here have n ≥ 8, outside Grinberg's n ≤ 7 data range, so there is no conflict.
- **Priority statement:** the result beats the in-repo baseline (round 5 left (m,2,2), (m,3,1), (m,3,2) unproved). There is no numeric "world record" to beat. Relative to the literature, it is new as far as this search could determine; I found no prior disproof or family of counterexamples. This is not proof of novelty.

## 5. Caveats
- Exact lattice ranks were computed only for p ∈ {3,5}. Larger p relies on the proof plus the formula checks up to p = 11.
- Shapes with μ_1 ≥ p are not covered, as the solver itself states.
- The y0 threshold is not sharp in general: (5,2,2), p = 3 is a failure below it.

## Conclusion
Every claimed number was reproduced by an independent method. The proof steps are elementary and correct. All 8 negative controls were rejected. No conflicting prior literature was found.

AUDIT_VERDICT: PROMOTE
