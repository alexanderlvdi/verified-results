# AUDIT — stanley_snf_3corner_intermed round 4 (Theorem N / Corollary H / Corollary N4)

## 1. Independent reproduction (audit_verify.py + run_audit.py, log audit_run.log, 36 s wall)
Own implementation, no solver code: Specht lattice = Z-span of standard polytabloids in M^λ; coordinates on
standard tabloids (A = coord matrix, invertible mod p, Q1, Q2); X_k computed by permuting tabloids.
Integrity checks on W: trace = Σ c·m_c (exact mod 1000003), Π(W−c)=0, rank(W−c)=f−m_c, W commutes with
S_{k-1} generators, and Jucys–Murphy recursion X_k = s X_{k-1} s + s (s=(k−1 k)).
Results (rank over F_p vs Conj 7.4 prediction f−O):
- CorH (4,1^3) k=4 p=3: rank 18 = f−A−C < pred 19
- CorH (5,1^3) k=4 p=3: 30 = f−A−C < 31;  (4,1^4): 30 < 31;  (5,1^4): 60 = f−A−C < 65
- CorH (6,1^5) k=6 p=5, f=252: rank 250 = f−A−C < pred 251
- N4 (5,2,1) k=4 p=3: rank 51 ≤ bound 52 < pred 56
- CorH closed forms A=C(a+b−p−1,b), C=C(a+b−p−1,a−1) and P={p,−p} match SYT enumeration (p=3,5).
- Lattice independence spot-check: L' = L + (1/p)L_c (L_c = p-saturated eigenlattice), verified stable under
  X_k and S_{k-1}; rank stays 18<19 / 18<19 / 30<31 for (4,1^3) c=±3, (5,1^3) c=3.

## 2. Negative controls (all rejected)
NC1 W entry +1 → non-commuting with S_{k-1}; NC2 +3 on diagonal (invisible mod 3) → trace mismatch;
NC3 X_5 presented as X_4 → eigen-multiplicity mismatch; NC4 overclaimed bound f−A−C−1 → rejected;
NC5 hook (4,1,1) outside hypotheses (b=p−1) → no failure (rank=pred=9); NC6 tampered occupancy → closed-form
mismatch; NC7 fake lattice L+(1/3)e_0 → not X_k-stable; NC8 off-diagonal −1 in (5,1^3) → annihilation fails.
(An early NC1 version with only spectral checks was NOT caught — the spectrum survived the perturbation —
so I added the commutation/JM-recursion checks; now caught.)

## 3. Proof review
Theorem N: Res(g,h) p-adic unit ⇒ idempotent e∈Z_(p)[W] splitting M=E⊕E' with W|E' unimodular; L_c=E∩V_c pure,
p|c ⇒ W̄ kills L̄_c; Brauer–Nesbitt gives lattice-independent composition factors; Σ ⊇ each L̄_c. Correct.
Corollary H: for odd p, L̄_p is trivial-isotypic and L̄_{−p} sign-isotypic for S_p, trivial≠sign ⇒ L̄_p∩L̄_{−p}=0,
dim Σ = A+C > max(A,C) = O. Correct and elementary. Lemma (rank predicted = f−O) correct.
Scope caveat (acknowledged by solver): "every lattice" = every Z_(p)-lattice stable under X_k and S_{k-1};
not an arbitrary Z-basis that merely block-diagonalises X_k as Stanley's wording might allow.

## 4. Literature / priority
- WebSearch (2026-12-06, extended and standard) found no peer-reviewed or arXiv follow-up to Stanley's
  Conj. 7.4 (arXiv:1602.00166, §7). The only public prior work is clank-lab, "A counterexample to Stanley's
  conjecture on Smith forms of Jucys-Murphy elements" (github.com/6/clank-lab, PR #138; paper.tex dated
  Nov 22 2026). I fetched it:
  - Theorem 6 / Corollary 7: every lattice at k=3, prime 2 only; "holds at k=3 iff λ_1≤2 or at most two rows".
  - Isolated counterexamples: (3,1,1) at k=3 and k=5, and (5,2) at k=7, all with p=2.
  - It contains no result for k≥4 at p≥3, nothing on hooks at k=p+1, and no composition-factor or
    decomposition-matrix criterion.
  - Its n≤8 census may list individual small failures, which I did not fetch.
- Arguably related but not overlapping: arXiv:1706.02860 (integral forms of hook Specht modules) and
  arXiv:1107.3076 (mod-p reductions of JM idempotents). Neither treats SNF of X_k.
- Conclusion: Theorem N (a general criterion that holds on every X_k,S_{k-1}-stable lattice) and Corollary H
  (every odd p; hooks at k=p+1) are new relative to every public source I found. This is a STRUCTURAL result.
  There is no published numeric "world record" to beat, and no priority is claimed for intermediate-k
  failures as such. The solver correctly concedes that k=3 belongs to clank-lab.

## 5. Residual caveats
- The S_3/S_4/S_5 decomposition tables behind the general Theorem N tables are cited (James), not derived.
  Corollary H needs none. Corollary N4 uses only the standard S_3 mod 3 table.
- The ≥4-row N4 families are checked by closed-form inequality only for n<60, as the solver states.
- "Every lattice" means every lattice stable under X_k and S_{k-1}. Failure on the Specht lattice (Grinberg's
  setting) is reproduced directly.

## Verdict
- The computations reproduce independently.
- 8/8 planted corruptions are rejected.
- The proofs of Theorem N, Corollary H and the Lemma are correct on review.
- The narrowed novelty claim survives the priority check against clank-lab.

AUDIT_VERDICT: PROMOTE
