# VERDICT — stanley_snf_3corner_intermed, round 6

## 1. Live SOTA and literature gate (2026-12-06, about 21:50 UTC, before any compute)
**WebSearch (standard) queries:**
- (a) "Stanley Smith normal form Jucys-Murphy 3-corner Gelfand-Tsetlin conjecture 7.4 2026"
- (b) "arXiv 1602.00166 Smith normal form Jucys-Murphy Specht module counterexample"

**What came back:**
- On topic: only https://arxiv.org/pdf/1602.00166 (with mirrors https://ar5iv.labs.arxiv.org/html/1602.00166 and https://arxiv.org/abs/1602.00166v1).
- Unrelated: https://arxiv.org/pdf/1704.02412 (Donkin–Geranios, Hemmer's conjecture), https://arxiv.org/pdf/1703.01572 and https://arxiv.org/pdf/math/0503040.
- No 2026 work on Conjecture 7.4 turned up.

**Baseline (in-repo, promoted):**
- Round 4: Theorem N, plus hooks at k=p+1 and the k=4, p=3 families.
- Round 5: Corollary G, and Theorem G21 for (m,2,1) at every odd p.
- Round 5 explicitly left (n−4,2,2), (n−4,3,1) and (n−5,3,2) at k=p+1 **unproved**. It had only DP evidence for p ∈ {3,5,7,11}.
- clank-lab (PR #138) covers k=3, p=2 only.

## 2. Result (proof in `THEOREM_R.md`)
**Lemma R.** For odd p and k=p+1: if A > t0 ≥ 1 (or C > s0 ≥ 1), then Conjecture 7.4 fails on every X_k, S_p-stable lattice.
- Here A = f^{λ/(p+1)}, t0 = f^{λ/(p−1,2)}, and C, s0 are the conjugate counts.
- The key point is that B ≥ (p−1)·max(t0, s0), because the (p−1,2) subshape contributes to occ(2,2).

**Theorem R.** Take μ ⊢ r with 2 ≤ μ_1 ≤ p−1, and set λ = (m, μ). Then:
- A = C(y+r, r)·f^μ and t0 = C(y+r, r−2)·f^{μ/(2)}, where y = m−p−1.
- Conjecture 7.4 fails on every such lattice for all m ≥ p+1+y0(μ).
- y0(μ) is the least y with (y+1)(y+2) f^μ > r(r−1) f^{μ/(2)}. It does not depend on p, and y0 ≤ r−1 (y0 ≤ r−2 if ℓ(μ) ≥ 2).
- So failure holds for all n ≥ p+2r.

**What this covers:**
- It proves the three round-5 open 3-corner families for every admissible odd p:
  - (m,2,2): n ≥ p+7;
  - (m,3,1): n ≥ p+7, p ≥ 5;
  - (m,3,2): n ≥ p+9, p ≥ 5.
- It recovers G21.
- It gives families with arbitrarily many corners, e.g. (m,3,2,1) for m ≥ p+4.

**Comparison with SOTA:** this goes from one proved 3-corner family per prime (round 5) to all shapes (m, μ) with 2 ≤ μ_1 ≤ p−1, via one uniform closed form. It is a structural theorem, not a numeric bound.

**Honest limit found:** at (5,2,2), p=3, the criterion is silent (y = y0 − 1), yet the conjecture still fails on the Specht lattice (rank 95 < 100). So y0 is sufficient but not always sharp. At (7,3,1), p=5, it is sharp: rank 440 = predicted 440.

## 3. Verification (`python3 verify_win.py`)
- The verifier is standalone and written from scratch: pure Python plus numpy modular elimination.
- Run time 43.3 s wall, 112 MB RSS.
- Transcript (`verify_win.log`, verbatim):
```
=== Part 1: closed forms and criterion (exact DP) ===
PASS closed forms A=C(y+r,r)f^mu, t0=C(y+r,r-2)f^(mu/(2)), B>=(p-1)max(t0,s0), crit<=>y>=y0, crit=>T>O: 1079 (p,lambda) rows, 0 errors
PASS Lemma R (A>t0>=1 or C>s0>=1 => T>O) on all partitions n<=12, p=3,5,7: 130 instances, 0 violations
=== Part 2: Specht-lattice ranks (standard polytabloids, std-tabloid coordinates) ===
PASS (6, 2, 2) p=3 k=4 f=225: E unimodular mod p=True; spectrum check mod q: ok; y=2>=y0=2; rank_Fp W=174 <= f-T=180 < Conj7.4 predicted f-O=195 => Conj 7.4 FAILS [0.3s]
PASS (8, 3, 1) p=5 k=6 f=891: E unimodular mod p=True; spectrum check mod q: ok; y=2>=y0=2; rank_Fp W=714 <= f-T=720 < Conj7.4 predicted f-O=735 => Conj 7.4 FAILS [16.1s]
PASS (6, 2, 2, 1) p=3 k=4 f=1100: E unimodular mod p=True; spectrum check mod q: ok; y=2>=y0=2; rank_Fp W=890 <= f-T=925 < Conj7.4 predicted f-O=960 => Conj 7.4 FAILS [13.3s]
PASS (5, 2, 2) p=3 k=4 f=120 boundary y=1=y0-1: criterion silent (A=10,t0=10,T=20,O=20); rank_Fp W=95, Conj7.4 predicted 100, bound f-T=100 respected [0.1s]
PASS (7, 3, 1) p=5 k=6 f=550 boundary y=1=y0-1: criterion silent (A=15,t0=20,T=110,O=110); rank_Fp W=440, Conj7.4 predicted 440, bound f-T=440 respected [4.4s]
--- negative controls (each must be REJECTED) ---
PASS NC1 perturbed X_k entry (+1) rejected: rank(W-5) != f-45
PASS NC2 X_k+pI (invisible mod p) rejected: rank(W-5) != f-45
PASS NC3 X_5 presented as X_6 rejected: rank(W-5) != f-45
PASS NC4 tampered closed form A+1=46 rejected vs DP A=45
PASS NC5 hypothesis violated (mu_1=3>p-1=2): closed-form t0=42 != DP t0=35 -> rejected
PASS NC6 understated threshold y0-1 rejected for all 52 (p,mu) (criterion A>t0 false there)
PASS NC7 overclaimed failure at (7,3,1),p=5 rejected: rank 440 >= predicted 440
PASS NC8 naive bound T'=A+B=201 rejected: true rank 714 > f-T'=690
elapsed 43.2s
VERIFY: ALL CHECKS PASSED
	Elapsed (wall clock) time (h:mm:ss or m:ss): 0:43.34
	Maximum resident set size (kbytes): 111708
```
**How to read the negative controls:**
- "PASS NCx" means the corrupted or false claim was rejected.
- NC2 (+p·I) is invisible mod p; it is caught by the spectrum check over q = 2147483629.
- NC5 shows the hypothesis μ_1 ≤ p−1 is necessary for the t0 closed form.
- NC6 shows the threshold y0 cannot be lowered by 1, for any of the 52 (p, μ) tested.
- NC8 shows the Peel correction is necessary.
- NC7 targets the boundary (7,3,1), p=5, where the conjecture holds.
- I first ran NC7 at (5,2,2), p=3. It reported FAIL, because the conjecture also fails there (rank 95 < 100). That is a real finding, recorded above, not a verifier bug, so I moved the control to (7,3,1).

**Artifacts** in `/home/ubuntu/fable-daemon/runs/stanley_snf_3corner_intermed/round_6/`:
- `THEOREM_R.md`
- `verify_win.py`, `verify_win.log`, `time.log`
- `explore/scan_mu.py`, `explore/scan_mu.log`: 3952 (p, λ) rows, p ≤ 13, r ≤ 7, with 0 closed-form, threshold or criterion errors.

## Caveats
- **Cited, not derived:** round-5 Corollary G and round-4 Theorem N and Lemma (both promoted); Peel, Nakayama and Brauer–Nesbitt through those.
- **Scope of "every lattice":** lattices stable under X_k and S_{k−1}, as in rounds 4 and 5.
- **Specht-lattice instances:** computed only for p = 3 and 5. Larger p rests on the proof plus the DP checks (p ≤ 13).
- **Not proved:**
  - shapes with μ_1 ≥ p (for example (m,3,x) at p = 3);
  - the true threshold where y0 is not sharp (for example (5,2,2), p = 3).
- These results have not yet been independently audited.

STATUS: CANDIDATE_WIN
