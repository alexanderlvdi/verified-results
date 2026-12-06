# VERDICT — stanley_snf_3corner_intermed, round 4

## 1. Live SOTA / literature gate (checked 2026-12-06, about 21:23–21:25 UTC, before any compute)

**Searches.**
- `WebSearch` "clank-lab counterexample Stanley conjecture Smith forms Jucys-Murphy elements" returned https://github.com/6/clank-lab/pull/138 and https://github.com/6/clank-lab. No arXiv or peer-reviewed follow-up to https://arxiv.org/abs/1602.00166 was returned.
- The clank-lab paper (PR #138, file `results/stanley-smith-forms/paper/paper.tex` at commit 9da6e87) was fetched and read in full. A `web-fetch` subagent did the reading; its report is summarised below.

**What clank-lab contains.**
- (3,1,1) at k=3 and k=5. (5,2) at k=7, weak-remark failure, on the Specht lattice only.
- **A k=3 theorem only:** on every S_3-stable lattice, SNF(X_3) = (1^{f-m}, 2^m), and "Conj 7.4 holds at k=3 iff λ_1≤2 or ≤2 rows".
- No general-k criterion, nothing for k≥4 with n≥5, nothing on p=3 or general p, nothing on hooks at k=p+1, and nothing on Grinberg saturation.

**Baseline, restated with the round-3 audit correction.**
- The infinite, lattice-independent k=3 families are prior art (clank-lab). I do **not** claim a "first intermediate-k family".
- Round 3's Theorem L was not promoted. It needs |P|=2 eligible eigenvalues and a dominance/regularity hypothesis.
- The statement is read verbatim from the seed `stanley-snf-1602.00166.txt`, lines 733–741. Conjecture 7.4 covers all 1≤k≤n.

## 2. Result (full proofs in `THEOREM_N.md`)

**Theorem N** (any k, any p, any number of p-divisible eigenvalues; holds on every lattice stable under X_k and S_{k-1}, in particular every Z[S_n]-invariant lattice):
  rank_Fp(X_k|M) ≤ f − Σ_D dim D · max_{c∈P} [L̄_c : D].
- [L̄_c : D] = Σ_μ a_{c,μ} d_{μD}. This is lattice-independent by Brauer–Nesbitt.
- Conjecture 7.4 forces rank_Fp = f − O, where O is the maximum occupancy of a cell with p | content (Lemma in `THEOREM_N.md`). So bound < f − O means the conjecture fails on every such lattice.
- *Proof steps:* the resultant of the p- and non-p-eigenvalue factors is a p-adic unit, which gives an idempotent splitting; X̄_k kills every pure eigenlattice L̄_c (c≡0); a sum of submodules contains each composition factor at least max_c times.
- It strictly generalises Theorem L: no regularity hypothesis, and |P| ≥ 3 is allowed.

**Corollary H (new infinite family for every odd prime p, intermediate k = p+1).**
- Hooks (a,1^b) with a ≥ p+1 and b ≥ p fail Conjecture 7.4 at k = p+1 on every invariant lattice.
- The bound is rank_Fp ≤ f − A − C < f − max(A,C), with A = C(a+b−p−1, b) and C = C(a+b−p−1, a−1).
- The proof needs only that trivial ≇ sign mod p (p odd). No decomposition tables are used.
- Round 3's Theorem L does not fire on these. clank-lab is k=3 only.

**Corollary N4 (k=4, p=3, closed form).** With A = f^{λ/(4)}, B = f^{λ/(2,2)}, C = f^{λ/(1^4)}: failure on every lattice if max(A,B) + max(B,C) > max(A,2B,C). This gives:
- 3-corner (n−3,2,1) for n ≥ 8; the hypothesis sharpens round 3's A ≥ 2B to A > B;
- 3-corner shapes with ≥4 rows, (n−4,2,1,1) for n ≥ 9 and (n−5,2,1,1,1) for n ≥ 9. Here 3 divides all three eigenvalues 3, 0, −3, so Theorem L cannot apply.
- The ≥4-row families are checked by closed-form inequality for n < 60. The hooks and (n−3,2,1) are proved for all n.

**Coverage and corroboration** (Specht lattice, exact; `explore/thmN.py`, logs `explore/n8.log` and `explore/n9.log`; k ∈ {4,5,6}, p ∈ {2,3,5} where a table exists):

| | n ≤ 8 | n = 9 |
|---|---|---|
| Failing rows | 47 | 105 |
| Covered by Theorem N | 26 | 62 |
| Contradictions | 0 | 0 |
| Bound violations | 0 | 0 |

- At n = 9, 40 of the 62 covered triples are **not** covered by round-3 Theorem L, and 28 have |P| ≥ 3.
- Coverage is partial. For example, (5,4) and (5,2,2) at k=4, p=3 fail with rank below the Theorem N bound.

**Comparison with SOTA.**
- This is a structural result, not a numeric bound.
- **New relative to live public sources:**
  - a general lattice-independent criterion for arbitrary k with any number of p-divisible eigenvalues;
  - an infinite family at an intermediate k for **every odd prime** (hooks, k=p+1);
  - k=4/k=5 families with |P| ≥ 3, including 3-corner shapes with ≥4 rows.
- **Not claimed:** priority for intermediate-k failures as such (clank-lab k=3), or a full classification.

## 3. Verification transcript (`python3 verify_win.py`)
- The verifier is standalone pure Python using fractions. It shares no code with `explore/` or with the round-3 scripts.
- It rebuilds the Specht lattice from scratch: polytabloids, the full-tabloid identity, eigen-data from SYT enumeration, p-saturated eigenlattices, ranks, decomposition-table consistency via Gram ranks, a second invariant lattice, closed forms, and the negative controls.

Artifacts are in `/home/ubuntu/fable-daemon/runs/stanley_snf_3corner_intermed/round_4/`:
- `verify_win.py`, `verify_win.log`, `time.log`;
- `THEOREM_N.md`;
- `explore/thmN.py`, `explore/hookp.py`, `explore/n8.log`, `explore/n9.log`;
- `explore/thmL.py` and `explore/specht.py`, which are round-3 copies used only for exploration and the Theorem-L comparison.

From `time.log`:
```
	Elapsed (wall clock) time (h:mm:ss or m:ss): 0:09.65
	Maximum resident set size (kbytes): 134948

PASS S_3 p=2: dims D = [1, 2]; rows sum to f^mu; unitriangular & dominance-consistent
PASS S_3 p=3: dims D = [1, 1]; rows sum to f^mu; unitriangular & dominance-consistent
PASS S_4 p=2: dims D = [1, 2]; rows sum to f^mu; unitriangular & dominance-consistent
PASS S_4 p=3: dims D = [1, 3, 1, 3]; rows sum to f^mu; unitriangular & dominance-consistent
PASS S_5 p=5: dims D = [1, 3, 5, 3, 5, 1]; rows sum to f^mu; unitriangular & dominance-consistent
PASS (4, 1, 1, 1) k=4 p=3 f=20: P=[-3, 3] m=[1, 1]; table bound sum_D dimD*max[L_c:D]=2; Specht-lattice dim(sum Lbar_c)=2; rank_Fp W=18 <= f-bound=18 < Conj7.4 predicted 19  => Conj 7.4 FAILS on every X_k,S_3-stable lattice  [0.0s]
PASS (5, 2) k=4 p=3 f=14: P=[0, 3] m=[2, 3]; table bound sum_D dimD*max[L_c:D]=4; Specht-lattice dim(sum Lbar_c)=4; rank_Fp W=10 <= f-bound=10 < Conj7.4 predicted 11  => Conj 7.4 FAILS on every X_k,S_3-stable lattice  [0.0s]
PASS (5, 2, 1) k=4 p=3 f=64: P=[0, 3] m=[8, 8]; table bound sum_D dimD*max[L_c:D]=12; Specht-lattice dim(sum Lbar_c)=13; rank_Fp W=51 <= f-bound=52 < Conj7.4 predicted 56  => Conj 7.4 FAILS on every X_k,S_3-stable lattice  [0.2s]
PASS (5, 1, 1, 1) k=5 p=3 f=35: P=[-3, 3] m=[3, 9]; table bound sum_D dimD*max[L_c:D]=12; Specht-lattice dim(sum Lbar_c)=12; rank_Fp W=23 <= f-bound=23 < Conj7.4 predicted 26  => Conj 7.4 FAILS on every X_k,S_4-stable lattice  [0.3s]
PASS (4, 2, 1) k=5 p=2 f=35: P=[-2, 0, 2] m=[8, 9, 10]; table bound sum_D dimD*max[L_c:D]=11; Specht-lattice dim(sum Lbar_c)=12; rank_Fp W=23 <= f-bound=24 < Conj7.4 predicted 25  => Conj 7.4 FAILS on every X_k,S_4-stable lattice  [0.3s]
PASS (6, 2) k=5 p=2 f=20: P=[0, 2, 4] m=[3, 2, 3]; table bound sum_D dimD*max[L_c:D]=5; Specht-lattice dim(sum Lbar_c)=5; rank_Fp W=14 <= f-bound=15 < Conj7.4 predicted 17  => Conj 7.4 FAILS on every X_k,S_4-stable lattice  [0.3s]
PASS (5, 2, 1) k=5 p=2 f=64: P=[-2, 0, 2, 4] m=[11, 12, 15, 2]; table bound sum_D dimD*max[L_c:D]=16; Specht-lattice dim(sum Lbar_c)=18; rank_Fp W=46 <= f-bound=48 < Conj7.4 predicted 49  => Conj 7.4 FAILS on every X_k,S_4-stable lattice  [0.7s]
PASS (4, 1, 1, 1, 1) k=4 p=3 f=35: P=[-3, 3] m=[4, 1]; table bound sum_D dimD*max[L_c:D]=5; Specht-lattice dim(sum Lbar_c)=5; rank_Fp W=30 <= f-bound=30 < Conj7.4 predicted 31  => Conj 7.4 FAILS on every X_k,S_3-stable lattice  [0.7s]
PASS (4, 1, 1, 1): Gram form nondegenerate mod 3; no second lattice of this type
PASS (6, 2) k=5 p=2: second lattice L'=L+(1/p)Rad_p (dim Rad=6) exactly S_n-invariant & X_k-stable; rank_Fp W'=14 <= 15 < predicted 17  [0.8s]
PASS (4, 1, 1, 1, 1): Gram form nondegenerate mod 3; no second lattice of this type
PASS family hooks (a,1^b), a>=4, b>=3 (2 corners, intermediate k=4, p=3, three 3-divisible eigenvalues 3,0,-3): covered for all a,b<40 [closed form: A=C(a+b-4,b), B=0, C=C(a+b-4,a-1)>0 => A+C>max(A,C)]
PASS family (n-3,2,1) [3 corners], k=4, p=3: covered for 8<=n<80 (A=2C(n-4,3)>B=n-4>0); n=7 not covered
PASS families (n-4,2,1,1) n>=9 (n=8 not covered) and (n-5,2,1,1,1) n>=9 [3 corners, >=4 rows, p divides 3 eigenvalues; outside Theorem L]: covered for n<60
PASS hook closed forms A=C(a+b-4,b), B=0, C=C(a+b-4,a-1) verified a,b<25
PASS Corollary H closed forms: A=f^{lam/(p+1)}=C(a+b-p-1,b), C=f^{lam/(1^{p+1})}=C(a+b-p-1,a-1) >0 for a>=p+1,b>=p (p in 3..13), boundary a=p / b=p-1 gives 0
PASS Corollary H instance (6, 1, 1, 1, 1, 1) k=6 p=5 f=252: P=[-5, 5], V_p=(S^(5))^1, V_-p=(S^(1^5))^1; rank_F5 W=250 <= f-A-C=250 < Conj7.4 predicted 251  [9.5s]
PASS Corollary H instance (4, 1, 1, 1) k=4 p=3 f=20: P=[-3, 3], V_p=(S^(3))^1, V_-p=(S^(1^3))^1; rank_F3 W=18 <= f-A-C=18 < Conj7.4 predicted 19  [9.5s]
--- negative controls (each must be REJECTED / detected) ---
PASS NC1 perturbed W entry (+1) -> trace/eigen check rejects
PASS NC2 +3 on diagonal (invisible mod 3) -> exact trace check rejects
PASS NC3 corrupted decomposition matrix S_3 p=3 -> dim/consistency check rejects
PASS NC4 (4,2),k=4,p=3 (Conj holds, rank=pred=7): criterion not triggered
PASS NC5 (4,2,1),k=4,p=3 has A=B=2 -> closed-form criterion correctly NOT triggered
PASS NC6 X_5 matrix presented as X_4 -> eigen-data mismatch rejects
PASS NC7 (4,1,1,1),k=4 with p=2 -> bound not below prediction (criterion silent): (4, 1, 1, 1) k=4 p=2 f=20: P=[-2, 2] m=[6, 6]; table bound sum_D dimD*max[L_c:D]=6; Specht-lattice dim(sum Lbar_c)=8; rank_Fp W=12 <= f-bound=14 < Conj7.4 predicted 14
PASS NC8 dropped term (only c=3) -> no contradiction with prediction
PASS NC9 fake lattice L+(1/3)e_0 for (4,1,1,1) -> S_7-invariance check rejects
PASS NC10 p=2 (trivial=sign mod 2) hook (3,1,1),k=3: H-type bound collapses to max(A,C) -> no claim (k=3 is clank-lab's regime)
elapsed 9.6s
VERIFY: ALL CHECKS PASSED
```
- "PASS NCx" means the corrupted or invalid input was rejected, or the criterion correctly stayed silent.
- NC2 is invisible mod 3 and is caught by the exact trace check.
- NC4 is a genuine baseline where the conjecture holds: (4,2), k=4, rank = prediction = 7.

- **NC7 display quirk:** its message string prints the fixed template "f-bound=14 < … predicted 14". The real values are bound 14 = prediction 14, so the criterion is silent, and that is what the control checks. The conjecture does fail there (rank 12), but Theorem N does not detect it at p=2, and we make no claim.

## Caveats
- **Cited, not derived:** the decomposition matrices of S_3, S_4 (p=2,3) and S_5 (p=5) used by Theorem N's tables (James LNM 682, Appendix). The verifier only checks them for consistency (Gram-rank dimensions, row sums, unitriangularity/dominance).
- **No table needed:** Corollary H uses only trivial ≠ sign for odd p.
- **Scope of "every lattice":** lattices stable under X_k and S_{k-1}, which includes every Z[S_n]-invariant lattice. A bare basis that only block-diagonalises X_k is not covered, as the round-3 audit noted.
- **Second lattices:** the exact second-lattice check found a non-trivial second lattice only for (6,2) at k=5, p=2. For the hooks at p=3, the normalised Gram form is nondegenerate mod 3, so there is no second lattice of that type.
- **Not independently audited yet.**

STATUS: CANDIDATE_WIN
