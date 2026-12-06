# VERDICT — stanley_snf_3corner_intermed, round 5

## 1. Live SOTA and literature gate (2026-12-06, before any compute)
**WebSearch (standard) queries:**
- (a) "Stanley Smith normal form Jucys-Murphy 3-corner Gelfand-Tsetlin conjecture 7.4 2026"
- (b) "arXiv 1602.00166 Smith normal form Jucys-Murphy element Specht module counterexample"
- (c) "mathoverflow 484782 Smith normal form Jucys-Murphy"

**What came back:**
- The only on-topic hit was https://arxiv.org/pdf/1602.00166 (Stanley). The rest were unrelated, e.g. https://arxiv.org/pdf/1107.3076 and https://arxiv.org/pdf/1508.04746.
- There was no 2026 follow-up settling Conjecture 7.4, and the MO #484782 page was not indexed.

**Baseline (live, in-repo):**
- Round 4 (PROMOTED) has Theorem N, a lattice-independent criterion. Its use at a given (k,p) needs the decomposition matrix of S_{k-1}, and the tables exist only for S_3, S_4, S_5.
- Its infinite families are hooks at k=p+1 (Corollary H), and the k=4, p=3 families (Corollary N4).
- clank-lab (github.com/6/clank-lab PR #138) has k=3, p=2 only.
- **No 3-corner family at an intermediate k was known for any prime p ≥ 5.** Theorem N could not reach it: for k=p+1 ≥ 8 there is no S_p table.

## 2. Result (proofs in `THEOREM_G.md`)
**Corollary G** (every odd p, k=p+1, every shape λ, no decomposition tables). It uses only Peel's hook theorem and the fact that non-hooks of p are p-cores:
- rank_Fp(X_{p+1} | M) ≤ f − T, with T = B + (A−t0)^+ + (C−s0)^+, on every X_k- and S_p-stable lattice M.
- The quantities are A = f^{λ/(p+1)}, C = f^{λ/(1^{p+1})}, B = dim V_0, t0 = f^{λ/(p−1,2)}, s0 = f^{λ/(2,2,1^{p−3})}.
- Conjecture 7.4 fails whenever T > O.
- It recovers round 4's Corollaries H and N4 as special cases.

**Theorem G21** (3-corner family, every odd prime p): λ = (m,2,1) fails Conjecture 7.4 at k=p+1 on every invariant lattice for all m ≥ p+2.
- The criterion reduces to 2·C(m+2−p,3) > m−p+2, which holds iff m ≥ p+2. This is proved in closed form.
- At the boundary m = p+1 the conjecture **holds** on the Specht lattice for p=3 and p=5 (computed). So the threshold is sharp there.

**Further closed-form evidence (not proved):** (n−4,2,2), (n−5,3,2) and (n−4,3,1) fail for n ≥ p+7, p+9 and p+7 respectively, for p ∈ {3,5,7,11}. See `explore/corG.log`.

**Comparison with SOTA:** this is the first infinite 3-corner failure family at intermediate k for **every** odd prime, holding on every lattice. Previously the 3-corner families existed only at k=4, p=3 (round 4), or at k=3, p=2 (clank-lab). This is a structural result, not a numeric bound.

## 3. Verification (`python3 verify_win.py`)
- The verifier is standalone: pure Python plus numpy mod-q integer arithmetic, sharing no code with `explore/` or earlier rounds.
- Run time 7.55 s wall, 60 MB RSS (from `time.log`).
- Transcript (`verify_win.log`, verbatim):
```
PASS closed forms (m,2,1)=(4,2,1) p=3 k=4: A=2 occ(1,1)=6 t0=3 P=[0, 3] O=6 T=6 -> criterion silent
PASS closed forms (m,2,1)=(5,2,1) p=3 k=4: A=8 occ(1,1)=8 t0=4 P=[0, 3] O=8 T=12 -> FAIL Conj (T>O)
PASS closed forms (m,2,1)=(6,2,1) p=3 k=4: A=20 occ(1,1)=10 t0=5 P=[0, 3] O=20 T=25 -> FAIL Conj (T>O)
PASS closed forms (m,2,1)=(7,2,1) p=3 k=4: A=40 occ(1,1)=12 t0=6 P=[0, 3] O=40 T=46 -> FAIL Conj (T>O)
PASS closed forms (m,2,1)=(6,2,1) p=5 k=6: A=2 occ(1,1)=18 t0=3 P=[0, 5] O=18 T=18 -> criterion silent
PASS closed forms (m,2,1)=(7,2,1) p=5 k=6: A=8 occ(1,1)=22 t0=4 P=[0, 5] O=22 T=26 -> FAIL Conj (T>O)
PASS closed forms (m,2,1)=(8,2,1) p=5 k=6: A=20 occ(1,1)=26 t0=5 P=[0, 5] O=26 T=41 -> FAIL Conj (T>O)
PASS closed forms (m,2,1)=(9,2,1) p=5 k=6: A=40 occ(1,1)=30 t0=6 P=[0, 5] O=40 T=64 -> FAIL Conj (T>O)
PASS closed forms (m,2,1)=(8,2,1) p=7 k=8: A=2 occ(1,1)=33 t0=3 P=[0, 7] O=33 T=33 -> criterion silent
PASS closed forms (m,2,1)=(9,2,1) p=7 k=8: A=8 occ(1,1)=39 t0=4 P=[0, 7] O=39 T=43 -> FAIL Conj (T>O)
PASS closed forms (m,2,1)=(10,2,1) p=7 k=8: A=20 occ(1,1)=45 t0=5 P=[0, 7] O=45 T=60 -> FAIL Conj (T>O)
PASS closed forms (m,2,1)=(11,2,1) p=7 k=8: A=40 occ(1,1)=51 t0=6 P=[0, 7] O=51 T=85 -> FAIL Conj (T>O)
PASS 2*C(x,3)>x  <=>  x>=4 (x=m+2-p), checked x<500 (and (x-1)(x-2)>3 algebraically)
PASS T>O <=> m>=p+2 for p<=23, m<p+200 (closed form)
PASS (5, 2, 1) k=4 p=3 f=64: Amat unimodular mod p=True; integrity mod 32749: ok; rank_Fp W=51 <= f-T=52 < Conj7.4 predicted f-O=56  => Conj 7.4 FAILS  [0.0s]
PASS (6, 2, 1) k=4 p=3 f=105: Amat unimodular mod p=True; integrity mod 32749: ok; rank_Fp W=79 <= f-T=80 < Conj7.4 predicted f-O=85  => Conj 7.4 FAILS  [0.1s]
PASS (7, 2, 1) k=6 p=5 f=160: Amat unimodular mod p=True; integrity mod 32749: ok; rank_Fp W=133 <= f-T=134 < Conj7.4 predicted f-O=138  => Conj 7.4 FAILS  [0.6s]
PASS (9, 2, 1) k=8 p=7 f=320: Amat unimodular mod p=True; integrity mod 32749: ok; rank_Fp W=276 <= f-T=277 < Conj7.4 predicted f-O=281  => Conj 7.4 FAILS  [5.9s]
PASS (4, 2, 1) k=4 p=3 f=35 (boundary m=p+1, criterion silent T=6<=O=6): rank_Fp W=29, predicted 29, Theorem N bound f-T=29 respected  [0.0s]
PASS (6, 2, 1) k=6 p=5 f=105 (boundary m=p+1, criterion silent T=18<=O=18): rank_Fp W=87, predicted 87, Theorem N bound f-T=87 respected  [0.2s]
--- negative controls (each must be REJECTED) ---
PASS NC1 perturbed W entry (+1) rejected: minimal polynomial check fails
PASS NC2 +p on diagonal (invisible mod p) rejected: trace 325!=320
PASS NC3 X_7 presented as X_6 rejected: trace 384!=320
PASS NC4 tampered A+1=9 mismatches SYT enumeration 8
PASS NC5 boundary m=p+1 ((6,2,1),p=5): criterion correctly silent
PASS NC6 wrong shape (7,3,1) fed to (m,2,1) closed forms rejected: enum A=15 occ11=110 vs (8, 22)
PASS NC7 overclaimed failure at boundary (6,2,1),p=5 rejected: rank 87 = predicted 87
PASS NC8 dropped composition-factor correction (T'=B+A=30) rejected: rank 133 > f-T'=130
elapsed 7.4s
VERIFY: ALL CHECKS PASSED
	Elapsed (wall clock) time (h:mm:ss or m:ss): 0:07.55
	Maximum resident set size (kbytes): 60120
```

**How to read the negative controls:**
- "PASS NCx" means the corrupted or false claim was rejected.
- NC2 adds +p, which is invisible mod p, and is caught by the exact trace check mod 32749.
- NC8 shows that the Peel trivial-factor correction is necessary: the naive bound would be contradicted by the actual rank.

**Artifacts** in `/home/ubuntu/fable-daemon/runs/stanley_snf_3corner_intermed/round_5/`:
- `THEOREM_G.md`
- `verify_win.py`, `verify_win.log`, `time.log`
- `explore/corG.py`, `explore/corG.log`

## Caveats
**Cited results, not derived here:**
- Peel's hook decomposition theorem (James LNM 682, Thm 24.1).
- The Nakayama block classification.
- Brauer–Nesbitt.
- Round-4 Theorem N (audited and promoted).

**Computed checks:**
- The Specht-lattice instances were computed for p=3, 5, 7 (k up to 8). The p=11 instance (f=896) was dropped because of verifier time.
- The p≥7 cases rest on the proof plus the closed-form checks.

**Scope and status:**
- "Every lattice" means every lattice stable under X_k and S_{k−1}, as in round 4.
- Sharpness at m=p+1 is shown only on the Specht lattice, and only for p=3 and p=5.
- These results have not yet been independently audited.

STATUS: CANDIDATE_WIN
