# VERDICT — stanley_snf_3corner_intermed, round 2 (Target 3: Grinberg's Z-Gelfand–Tsetlin saturation)

## 1. Live SOTA and literature gate (checked 2026-12-06, about 20:40 UTC, before any compute)

**Searches run (`WebSearch`):**
1. `Grinberg Gelfand-Tsetlin subalgebra integers direct addend Z[S_n] Jucys-Murphy mathoverflow`.
   - No MO thread was returned and no result on the integral direct-addend question.
   - Hits were general GT theory only: https://arxiv.org/pdf/2507.20706, https://arxiv.org/pdf/math/0503040.
2. `Stanley Smith normal form Jucys-Murphy 3-corner Gelfand-Tsetlin 2026`.
   - Returned only https://arxiv.org/pdf/1602.00166 and unrelated SNF papers. No 2026 result.
3. `mathoverflow 484782`. The question page was not indexed and no answer was found.

**Baseline** (seed `/home/ubuntu/overnight_phase3/seeds/stanley_snf/README.md`, item 3):
- $\mathbb Z[X_1..X_n]$ was proved to be a direct addend of $\mathbb Z[S_n]$ only for $n=3,4,5$.
- For $n=6,7$ there was only mod-$p$ evidence, for $p\in\{2,3,5,7,11,13\}$. That does not exclude other primes, so it is not a proof.
- The round-1 verdict lists Target 3 as "not attempted".

## 2. Result (full proof in `THEOREM_GT_SAT.md`)

**Theorem.** For $n=6,7,8$ (and again $3\le n\le5$), the $\mathbb Z$-algebra $A_n=\mathbb Z[X_1,\dots,X_n]$ is saturated in $\mathbb Z[S_n]$, for **every** prime. So $A_n$ is a $\mathbb Z$-direct addend of $\mathbb Z[S_n]$: the exact index $[\,(A_n\otimes\mathbb Q)\cap\mathbb Z[S_n] : A_n\,]$ is $1$. The ranks are $r_n=76, 232, 764$.

**Method (finite certificate):**
1. BFS over JM monomials, with a mod-$P$ independence test, gives a basis $G$ of $r_n$ monomials. This $r_n$ equals #involutions $=\dim_\mathbb Q$ GZ (Okounkov–Vershik); for $n\le6$ it is also checked exactly as $\operatorname{rank}_\mathbb Q(G\cup X_kG)$.
2. Compute the exact $d=\det(G|_S)\ne0$ on $r_n$ pivot coordinates $S$. Only primes dividing $d$ can obstruct saturation.
3. Factor $d$ completely by trial division (cofactor 1). The factorisations are $2^{13}$ ($n=6$), $2^{60}5^6$ ($n=7$) and $2^{281}3^4 5^{24}$ ($n=8$).
4. For each such $p$, show $\operatorname{rank}_{\mathbb F_p}(G\cup X_kG)=r_n$:
   - for $n\le7$ by a direct rank computation;
   - for $n=8$ by a $764\times764$ minor that is nonzero mod $p$, stored as a per-prime certificate.

**Search speed-up.** $\sigma\mapsto\sigma^{-1}$ fixes $A_n$ pointwise, so projecting onto one coordinate per $\{\sigma,\sigma^{-1}\}$ loses nothing.

**Comparison with SOTA.** This strictly extends the baseline. Saturation for $n=6,7$ was previously only checked for 6 primes; it is now proved for all primes, and $n=8$ is new.

**Not done:** Targets 1 and 2 were not advanced this round. The round-1 3-corner results stand as they were.

## 3. Verification transcript

Command: `python3 verify_win.py` (standalone, independent of the search code). It uses its own lexicographic permutation enumeration and left multiplication (value swaps), and recomputes everything from the monomial words.

Measured cost: wall 0:48.63, max RSS 856 MB.

```
PASS n=3 r=4 d=+-1  -> Z[X_1..X_n] SATURATED in Z[S_n]   [0.0s]
PASS n=4 r=10 d=+-1  -> Z[X_1..X_n] SATURATED in Z[S_n]   [0.0s]
PASS n=5 r=26 d=+-2^3  -> Z[X_1..X_n] SATURATED in Z[S_n]   [0.0s]
PASS n=6 r=76 d=+-2^13  -> Z[X_1..X_n] SATURATED in Z[S_n]   [0.3s]
PASS n=7 r=232 d=+-2^60*5^6  -> Z[X_1..X_n] SATURATED in Z[S_n]   [9.7s]
PASS n=8 r=764 d=+-2^281*3^4*5^24  -> Z[X_1..X_8] SATURATED in Z[S_8]   [22.4s]
--- negative controls (each must be REJECTED) ---
PASS NC1 dropped one monomial from basis (n=6) -> rejected: r=75 != #involutions 76
PASS NC2 replace X_6 by 2*X_6 (n=6; cert d removed, genuine mod-p test) -> rejected: NOT saturated at p=2: rank_Fp 26 < r=76
PASS NC3 perturbed last monomial word (n=6) -> rejected: d=0: G not independent on S
PASS NC4 claim only p=2 divides d (n=7; d also has 5) -> rejected: claimed prime set [2] != true [2, 5]
PASS NC5 perturbed coefficient: X_3=(13)+3(23) (n=5) -> rejected: exact closure rank 42 != 26
PASS NC6 Coxeter generators s_k instead of X_k (n=6) -> rejected: exact closure rank 96 != 76
PASS NC7 wrong claimed determinant (n=6) -> rejected: d mismatch -8192 vs cert -24576
PASS NC8 sub-baseline algebra Z[X_1..X_4,3X_5] (n=5; cert d removed, genuine mod-p test) -> rejected: NOT saturated at p=3: rank_Fp 10 < r=26
PASS NC9 n=8 corrupted mod-3 minor (duplicated column) -> rejected: cert size
PASS NC10 n=8 missing rank certificate for p=5 | d -> rejected: no rank certificate for prime 5 | d
elapsed 48.3s
VERIFY: ALL CHECKS PASSED
```

`time.log`: Elapsed (wall clock) time (h:mm:ss or m:ss): 0:48.63; Maximum resident set size (kbytes): 856096.

**How to read the negative-control lines:** "PASS NCx ... rejected" means the corrupted input was correctly rejected.
- NC2 and NC8 are genuine non-saturated subalgebras: $\mathbb Z[X_1..X_5,2X_6]$ and $\mathbb Z[X_1..X_4,3X_5]$. They are rejected by the mod-$p$ rank test itself, with the certificate determinant removed.
- NC9 is weaker: it is caught by a certificate-format check (duplicate column), not by a singular minor mod 3.

## Artifacts (directory `/home/ubuntu/fable-daemon/runs/stanley_snf_3corner_intermed/round_2/`)
- **Proof:** `THEOREM_GT_SAT.md`.
- **Verifier:** `verify_win.py`, with output in `verify_win.log` and `time.log`.
- **Certificates:** `gt_cert_n{3..8}.json` (monomial words, pivot columns S, d) and `gt_n8_p{2,3,5}.json` (n=8 per-prime minors).
- **Search scripts:**
  - `gt_sat8b.py` is the final method. Its n=8 log is `gt_n8.log` (9:03 wall, 0.8 GB).
  - `gt_n8_mincert.py` produces the per-prime minors.
  - `gt_sat2.py` and `gt_sat8.py` are earlier variants.
  - `gt_sat.py` is an abandoned naive unit-pivot attempt; it does not prove anything.
- **Total size:** under 1 MB.

## Assessment and caveats
- This settles Target 3 as posed ("test saturation at n=6,7 … compute the exact index"): the index is 1 for n=6,7, and also for n=8, unconditionally.
- It is a finite computation per $n$, not an all-$n$ theorem. Grinberg's question for general $n$ remains open.
- For $n=7,8$ the upper bound $\dim_\mathbb Q A_n\le r_n$ cites the standard Okounkov–Vershik/Jucys theorem rather than an exact closure computation. For $n\le6$ it is checked exactly.
- $n=9$ is infeasible under the 4 GiB memory cap with this dense method.

STATUS: CANDIDATE_WIN
