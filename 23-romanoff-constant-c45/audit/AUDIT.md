# AUDIT — tao_45a_romanoff_ub round 5 (cert_r5.json, claim: upper density < 0.489355)

Auditor: independent re-implementation in `audit_verify.py` (no code shared with `verify_win.py` / `solver/`).
All runs: `timeout 180 nice -n 10`, at most 4 worker processes.

## 1. Independent verification of cert_r5.json (sha256 4fd2ea6c…7e38)
Command: `OMP_NUM_THREADS=1 timeout 180 nice -n 10 python3 -u audit_verify.py ../cert_r5.json` (31.6 s, 0.76 GB). Log: `run_main.txt`.
- **Structure.** 10524 distinct odd primes; every order recomputed with sympy `n_order`.
  - Base lcm equals T0 = 12252240.
  - The 1230 moduli (833 pure-cluster + 397 coupled-only) are each coprime to T0 and pairwise coprime.
  - Pure primes have ord = l. Coupled primes have ord = d·l with gcd(d, l) = 1 and d > 1. Fractional units have ord = d.
- **Histogram.** sha256 of the decompressed file matches the published [S2026b] value faeb3840…c046. Mass = M0 exactly. The 1st moment equals T0·∏(q−1) exactly. The 2nd moment equals T0·Σ_{g|T0} φ(T0/g)·∏_q(q−2+[d_q|g]), recomputed exactly from the residue conditions.
- **Model** (derived from scratch, see the docstring).
  - Pure cluster primes are treated exactly.
  - Coupled primes and fractional units are averaged over their free coordinate (Jensen; ν is affine in each indicator and min(1/2, ·) is concave).
  - Each cluster distribution comes from my own symmetric DP over residue weights. Every distribution has mass 1 and mean ∏(1−1/q) to within 7e-16.
- **Evaluation.**
  - The product of 8084 independent factors uses log-bucket Jensen merges of width h = 1e-4. Atoms with z below the linear-region cutoff are pooled, which is lossless.
  - There are 4 parallel group products, combined by an exact chunked outer product.
  - The per-bin sum over 1.5M bins is exact via prefix sums. The aggregate line is charged 1/2. λ is float(log 2) moved down two ulps. A relative inflation of 1e-10 is applied.
- **Result: S ≤ 0.4893549631413.** This is below the claim 0.489355 (margin 3.7e-8) and below the solver's own 0.4893549966 (my merges are less lossy).

## 2. Model sanity checks
- **Brute-force toys** (`audit_controls.py`, `controls_build.txt`).
  - I compared the exact definition Σ_a min(C, ν(a)/T)/M, computed directly from gcd(a−2^r, M) = 1, with my factor model at 29 values of C.
  - Toy 1: P = {3, 7 | pure 31 (ord 5), coupled 11 (ord 10 = 2·5), fractional 5 (ord 4)}.
  - Toy 2: P = {3 | pure 127 (ord 7), coupled 43 (ord 14), fractional 13 (ord 12)}.
  - In both toys the model is ≥ the exact value at every C (0 violations). This is the Jensen direction.
- **Planted toy.** 73 (order 9) posing as an order-3 pure prime. The model drops below the exact value at 9 values of C, so the chain catches it (REJECTED).
- **Calibration against the published record** (`ctrl/cal_s2026b.json`: [S2026b] base plus the #290 clusters, no units).
  - My evaluator gives S ≤ 0.4894393415662.
  - The published exact value is 0.48943934150033801….
  - My value is 6.6e-11 above it (inflation 4.9e-11 plus merge loss). So it reproduces the record from above and is not optimistic.

## 3. Planted negative controls (each must be REJECTED)
Structural controls are in `controls_struct.txt` (a few seconds each). Evaluation controls are in `controls_eval.txt` (10–32 s each, run on a loaded machine; load average about 8).

| # | Corruption | Result | Reason |
|---|---|---|---|
| C1 | fractional unit 67 claimed order 33 (true 66) | REJECTED | ord mismatch |
| C2 | coupled 1097 on l=137 with d=4 instead of 2 | REJECTED | ord != 4·137 |
| C3 | fractional unit duplicating base prime 3 | REJECTED | duplicate prime |
| C4 | fractional 71 (ord 35) moved to cluster modulus 35 | REJECTED | modulus not coprime to T0 |
| C5 | unused prime 1741 (ord 1740) inserted as pure order-29 prime (first attempt with 59 was caught as a duplicate, so it was re-planted) | REJECTED | ord != 29 |
| C6 | composite 91 as a fractional unit | REJECTED | not prime |
| C7 | wrong T0 (T0/17) | REJECTED | base order 68 ∤ T0 |
| C11 | one histogram count +1, sha updated in cert | REJECTED | mass != M0 |
| C12 | one class moved v→v+1 (mass kept), sha updated | REJECTED | first moment mismatch |
| C13 | tampered histogram, published sha kept | REJECTED | sha256 mismatch |
| C8 | all 2583 coupled primes dropped, same claim | REJECTED | S = 0.4893699227 > 0.489355 |
| C9 | round-4 promoted cert_r4b at the round-5 claim 0.489355 | REJECTED | S = 0.4893550280 > 0.489355 |
| C10 | overclaim 0.48935496 (just below the true S) | REJECTED | S = 0.4893549631 > claim |

- 13 of 13 planted corruptions were rejected, and the planted toy was also rejected. None passed.
- C9 shows that the evaluator separates round 4 from round 5 at the 3e-8 level.
- C10 shows the comparison is sharp to about 3e-9.

## 4. Priority / literature
- **Live table.** Raw `constants/45a.md` from teorth/optimizationproblems was re-fetched today (`live_45a.md`) and is byte-identical to `../sota_45a.md`.
  - The best upper bound is **0.489439341500339\* [S2026b]** (Salavatov, 60 primes; exact S = 0.48943934150033801…).
  - This is a community-table record with a code certificate, not a peer-reviewed paper.
- **Best peer-reviewed or arXiv upper bound found:** 0.490341088858244 [CDL2024, arXiv:2402.06644]. The older HR2006 bound is 0.490941.
- **Open PRs.** There are 14 open PRs; none mentions 45a or Romanoff. The only "45" hit is #573, which is about problem 9a.
- **WebSearch** ("Romanoff's constant upper bound 0.4894 … 2026") found no bound below 0.489439. The hits are the table itself, arXiv 2402.06644, 2602.14368 (short intervals) and 2609.38408 (gaps between Romanoff numbers); none is an upper-density improvement.
- **Comparison.**
  - The certificate proves upper density < 0.489355; my independent value is S ≤ 0.48935496314.
  - That beats the **published table record** 0.489439341500339 by 8.44e-5. This is a world-record-table improvement, not just an improvement on a local baseline.
  - Against the local round-4 promoted bound (0.48935506; my re-evaluation gives 0.4893550280), the round-5 gain is only about 6e-8.

## 5. Caveats
- **Histogram.** The 35-prime base histogram was not regenerated. It is trusted via the published sha256 plus exact mass and 1st/2nd moments, which is the same trust basis as the record itself.
- **Float64.**
  - The evaluation is float64 with a 1e-10 relative inflation, not exact rational arithmetic.
  - The lost probability mass is 1.3e-13, and the float error is O(1e-12) relative.
  - The margin to the claim is 3.7e-8, which is about 300× the inflation. The calibration run lands above the exact record by only 6.6e-11.
- **Jensen lemmas.** The averaging lemmas for coupled and fractional primes are re-derived here and checked by brute force on toys, not peer reviewed. The new round-5 "per-unit pre-merge" is a solver-side Jensen step that my verifier does not use, so my bound does not depend on it.
- **Runtime.**
  - The main verification took 31.6 s.
  - Structural controls took a few seconds each. The 4 evaluation runs took 84 s together, but sequentially on a loaded host.
  - Total wall time across all checks exceeded 120 s.

## Conclusion
- The certificate structure is valid.
- An independent re-implementation gives S ≤ 0.4893549631 < 0.489355 < SOTA 0.489439341500339.
- The evaluator reproduces the published record from above.
- All planted corruptions are rejected.

AUDIT_VERDICT: PROMOTE
