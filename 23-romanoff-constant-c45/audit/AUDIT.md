# AUDIT — tao_45a_romanoff_ub round 4 (cert_r4b.json)
Status: complete.

## 1. Independent reproduction (audit_verify.py, own code; uses sympy for primality/orders only)
- Structural checks pass:
  - 6656 distinct odd primes.
  - Base lcm of orders = T0 = 12252240.
  - 1230 cluster moduli, each coprime to T0 and pairwise coprime.
  - Every pure / coupled / fractional order is recomputed with sympy.n_order. Coupled primes have gcd(d, l) = 1 and d > 1.
- Histogram checks pass. The sha256 equals the published [S2026b] sha `faeb3840…c046`. Mass = M0. The 1st and 2nd moments were recomputed from the residue conditions by divisor/totient enumeration.
- Brute-force toy checks of the whole Jensen chain pass in exact rationals (4 toys). They cover orders not dividing T0, coupled primes and fractional units. For every C, Σ_a min(C, ν(a)/T) over all a mod M (computed directly from the definition gcd(a−2^r, M) = 1) is ≤ the product model.
- Evaluation method, different from the solver's:
  - Z = product of 5307 independent factors (804+426 cluster distributions from my own DP, plus 4077 fractional two-point units). Each cluster mean is checked to equal ∏(1−1/q).
  - Atoms are merged into log-buckets of width h = 1e-4 by their conditional mean. This is a Jensen step, an upper bound because min is concave.
  - The final sum over all 1.5M base bins is exact per bin, using sorted prefix sums. The aggregate line is charged 1/2.
  - λ = float(log 2) < log 2. Inflation factor (1+1e-8) for float error.
- **Result: S ≤ 0.489355033546** (35 s, 0.68 GB). This is below the claimed 0.48935506 and below the SOTA 0.489439341500339 (margin 8.43e-5).

### Mathematical re-derivation of the round-4 lemma (auditor)
- **Fractional unit q of order d.** Fix every other residue. Then ν/T = Σ_r w(r)·[r ≢ s (mod d)] (with the 1/T normalisation), where s is the discrete log of a mod q. For each surviving r, the average over s of [r ≢ s mod d] is exactly 1 − 1/d, and the indicator is affine in the r-weights. Because t ↦ min(1/2, Kt) is concave, the d hitting classes can be replaced by their mean. Nothing here needs d | T0 or gcd(d, anything) = 1.
- **Coupled prime q of order d·l with gcd(d, l) = 1.** By CRT, s ↔ (s mod d, s mod l). Averaging over s mod d with s mod l fixed turns the indicator into 1 − [r ≡ s mod l]/d, which depends only on r mod l.
- **Independence.** The product factorisation needs r mod T0 and r mod l_c to be jointly uniform. That holds because the moduli are pairwise coprime, which is checked. The period T = lcm of all orders cancels.
- **Toy checks.** The lemma is confirmed numerically by my exact brute-force toys (§1), which include orders not dividing T0.

## 2. Calibration against the published record
- Ran my evaluator on the published [S2026b] 60-prime set (same base histogram, clusters of #290, no units). It gives S ≤ 0.489439346412.
- The published exact value is S = 0.4894393415003380…. The difference of 4.9e-9 is exactly my 1e-8 relative safety inflation.
- So the evaluator reproduces the live record to about 1e-11 and is not optimistic.

## 3. Planted negative controls (all must be rejected)
These come from `audit_controls.py` and `audit_controls2.py`; the log is in `controls_log.txt`. Controls 1–14 ran together in 87 s; controls 15–17 are fast structural checks.

| # | Planted corruption | Verdict | Reason given |
|---|---|---|---|
| 1 | Fractional unit 67 claimed order 33 (true order 66) | REJECTED | order mismatch |
| 2 | Composite 91 added as a fractional unit | REJECTED | not prime |
| 3 | Fractional unit duplicating base prime 3 | REJECTED | duplicate prime |
| 4 | Coupled 1097 on l=137 with d·l substituted for d, so gcd(d, l) > 1 | REJECTED | invalid d |
| 5 | Wrong T0 (T0/17) | REJECTED | T0 mismatch |
| 6 | Overclaimed bound 0.48935500 | REJECTED | S = 0.489355034 > claim |
| 7 | All 1646 coupled primes dropped, same claim | REJECTED | S = 0.489367631 |
| 8 | All 4077 fractional units dropped, same claim | REJECTED | S = 0.489425243 |
| 9 | Histogram count +1, published sha kept | REJECTED | sha mismatch |
| 10 | Histogram count +1, sha updated in cert and verifier | REJECTED | mass ≠ M0 |
| 11 | One class moved to the adjacent bin (mass preserved), sha updated | REJECTED | first moment |
| 12 | Toy model with 73 (order 9) posing as an order-3 pure prime | REJECTED | brute-force Jensen chain fails at C = 5/18 |
| 13 | Unused prime 2789 as a cluster of modulus 2788 (shares factors with T0) | REJECTED | not coprime to T0 |
| 14 | Unused prime 941 (order 940) inserted as a pure prime of cluster 131 | REJECTED | order mismatch |
| 15 | Unused prime 59999 as a cluster of modulus 29999 = 131·229 | REJECTED | moduli not coprime |
| 16 | 131071 as a modulus-17 cluster | REJECTED | duplicate prime (131071 is already in the cert) |
| 17 | 139 added to cluster 131 | REJECTED | duplicate prime (139 is already in the cert) |

- Controls 16 and 17 were caught by the duplicate check before the check they were meant to test, so controls 13–15 were rerun with unused primes and hit the intended checks.
- 17 of 17 controls were rejected; none passed.

## 4. Priority / literature
- **Live table.** Re-fetched raw `constants/45a.md` from teorth/optimizationproblems today (`live_45a.md`); it is identical to the solver's copy.
- **Best published upper bound.** **0.489439341500339\* [S2026b]**, with exact S = 0.48943934150033801424…. This is a community-table record, not a peer-reviewed paper. The best peer-reviewed or arXiv bound I found is 0.490341088858244 [CDL2024, arXiv 2402.06644]; HR2006 gives 0.490941.
- **Open PRs.** None mentions 45a or Romanoff; the only "45" hit is #573, which is about problem 9a.
- **Web search.** Found no claim below 0.489439. The 2026 arXiv items found are unrelated: 2606.30188 is about p+F_{2^k}+F_q, and 2602.14368 is about short intervals.
- **Comparison.**
  - The certified bound 0.48935506 (my own reproduction: ≤ 0.48935503355) beats the live published record 0.489439341500339 by 8.43e-5.
  - It also beats the local round-3 baseline 0.48938949.
  - This is an improvement over the published world record **table**, not merely over a local baseline.

## 5. Caveats
- **Base histogram.** The 35-prime base histogram (1.5M bins) is not regenerated. It is trusted via the published sha256 together with exact mass and first- and second-moment checks, which is the same trust basis as the live record itself.
- **Lemma review.** The round-4 Jensen extension has been re-derived above and brute-force checked on toys, but not peer reviewed.
- **Floating point.** The final evaluation uses float64. All operations act on positive quantities, the expected relative error is about 1e-11, and it is covered by a 1e-8 inflation, which is roughly 1e4 times smaller than the margin.

## Conclusion
- The certificate's structure is independently verified.
- An independent evaluator using a different merging scheme gives S ≤ 0.4893550335 < claimed 0.48935506 < SOTA 0.489439341500339.
- The evaluator reproduces the published record to within its inflation.
- All 17 planted corruptions are rejected.

AUDIT_VERDICT: PROMOTE
