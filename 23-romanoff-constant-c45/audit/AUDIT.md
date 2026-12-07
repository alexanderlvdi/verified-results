# AUDIT — tao_45a_romanoff_ub round 8 (cert_r8.json, claim: upper density < 0.48935468)

(in progress; updated incrementally)

## 0. Verifier provenance
`audit_verify.py` was written from scratch this round. It shares no code with `../verify_win.py` or with earlier auditors' scripts.
`brute_groups.py` checks the orbit-group laws against definition-level enumeration on 6 small groups (including 3- and 4-prime groups with cycles in the compatibility graph). All 6 matched exactly.
`brute_clusters.py` checks the exact cluster/coupled DP laws against full enumeration of every prime's residue choice on 5 instances. All 5 matched exactly.

## 1. Calibration on the published record
- I built a cert containing only the 35 base primes and the 25 [S2026b] cluster primes (`ctrl/s2026b.json`).
- My engine gives S ≤ 0.4894393419910. The published exact value is 0.48943934150033801…; the gap of 4.9e-10 is exactly my 1e-9 relative inflation.
- So the histogram, the K constant, the cluster DP and the final min-sum are sharp and reproduce the table record.

## 2. Main reproduction (`run_main.txt`)
Certificate `../cert_r8.json`, sha256 `23a0494df7889f1dc5489b0f7811761959503c18a2ea07d10503ccc79d4bad26` (re-hashed). Compared with cert_r7, the only differences are frac_units (4807 → 15553, a superset), claimed_bound and frac_delta.

Command: `timeout 180 nice -n 10 python3 -u audit_verify.py ../cert_r8.json` (defaults: frac grid 3e-6, cluster grid 2e-5, inflation 1e-9).

    structure OK: 21270 primes; base 35, moduli 1230, pure 1052, coupled 2583, frac 15553, groups 999
    histogram OK: 1500763 bins (incl. aggregate at its mean nu0), sha/mass/moment1/moment2 exact
    frac units done: 53349 atoms; orbit groups done (exact laws, mass/mean checked): 104306 atoms
    clusters done: 80909 atoms, mass 0.9999999999999973
    S <= 0.4893546575560
    ACCEPT: S <= 0.4893546575560 < claim 0.48935468   (74 s wall, 0.59 GB)

- **Independent result: S ≤ 0.4893546576.** That is 2.24e-8 below the claim 0.48935468, about 45× my total inflation (≈4.9e-10). It is also below the solver's own 0.4893546741.
- **What I checked independently:**
  - Every order, via sympy `n_order`.
  - Primality, no duplicates, T0 = lcm of base orders, and that the moduli are pairwise coprime and coprime to T0.
  - Every coupled prime has ord = d·l with gcd(d, l) = 1 and d > 1. Every frac unit has d = ord > 1.
  - Histogram sha256 against the published value, plus exact mass M0, first moment T0·Π(q−1) and second moment.
  - Exact Fraction laws for every cluster and every orbit group, with exact mass = 1 and mean = Π(1 − 1/q) checks.
- **Evaluation method.** I run a dense log-grid convolution in which every bucket is merged to its exact conditional mean (a Jensen merge, so it only raises S). Atoms below log(0.5/a_max) sit in the linear region, so merging them loses nothing.
- **Frac-phase tail merge.** Frac-phase atoms more than 0.03 below the mean log were merged into one slot, a valid merge holding 1.4e-4 of the mass.
- **Rounding.** A 1e-9 relative inflation is applied, and lost float mass (≤3e-15) is charged at 1/2.
- **Aggregate.** The histogram aggregate (ν0 > cut) is Jensen-merged to its mean ν0. This is valid by concavity in ν0, and the result is unchanged versus charging it 1/2.
- **The lemma behind the new primes, re-derived.** For prime q with d = ord_q 2 > 1, a mod q gives no constraint with probability 1 − d/q. Otherwise s = log_2 a mod d is uniform, and ν/T = E_r G(r)[r ≢ s mod d]. Averaging over s inside the concave min gives the factor (1 − 1/d) times E_r G. Neither d | T nor any coprimality is needed, so the mass admission of mined primes is sound.
- **A debugging note, kept for honesty.** My first full run gave 0.48935953, which is above the claim. That came from my own over-aggressive tail merge applied to the orbit groups, whose log-spread is about 0.4: a valid but lossy merge. After restricting the tail merge to frac units, the clusters+coupled-only value converged in the grid (hc 8e-5 / 2e-5 / 5e-6 → 0.48942287 / 0.48942285 / 0.48942285). My group laws are identical to the solver's tables on 60 groups (that diagnostic imported the solver module in a separate throwaway process; my verifier itself imports none of it).

## 3. Planted negative controls (`audit_controls.py`, `controls.txt`): 15 of 15 rejected, 28.8 s
| # | corruption | result |
|---|---|---|
| N1 | last mined frac unit 410747, order +1 | REJECTED (ord mismatch) |
| N2 | composite 39567 as a frac unit | REJECTED (not prime) |
| N3 | frac unit duplicating cluster prime 263 | REJECTED (duplicate) |
| N4 | 1000003 (ord 1000002) in pure cluster 131 | REJECTED (order) |
| N5 | coupled 191 with d = 10 (true value 5) | REJECTED |
| N6 | coupled modulus 17 \| T0 (fresh prime 7243, ord 426·17) | REJECTED (not coprime to T0) |
| N7 | T0 × 2 | REJECTED (lcm mismatch) |
| N8 | composite 91 in an orbit group | REJECTED (not prime) |
| N9 | frac unit listed twice | REJECTED (duplicate) |
| N10 | histogram count +1, published sha kept | REJECTED (sha) |
| N11 | histogram count +1, sha updated | REJECTED (mass ≠ M0) |
| N12 | one class moved to the next ν0 bin, sha updated | REJECTED (1st moment) |
| N13 | spread with mass and 1st moment kept, sha updated | REJECTED (2nd moment) |
| N14 | 60-prime [S2026b] set claiming 0.48935468 | REJECTED (S = 0.48943934 > claim) |
| N15 | 60-prime set claiming 0.48943934, just under the published exact S | REJECTED (bound-comparison sharpness) |

Total verification wall time is 74 s (main) + 29 s (controls) ≈ 103 s, which is under 120 s.

## 4. Priority
- **Live table.** I re-fetched raw `teorth/optimizationproblems/constants/45a.md` (`live_45a.md`); it is byte-identical to `../sota_45a.md`.
  - The best published upper bound is **0.489439341500339\* [S2026b]** (exact S = 0.48943934150033801…), a 60-prime finite obstruction certificate.
- **Open PRs.** The only 45a PR is **#579, "45a: upper bound 0.489355\* [LaV2026]"**. It is this project's own earlier submission, not a competitor.
- **WebSearch** found nothing below the table. The peer-reviewed literature bounds are weaker: 0.490341 (CDL2024, arXiv:2402.06644) and 0.49095 (HR2006).
- **Against the published world record:** the claim < 0.48935468 beats 0.489439341500339 by 8.47e-5. This is a table-record improvement that is computer-certified and unrefereed.
- **Against the local baseline:** the promoted round-7 bound is 0.48935474. The gain here is only about 6e-8; my S improves on my own run of the round-7 primes by about 4e-8 at comparable grids. That gain is genuine and comes from extra primes, but it is small.

## 5. Caveats
- **Histogram.** It was not regenerated. It is trusted through the published sha256 plus exact mass and first and second moments, the same trust basis as the record.
- **Floating point.** The evaluation is float64 with a 1e-9 relative inflation, not exact arithmetic. The margin (2.2e-8) is about 45× the inflation.
- **Lemma.** The frac-unit lemma was re-derived above and is elementary (Jensen over the uniform discrete log of a mod q).

## Conclusion
- My verifier was written from scratch and is calibrated to reproduce the published [S2026b] value to 5e-10.
- It independently gives S ≤ 0.4893546576 < 0.48935468 for cert_r8, with all structure and histogram checks exact and all 15 planted corruptions rejected.

AUDIT_VERDICT: PROMOTE
