# AUDIT — tao_82a_zhang_zagier, round 1 (upper bound on C_82a)

Claim under audit: `../certificate.json` (Doche limit-point construction: 5 Son2026b degree-112 denominators with re-optimised multiplicities, plus 21 numerators — 19 from Son2026b and 2 from Pat26f) gives C_82a ≤ 0.2518728823720683 < 0.2518731 (the printed record, [Son2026b]).

## 1. Definition used (taken from Son2026b MANUSCRIPT §2.2 and Doche [Doc01b], not from the solver's code)
B = Σ_j m_j log M(R_j∘T)/D + (1/π)∫_0^π max(0, g(t)) dt, where
g(t) = [Σ_i (q_i/q_den) log|S_i(w)| − Σ_j m_j log|R_j(w)|]/D, w = T(e^{it}), T(z) = z(1−z).
The bound requires these hypotheses:
- (H1) every R_j is monic and every m_j is a positive integer;
- (H2) deg A < D;
- (H3) gcd(S_i, R_j) = 1.

## 2. Independent reproduction (`audit_verify.py`, written from scratch; imports nothing from the solver)
- **H1, H2, H3:** all PASS.
  - The D field equals Σ m_j·112 = 1000000064, checked exactly.
  - deg A/D = 0.91296118, computed exactly with `Fraction`.
  - Coprimality is decided by gcd modulo 61-bit primes. This is a different method from the solver's gcd over Z.
- **Mahler part:** 0.2518665528532396.
  - Method: Arb `acb_poly.roots` of each R_j in the w-plane, refined to 2^-300, then lifted by z = (1 ± √(1−4β))/2. The solver instead takes roots of R(z − z²) directly.
  - The solver reports 0.2518665528532374. The two agree to about 2e-15.
- **Integral:** upper bound 6.2650009958e-06.
  - Method: adaptive dyadic panels with a second-order Taylor enclosure. |g''| is bounded using |w'| ≤ 3, |w''| ≤ 5 and a lower bound on the distance to each root.
  - A first-order fallback handles panels that contain numerator roots on the curve (e.g. w = 1 at t = π/3).
  - Float and root-approximation errors are covered by explicit slack terms.
  - Runtime: 182k panel evaluations, about 21 s.
- **Sanity checks on the integral:**
  - At 5 test points, g matches a direct 200-digit mpmath polynomial evaluation to about 1e-15.
  - A 2^22-point midpoint sum gives 6.2649969e-06, just below my upper bound, as it should be.
- **Result: B_ub = 0.25187281785423538.**
  - This is below 0.2518731, the printed record (margin 2.82e-7).
  - It is also below 0.25187302438384557, Son2026b's own certified value (margin 2.07e-7).
- **Note on the solver's numbers:** the solver's B_ub of 0.2518728824 is a looser but still valid upper bound. Its integral figure is 6.3295e-6, against a true value of about 6.2650e-6. Its "float cross-check agreeing to 4e-13" is not an independent check, because it is another upper bound computed with the same first-order panel scheme. This does not affect the claim.
- **Limit on rigor:** my integral uses IEEE float64 with explicit slack (relative 1e-11 on the summed terms, plus root-radius and rounding terms). It is not full ball arithmetic. The margin of 2e-7 is about 4 orders of magnitude larger than any plausible float error.

## 3. Planted negative controls (`audit_controls.py`): 8 of 8 rejected, 66 s in total
| # | Planted corruption | Outcome |
|---|---|---|
| C1 | R2 made non-monic (leading coeff 2) | REJECTED (H1) |
| C2 | Q1 exponent ×6 | REJECTED (H2: deg A ≥ D) |
| C3 | A numerator replaced by w·R1 | REJECTED (H3: gcd nontrivial) |
| C4 | D field off by one | REJECTED (D mismatch) |
| C5 | One middle coefficient of R1 changed by +1 | REJECTED (Mahler part 0.26048 ≥ target) |
| C6 | Q1 exponent ×1.02; hypotheses still hold | REJECTED (bound 0.2518814 > target) |
| C7 | The true certificate against target 0.2518728, just below its real B | REJECTED (B = 0.25187281785 > 0.2518728). This shows the check is sharp. |
| C8 | Both Pat26f numerators dropped, target = Son2026b's value | REJECTED (B = 0.2519828) |

## 4. Provenance
Checked byte-for-byte against the downloaded packets:
- All 5 denominators and 19 of the numerators are identical to Son2026b `upper_certificate_zz_lll.json`.
- `pat_N82r10_1bbacf8ab38a` and `pat_n11_10_6` are present in the Pat26f v6 certificate.

There are no new polynomials. The gain comes from recombining published factors and re-optimising the LP. Credit must go to Son2026b and Pat26f, as the VERDICT already states.

## 5. Priority / literature
- **Live table:** the teorth/optimizationproblems `constants/82a.md` page, re-fetched now, is identical to the saved copy. The best upper bound in its table is **0.2518731\*** [Son2026b], which is asterisked as pending third-party replay.
- **Open PRs:** none touches 82a.
- **Peer-reviewed literature:** the best published (refereed) upper bound is Doche [Doc01b] at 0.25444. arXiv:2201.11174 quotes it as 0.25443678.
- **Recent survey:** Burgos Gil–Menares–Qu–Sombra (arXiv:2601.18978, Jan 2026) state that the value is still open.
- **Searches:** WebSearch found no published value below 0.2518731.
- **Conclusion:**
  - The candidate beats the community-table record (0.2518731\*, itself unrefereed) by 2.8e-7. With conservative rounding it would print as 0.2518729.
  - It beats the refereed literature record (0.25444) by about 2.6e-3. Most of that gap is due to Son2026b and the earlier table entries, not to this round.
  - The improvement over the prior record is small (about 2e-7) and is a recombination of published factors.

AUDIT_VERDICT: PROMOTE
