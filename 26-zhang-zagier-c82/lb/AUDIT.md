# AUDIT — tao_82a_zhang_zagier round 3 (lower bound claim C_82a >= 390363/1562500)

Status: complete.

## 0. Claim under audit
- Certificate `../certificate.json` (SHA-256 810aa433...b6e3, the same bytes as candidate_lb3.json). K=1600, 5 polynomials, denom 1e16, target 0.24983232.
- Live SOTA (teorth 82a table, saved copy `../82a_live.md`): 0.24983225* = 999329/4000000 [Son2026a].

## 1. Independent re-derivation of the statement being checked
I derived the bound myself and did not take it from the solver; the derivation is in the docstring of `audit_verify.py`.
- Resultant argument: for each j, Res(P, Q_j(z−z²)) is a nonzero integer.
- Discriminant argument: |Disc(P)| ≥ 1.
- Fuglede: I(μ − ν/(2L)) ≤ 0 for a signed measure of total mass 0. The ε-smoothing error of μ goes to 0 as the degree d goes to infinity, and this is enough for the essential minimum (by Northcott, d → ∞).
- Together these give: (1/d)ΣF(α_i) ≤ h(α)+h(1−α) + (2/d)log|a|·(B−1), where F = G − U_ν + I(ν)/(4L) and B = L + Σc_j deg Q_j.
- Superharmonicity of F off T∪(1−T), plus the symmetries z→1−z and conjugation, reduce inf_C F to t∈[0,π] on |z|=1.
- My E = I(ν)/(4L) = (−2Σa_k²/k + 2J)/(4L) agrees with the solver's E.
- I checked the potential formula U_T(x) = −Re p(x) (|x|≤1), L log|x| − Re p(1/x) (|x|≥1) against direct quadrature of ∫log|x−e^{is}|dν_T at 4 off-circle points. The difference was below 1e-11.

## 2. Reproduction (own verifier `audit_verify.py`, log in `main_run.log`, 24 s)
- Exact checks: B = 510205763744129/10^15 = 0.5102057637 < 1; all c_j > 0; L > 0; target 390363/1562500 > 999329/4000000. Each R_j is squarefree (exact gcd over Q).
- Energy: Gauss–Legendre on [0,π/3] and [π/3,π] with n = 3000, 4500 and 6000 gives a spread of 5e-16. E = 6.9681029e-07, inside the solver's claimed interval [6.968080e-07, 6.968126e-07].
- Grid: N = 3·2^19 = 1,572,864 panels (h = 2.0e-6), a finer grid than the solver's.
  - Sampled min F = 0.2498323246368 at t = 0.530699429, which matches the solver's 0.2498323253 float minimum to about 1e-9.
  - FFT and Horner values agree to 1.1e-16. A 40-digit mpmath evaluation at the argmin agrees to 2.2e-15.
- Panel bound: on each panel, F ≥ min of the endpoints − M2·h²/8. For M2 I used analytic curvature bounds: 2Σk|a_k| on piece 1; Σk|a_k| + Σ(k−1)|a_k| + 3Σ|a_k| + (1−L) on piece 2; and, for the log terms, c_j·deg·max|ρ|/dist² over the roots of R_j. A Lipschitz/first-order fallback covers panels near singularities. All panels were certified in pass 1.
- **Result: inf F ≥ 0.2498323238161 (after subtracting 1e-11 float slack) > target 0.24983232. Margin 3.8e-9. PASS.**
- Caveat: this is IEEE double arithmetic with a 1e-11 slack, justified by the mpmath and FFT cross-checks. It is not ball arithmetic. The margin is about 400× the slack.
- Extra check on E: a midpoint-trapezoid rule over the full circle (M=2^16) gives J = 0.00135885134998219 and E = 6.96810290e-07. This agrees with the Gauss–Legendre value to 2e-15.
- Without the energy term, F would bottom out near 0.2498316, below the target, so the claim depends on E. I re-derived E's formula and sign independently (Section 1), and the potential formula was checked numerically.

## 3. Planted negative controls (`controls/`, each runs in ~25 s, 4 in parallel)
| control | result |
|---|---|
| a_5 += 1e-6 (one Fourier moment) | exit=1: sampled F(1.8222) = 0.2498322252 < target |
| target raised to 0.2498323247, just above the true min | exit=1: sampled F(0.5307) = 0.2498323246368 < target |
| off-by-one: a_k moved to index k+1 | exit=1: sampled F(0.7862) = 0.21816 < target |
| Q5 coefficient [4] += 1 | exit=1: sampled F(0.5350) = 0.24696 < target |
| weight c_1 += 0.5, making B > 1 | exit=1: budget B = 1.0102 ≥ 1 |
| weight c_4 × 1.01 | exit=1: sampled F(π) = 0.24965 < target |

All 6 corrupted certificates are REJECTED (summary in `controls/summary.txt`). The "target 0.2498323247" control shows the verifier resolves differences of about 1e-10. Note: my first batch log read exit=0 because of a shell bug (`$?` was read after a `$(...)` substitution had reset it). The logs already said AUDIT FAIL, and the re-run that captured `rc` correctly shows exit=1 for all six.

## 4. Literature and priority
- Live teorth table `constants/82a.md`, re-fetched during this audit. The best lower bound is **0.24983225\* = 999329/4000000 [Son2026a]** (Zenodo 10.5281/zenodo.24638084, asterisked/unrefereed). Earlier entries: 0.2498304* [K2026], 0.24874 [F18], 0.24824 [Doc01a], 0.2406 [Zag93].
- Of the 14 open PRs on teorth/optimizationproblems, none touches 82a (I matched titles on "82"/"agier"; the hits were #573 for 9a and #531 for 71a).
- WebSearch: arXiv 2601.18978 [BMQS] and 2201.11174 give no numeric lower bound above the table's. BMQS's HTML only contains 0.748622/0.748629 (Faltings height) and refers to the older Smyth-type bounds. I found no published or posted value ≥ 0.24983232.
- **Conclusion:** the certified 390363/1562500 = 0.24983232 beats the published or posted world record 0.24983225 [Son2026a] by 7.0e-8, not only a local baseline. The gain is tiny. By the solver's own admission, about 3.2e-8 of it was slack in Son's choice of rounded target, and the rest comes from re-optimising Son's own measure (same K, same 5 polynomials). The record being beaten is itself unrefereed (*).

## 5. Caveats
- The rigour is double-precision arithmetic plus a 1e-11 slack, cross-checked by mpmath and FFT. It is not interval/ball arithmetic. The certified margin is 3.8e-9 (≈380× the slack). An Arb replay would be needed for a table-grade (*) entry.
- The analytic bridge (Fuglede smoothing, superharmonic reduction) was re-derived by me in sketch form, not written out as a full proof. It matches the framework that the record holder used.

## Verdict
I independently reproduced inf F ≥ 0.2498323238 > 0.24983232 > 0.24983225 (the live record). The budget B < 1 is exact. All 6 planted corruptions were rejected. I found no competing record.

AUDIT_VERDICT: PROMOTE
