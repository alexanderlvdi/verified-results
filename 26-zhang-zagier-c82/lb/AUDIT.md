# AUDIT — tao_82a_zhang_zagier round 4 (claim C_82a >= 249832329/10^9 = 0.249832329)

Status: complete. Certificate `../certificate.json`, SHA-256 2445813cacfeff4d2489b6fd1b1b96c6f060a4a646fcc64c7441db6ad088e4d3 (matches VERDICT.md). K=2000, 5 polynomials, denom 1e16.

## 1. What is checked
`audit_verify.py` was written from scratch by me. It does not import or copy `../verify_win.py` or `../work`. It checks the Smyth/Fuglede energy statement written in its docstring:

F(e^{it}) = log+|1-z| + Re p(z) - U_T(1-z) - Σ c_j log|Q_j(z-z²)| + E

where E = (-2Σa_k²/k + 2J)/(4L). If B = L + Σ c_j deg Q_j < 1, every Q_j is primitive, and inf over [0,π] of F ≥ target, then C82 ≥ target.

I did not re-derive the analytic bridge here. The round-3 audit re-derived it in sketch form.

## 2. Reproduction (`main_run.log`, 13 s wall)
- **Exact checks.** The 5 Q_j are primitive and every weight is > 0. B = 0.5102057637441273 < 1, computed exactly with Fraction. The target 0.249832329 is > SOTA 0.24983225.
- **Energy.** E = 6.96810208e-07, by composite Gauss–Legendre (48 panels × n = 80/120/160, split at the kink at π/3). The spread across the three rules is 1e-18. A first run using a single GL rule with n = 7000 gave 6.96810207e-07. Both values sit inside the solver's interval [6.968073e-07, 6.968131e-07].
- **On-circle roots.** I found that R1, R2 and R4 have roots exactly on |z|=1, at t = 0, π/5, π/3 and 3π/5. These are +∞ singularities of F. Panels within 1e-4 of them are bounded by splitting F = smooth rest + (−c log|z−ρ|), with the singular part bounded below by −c log(max endpoint chord).
- **Grid and floor.** The grid has N = 786432 panels, h = 4.0e-6. The sampled min F is 0.2498323299020 at t = 0.484014881. That is the same point as the solver's worst panel, and their sampled value 0.249832329903 agrees.
- **Panel bound.** Each panel uses F ≥ min(endpoints) − M2·h²/8 − float allowance, with an analytic per-panel |F''| bound. All 786432 panels were certified in pass 1.
- **Result: certified inf F ≥ 0.249832329179 > target 0.249832329, a margin of 1.8e-10.** The solver claimed a floor of 0.2498323299, which is consistent; my M2 bound is cruder, so my floor is lower.
- **Cross-check.** A 50-digit mpmath evaluation at the argmin matches the double-precision value to 2.8e-16.
- **Caveat on rigour.** This is double precision with an a-priori allowance of 2.6e-12 per point (10·K·u·Σ|coef|). It is not ball arithmetic. The margin of 1.8e-10 is about 70× the allowance. That is thin, but well beyond the actual measured float error (~1e-16).

## 3. Negative controls (`controls/`, 8 corrupted certificates, 25 s in total)
| control | result |
|---|---|
| a_10 += 1e-5 | exit=1: sampled F(2.2022) = 0.24983115 < target |
| a_1800 −= 3e-6 (a new K>1600 mode) | exit=1: sampled F(0.5307) = 0.2498323287 < target |
| new modes a_1601..a_2000 zeroed | exit=1: F(0.5307) = 0.2498323247 < target, so the new modes are needed |
| target raised by 1e-9 (0.249832330) | exit=1: F(0.4840) = 0.2498323299 < target |
| off-by-one shift of a_k | exit=1: F = 0.21816 < target |
| Q4 coefficient +1 | exit=1: F = 0.23681 < target |
| a_0 += 0.5 (B ≥ 1) | exit=1: budget 1.0102 ≥ 1 |
| Q5 multiplied by 2 (non-primitive) | exit=1: content 2 |

All 8 were rejected. The target+1e-9 control shows the verifier resolves the claim to about 1e-9.

## 4. Priority
- **Live table.** I re-fetched teorth `constants/82a.md` on 2026-12-07. The best lower bound is **0.24983225\* = 999329/4000000 [Son2026a]** (Zenodo 10.5281/zenodo.24638084, asterisked).
- **Open PRs.** The only open PR on 82a is #582, "lower bound 390363/1562500 = 0.24983232*". That is this track's own round-3 claim, still unmerged.
- **Literature.** WebSearch found arXiv 2601.18978 (BMQS) and 2201.11174, with no larger lower bound. I found no published or posted value ≥ 0.249832329.
- **Conclusion.** 0.249832329 beats the published/posted world record 0.24983225 by 7.9e-8, not only a local baseline. Over the track's own pending round-3 value (0.24983232) the gain is 9e-9, which is cosmetic. The record being beaten is itself unrefereed (*).

## Verdict
- I reproduced the claim independently: inf F ≥ 0.249832329179 > 0.249832329 > 0.24983225.
- The budget check is exact.
- All 8 planted corruptions were rejected, including zeroing the new modes.
- I found no competing record.
- Caveats: the margin is thin (1.8e-10), the arithmetic is not interval arithmetic, and I did not re-derive the analytic bridge in this round.

AUDIT_VERDICT: PROMOTE
