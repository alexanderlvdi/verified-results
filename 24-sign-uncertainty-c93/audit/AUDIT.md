# AUDIT — tao_93a_sign_uncertainty, round 7 (upper bound C_93a = A_+(1)^2)

**Claim under audit:** C_93a <= U = 60697561264267627/2e17 = 0.303487806321338135. This would beat the BCK2026 record 0.303490059061597222 by 2.2527e-6.

**Approach:** I wrote my own verifier, `audit_verify.py`, from the mathematical definition. It shares no code with the solver's `verify_win.py`. The planted negative controls are in `audit_controls.py`. Every run used `timeout 180 nice -n 10` with at most 4 workers.

## Mathematical reduction (checked)
- The witness is F(x) = Q(2πx²) e^{-πx²}, with Q(t) = Σ_n W_n L_n^{(-1/2)}(t).
  - W_{2k} = c_k (BCK, 8193 coefficients) + g_k (56 dyadic corrections).
  - All odd W_n are 0.
- L_n^{(-1/2)}(2πx²)e^{-πx²} is proportional to H_{2n}(√(2π)x)e^{-πx²}, which has Fourier eigenvalue (-1)^n. Even n gives F̂ = F.
- Therefore Q(0) < 0 together with Q >= 0 on [t1, ∞) gives A(F)A(F̂) <= t1/(2π) <= U.

## Reproduced independently
Log: `main_run.txt`, 42.2 s wall. RESULT: VALID.

- **S1 — witness file and cutoff.**
  - The BCK file SHA-256 is ae71adf6…13a8.
  - I re-downloaded `BCK-degree-16384.json` from upstream Hallllllll/bck-sign-uncertainty-1d-lean4 at tag v1.0.0. Its hash is identical.
  - tc equals BCK's Lean cutoff 1906884279970892581/1e18, and tc <= T0 = 440.
  - Convention check (`conv.txt`): BCK's P alone changes sign at tc. P(tc - 1e-6) = -5.22384e-5 and P(tc + 1e-6) = +5.22360e-5. So the file uses the same Laguerre convention as the Lean theorem.
- **S2 — self-Fourier structure.** Only even Laguerre modes appear, and the g_k are dyadic.
- **S3 — Q(0) < 0.** Q(0) = -4.809462e-08, computed in exact rationals using L_n(0) = C(2n,n)/4^n.
- **S4 — Q(t1) > 0.** Q(t1) = 5.2267576e-12 ± 3.5e-20, from a 24000-bit Arb three-term recurrence.
  - This path is independent of the monomial path used in S7.
  - At 3000 bits the recurrence ball blows up, so high precision is genuinely needed here.
- **S5 — the bound itself.**
  - t1/(2π) < U, checked with Arb π.
  - U < BCK record, by 2.252740e-06 (exact comparison).
- **S6 — D > 0 on [440, ∞).** I computed D(440 + s) exactly over ℚ. All 111 coefficients are positive, which is sufficient.
  - Together with BCK's Lean theorem (P >= 0 on [tc, ∞)), this gives F >= 0 on [440, ∞).
- **S7 — Q > 0 on [t1, 440], rigorous.** My own method:
  - **Exact monomial conversion.** I used the identity a_m = (-1)^m/γ_m · Σ_n v_n C(n,m), where v_n = W_n C(2n,n)/4^n. This is computed as an exact integer Taylor shift V(1+y), then enclosed in Arb at 8446 bits.
  - **Cover.** 35 contiguous rational intervals.
  - **Per-interval bound.** On each interval, a rigorous truncation tail Σ_{i>M}|a_i|hi^i, an Arb compose to the interval centre, and a rigorous Taylor tail.
  - **Cells.** 3659 adaptive cells, each re-expanded at the cell centre, using a |u| <= h remainder bound or a monotonicity test.
  - **Result:** no failures. PASS.
- **Unplanted real negative.** The solver's earlier coarse-grid candidate `cert_T440.json` is rejected by my S7 on [44, 50] (`t440_run.txt`).
  - Independent recurrence evaluation (`t440_points.txt`) gives Q(47.2586) = -26643.9 ± 0.011 and Q(48.21875) = -15119.2 ± 0.04. The dip is genuine.
  - This matches the solver's own account of why that candidate was rejected.

## Negative controls
Log: `controls.txt`, 66 s. All 10 behaved as expected.

| Control | Defect | Outcome |
|---|---|---|
| NC1 | g_0 += 2^-10, so Q(0) = +9.77e-4 | REJECTED (S3) |
| NC2 | t1 lowered by 1e-9, so Q(t1') = -5.226e-8 | REJECTED (S4) |
| NC3 | T0 lowered to 3; D(3) < 0 and 57 shifted coefficients are nonpositive | REJECTED (S6) |
| NC4 | U under-rounded by 1e-17 | REJECTED (S5) |
| NC5 | U set equal to the BCK record | REJECTED (S5) |
| NC6 | tampered BCK file copy (c_100 numerator + 1) | REJECTED (SHA pin) |
| NC7 | odd mode W_3 planted | REJECTED (S2) |
| ZC0 | sanity: unmodified Q on [3, 8] | ACCEPTED (correct) |
| ZC1 | planted interior dip Q - ε on [3, 8] (see below) | REJECTED (S7 zone check only) |
| ZC2 | zone started 1e-9 below t1 | REJECTED (S7) |

ZC1 details:
- ε = 1.5 × the local minimum.
- (Q - ε)(3.275) = -2.618e-6 ± 1e-14, rigorously negative.
- Both endpoints stay positive.

Note on control construction: on its first attempt, NC6 tampered only the parsed coefficients, so the file hash never changed. The ZC1 design step also used a float evaluation that returned garbage. Both were control-construction mistakes, not verifier failures. I fixed them, and the final run is the one reported above. A far-zone dip control ([300, 340]) was skipped because Q has no interior local minimum there.

## Priority / literature
- **Live Tao table.** I re-fetched constants/93a.md from github teorth/optimizationproblems today. The upper-bound section is identical to the solver's copy. The best upper bound is 0.303490059061597222 [BCK2026, Zenodo + Lean 4]; the earlier one is 0.30349081 [Tom2026].
- **WebSearch.** My two searches found arXiv 2003.10765, 2003.10771, 2006.00959, 2505.15994, 2606.02299 and 2611.08224. None of these, nor any other source I found, gives a 1D upper bound below BCK.
- **Our baseline vs. the world record.**
  - U is below the published world record (BCK2026 in Tao's table) by 2.2527e-6, not merely below our round-6 value.
  - Caveat: the result is not refereed or merged upstream. It depends on BCK's Lean theorem (P >= 0 on [tc, ∞)), which is used only on [440, ∞), and on the correctness of python-flint/Arb.

## Caveats
- Wall time was 42 s for the main run plus 66 s for the controls, about 108 s in total.
- The supplementary T440 check and its point evaluations took a further ~35 s.

AUDIT_VERDICT: PROMOTE
