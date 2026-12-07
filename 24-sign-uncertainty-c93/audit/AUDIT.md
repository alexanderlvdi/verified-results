# AUDIT — tao_93a_sign_uncertainty, round 6

**Claim under audit:** C_93a = A_+(1)^2 <= U = 4742003607396739/15625000000000000 = 0.303488230873391296. The certificate is `../cert.json`.

**Bottom line:** I reproduced the claim independently. All 7 planted controls were rejected. The claim beats the best record I could find (BCK2026) by 1.828e-6. I found no published or Tao-table bound below it.

**Auditor tooling:**
- My verifier is `audit_verify.py`, with cross-checks in `audit_crosscheck.py`.
- It shares no code with the solver's `verify_win.py`. Every check was re-derived from the definitions.
- Every run used `timeout 180 nice -n 10`, with at most 3 worker processes.
- Logs: `main_run.txt`, `crosscheck.txt`, `controls.txt`, `dip2.txt`.

## Mathematical argument checked
- Define f(x) = Q(2πx²)e^{-πx²}, where Q = P + D = Σ_n W_n L_n^{(-1/2)}(t).
- W is supported on even n only. P is the BCK witness: 8193 coefficients on L_{2k}. D is 48 dyadic corrections on L_{2k}.
- L_{2k}^{(-1/2)}(2πx²)e^{-πx²} is proportional to H_{4k}(√(2π)x)e^{-πx²}. With the kernel e^{-2πixξ} its Fourier eigenvalue is (-i)^{4k} = 1, so f̂ = f.
- Numerical check of the self-Fourier property: for k = 1, 2, 3 at two values of ξ, f̂ = f to 12 digits.
- Therefore, if Q(0) < 0 and Q >= 0 on [t1, ∞), then C <= t1/(2π) <= U.

## Reproduced (main run: 45.7 s wall, VALID — `main_run.txt`)
1. **BCK witness file.** Its SHA-256 is ae71adf6…13a8. I downloaded `BCK-degree-16384.json` from the upstream repo at tag v1.0.0 (Hallllllll/bck-sign-uncertainty-1d-lean4) and it has the identical hash. The cutoff tc equals BCK's published 1906884279970892581/10^18.
2. **Q(0) < 0, exact rational.** I used L_n^{(-1/2)}(0) = C(2n,n)/4^n. Result: Q(0) = -4.809462e-08.
3. **U is a valid upper rounding.** I checked U >= t1/(2π) exactly, using a 50-digit rigorous lower bound for π.
4. **U beats BCK.** U < 151745029530798611/5e17 exactly, with gap 1.828188e-6.
5. **D > 0 on [300, ∞), exact rationals.** The shifted coefficients are not all positive. I therefore used my own exact Descartes/Vincent bisection on [300, 600], together with an all-positive Taylor shift at 600. Result: no root ≥ 300, and D(300) = 1.92e58.
6. **P >= 0 on [300, ∞).** This comes from BCK's Lean theorem, which proves P >= 0 for t >= t* = tc ≈ 1.9069 (README of tag v1.0.0), and tc <= 300.
   - I checked that the file's coefficients follow BCK's Laguerre convention: my P changes sign exactly at tc, with P(tc ∓ 1e-6) = ∓5.2238e-5.
   - Spot checks: P(250) > 0 and P(300) > 0.
7. **Q(t1) > 0.** An independent 21500-bit three-term-recurrence evaluation gives Q(t1) = 5.2264e-12 ± 2e-17.
8. **Q > 0 on [t1, 300], by Arb.** My own algorithm:
   - Convert from the Laguerre basis to monomials with one convolution at 7000 bits.
   - Split the range into 53 contiguous intervals. On each interval:
     - truncate the monomial polynomial to degree D, with a rigorous tail bound Σ|a_i|(m+r)^i below 2^-200;
     - shift to the interval centre with FLINT's compose;
     - bound the Taylor tail rigorously;
     - prove positivity with adaptive cells, using a 3rd-order Taylor model or a monotonicity test.
   - All 53 intervals passed. Coverage of [t1, 300] is contiguous.
   - The conversion matches the independent recurrence at t = 10 and t = 40; the balls overlap.

## Negative controls (all REJECTED; 74 s + 10 s — `controls.txt`, `dip2.txt`)
| Control | Planted defect | Rejected by |
|---|---|---|
| g0_up | g_0 increased by 2^-10, so Q(0) = +9.77e-4 | exact F(0) check |
| t1_low | t1 lowered by 1e-9, so Q(t1') = -5.23e-8 | point check |
| U_low | U under-rounded below t1/(2π) | rigorous π check |
| g_lead_neg | leading correction mode negated | D-tail check (D(300) < 0) |
| bck_tamper | one BCK coefficient numerator changed by +1 | SHA pin |
| dip, dyadic ε = 6.47e-6 | Q - ε on [3.6125, 3.8625]. Endpoints stay positive (1.33e-5 and 1.58e-4). The interior is truly negative: Q_bad(3.7375) = -5.88e-7 ± 1e-13, a rigorous ball. | zone checker only (all other checks PASS) |
| zone-t1low | zone check run directly on [t1 - 1e-9, 2.769775] | zone checker |

The verifier rejected every corrupted input. The two zone-only controls show that the Arb zone stage itself catches sign violations, both at an interior dip and at the left endpoint.

## Priority / literature
- **Live Tao optimization-problems table** (constant 93a, `src/93a.md`, fetched by the solver; I read the file):
  - best upper bound 0.303490059061597222 [BCK2026, Zenodo + Lean 4];
  - earlier, 0.30349081 [Tomar 2026, Zenodo v6].
  - I confirmed BCK's Lean theorem statement (`NextProof.projected_rational_upper : AplusSquared ≤ 151745029530798611/5e17`) in the upstream README.
- **Published arXiv literature.** My WebSearch found arXiv 2608.15415 ("Positive quasimodular forms and the sign uncertainty principle"). It states the best known bound as A_+(1) <= 0.5671 (AlphaEvolve), i.e. a squared bound of about 0.3216. NeuralCert (arXiv 2609.30296) cites 0.572990. Both are far weaker than BCK.
- I found no published or tabulated upper bound below 0.303490059061597222.
- **Our baseline vs the world record:**
  - The claim beats the world record in the Tao table (BCK2026) by 1.828e-6, not just our own round-5 value (0.303488604789460297).
  - Caveat: BCK and Tomar are Zenodo/Lean artifacts, not refereed papers. The new bound has not been published or merged upstream.
- **Dependency:** the result relies on BCK's Lean-proved P >= 0 for t >= tc, which is used only on [300, ∞). Everything else I re-verified independently.

## Caveats
- The verifier depends on python-flint/Arb ball arithmetic being correct.
- Total audit wall time exceeded 120 s: about 46 s main + 38 s cross-checks + 84 s controls. Each step stayed within its own 180 s limit.

AUDIT_VERDICT: PROMOTE
