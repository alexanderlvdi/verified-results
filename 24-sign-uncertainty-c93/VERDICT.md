# VERDICT — tao_93a_sign_uncertainty, round 7

## 1. Live SOTA and open-PR check (2026-12-07, 00:20 UTC)
- I ran `curl -sL https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/93a.md` and saved the output to `src/93a.md`.
  - Live upper bound: `C_93a <= 0.303490059061597222 = 151745029530798611/500000000000000000` [BCK2026].
  - Live lower bound: `C_93a > 0.30283009` [AF2026].
  - Rounds 1–6 have not been merged upstream.
- I ran `curl -sL "https://api.github.com/repos/teorth/optimizationproblems/pulls?state=open&per_page=100"` and saved the output to `src/pulls.json`.
  - There are 14 open PRs. Only #576 touches 93a, and it is a lower-bound PR. No open PR touches the 93a upper bound.
- A WebSearch for "sign uncertainty principle A_+(1) upper bound 2026 one-dimensional" returned arXiv 2003.10765, 2505.15994, 2611.08224 and 2606.02299. None gives a 1D upper bound below BCK.

## 2. Result (upper bound)
**Certified:** `C_93a = A_+(1)^2 <= U = 60697561264267627/200000000000000000 = 0.303487806321338135`
- Margin against BCK's 0.303490059061597222: **2.2527e-6**.
- Round 6 reached 1.8282e-6. This round adds +4.25e-7, about 23% more.
- The cutoff is `t1 = 381374025117279159/2e17`, the zone end is `T0 = 440`, and there are K = 56 correction modes.

### Construction and the structural change
The witness has the same form as before:
- F = (P + D) e^{-t/2}, with t = 2πx².
- P is BCK's degree-16384 witness (SHA-256 ae71adf6…13a8).
- D = Σ_{k<56} g_k L_{2k}^{(-1/2)}, with dyadic g_k (denominator 2^60). D is self-Fourier.
- F(0) < 0 and F >= 0 on [t1, ∞), which gives C <= t1/(2π) <= U.
- Positivity on [t1, 440] is proved in Arb (full Taylor shifts). On [440, ∞), D > 0 by FLINT root isolation, and P >= 0 by BCK's Lean theorem.

**What changed: K and T0 are now scaled together.** In earlier rounds K was raised with T0 held fixed, and it gave only +1% (round 6). The reason is that a degree-2K Laguerre combination oscillates only for t up to about 4·2K. When T0 is below that, the constraint D >= 0 on [T0, ∞) is what limits the LP. When T0 is at or above about 8K, that constraint becomes almost free.

Measured LP optimum D(tc)e^{-tc/2} (θ = 0.98, F(0) slack 0.995):

| K | T0 | LP value | relative to round 6 |
|---|---|---|---|
| 48 | 300 | 2.313e-4 | round 6 (baseline) |
| 48 | 420 | 2.561e-4 | +10.7% |
| 56 | 440 | 2.853e-4 (coarse grid) / **2.850e-4** (full grid) | +23% |

**Verifier engineering that made this possible:**
- For intervals above t = 310 the verifier now uses Taylor degree J = 440 instead of 300, with local precision 520 bits. This lets 35–40-wide intervals be certified: [310, 345], [345, 382], [382, 420] and [420, 440].
- At about 7900 bits it runs 2 workers rather than 3 to stay under the memory cap.
- The Taylor tail is still summed rigorously over all coefficients, so these changes affect speed and memory, not soundness.
- The T0 cap is raised to 440.

**A real negative example found along the way.** My first K=56 candidate (`cert_T440.json`) came from an LP that subsampled its grid in [45, 80] at a 0.032 step. That missed a narrow P ripple, so the true F dips negative at t ≈ 47.26 (float F/P = -0.07). The Arb zone checker rejected it: `fail_at=[47.2586…]`, log in `work/v_T440_main.txt`. Re-solving on the full grid (`work/glp14.py`) fixed it. Before running the Arb check, a dense float scan (`work/fchk2.py`, step 0.001/0.003) gave min F/P = 0.0144.

## 3. Verification transcript (verbatim from `verify_transcript.txt`)
Command: `time timeout 180 nice -n 10 python3 -u verify_win.py cert.json`, with 4 threads.
```
  PASS base cutoff equals BCK Lean cutoff tc
  PASS correction: K=56 dyadic even-Laguerre modes (self-Fourier)
  PASS tc <= T0 <= 440 (T0=440.0)
    root isolation: deg 110, isolated roots 110, real roots >= T0: 0, D(T0) = 3.0895e+88
  PASS D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)
  PASS F(0) < 0  (P(0)~-9.6189245928e-06, F(0)~-4.809462e-08)
  PASS 0 < t1 < T0
  PASS F(t1) > 0 exact (F(t1)~5.226758e-12)
  PASS U >= t1/(2*pi_lo)  (U=0.303487806321338149)
  PASS U < BCK SOTA 0.303490059061597222  (diff = 2.252740e-06)
    shift-zone [1.906870125586396, 440.0]: intervals=33 J=300 J2=40 subchecks=4656 prec=[7897, 7719] min certified lower bound of F e^(-t/2)=1.985e-12 fail_at=[] (40.8s)
  PASS F > 0 on [t1, T0] (Arb full Taylor shifts + 2-level sub-cells)
  time 48.9s
MAIN CERTIFICATE: VALID
    shift-zone [1.906870125586396, 440.0]: intervals=33 J=300 J2=40 subchecks=4656 prec=[7897, 7719] min certified lower bound of F e^(-t/2)=1.985e-12 fail_at=[] (40.8s)
== NC1 correction scaled x17/16 (dyadic; F(0)>0 must be caught)
    root isolation: deg 110, isolated roots 110, real roots >= T0: 0, D(T0) = 3.2826e+88
  PASS D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)
  FAIL F(0) < 0  (P(0)~-9.6189245928e-06, F(0)~5.500823e-07)
  -> REJECTED as expected
== NC2 cutoff t1 lowered by 1e-10 below true root (F(t1)<0)
    root isolation: deg 110, isolated roots 110, real roots >= T0: 0, D(T0) = 3.0895e+88
  PASS D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)
  FAIL F(t1) > 0 exact (F(t1)~-5.221484e-09)
  -> REJECTED as expected
== NC3 tampered BCK coefficient c_100 (SHA check)
  EXCEPTION (rejected): AssertionError witness SHA-256 mismatch
  -> REJECTED as expected
== NC4 zone end T0 lowered to 3 (D negative on [3,T0]; root isolation must fail)
    root isolation: deg 110, isolated roots 110, real roots >= T0: 3, D(T0) = -1.5434e-04
  FAIL D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)
  -> REJECTED as expected
== NC5 correction with extra mode-dip (D tail negative; root isolation must fail)
    root isolation: deg 110, isolated roots 110, real roots >= T0: 0, D(T0) = 3.0895e+88
  PASS D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)
  FAIL F(t1) > 0 exact (F(t1)~-3.133559e-05)
  -> REJECTED as expected
== NC10 planted dip in ripple zone near t=4 (F(0)<0, F(t1)>0, tail OK; only Arb zone check can catch)
    root isolation: deg 94, isolated roots 94, real roots >= T0: 0, D(T0) = 3.0118e+85
  PASS D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)
  FAIL F(t1) > 0 exact (F(t1)~-5.389524e-04)
  -> REJECTED as expected
== NC11 planted dip in the EXTENDED zone near t=9 (beyond round-3 zone end 7.3; F(0)<0, F(t1)>0, tail OK; only shift-zone check can catch)
    root isolation: deg 94, isolated roots 94, real roots >= T0: 0, D(T0) = 2.6997e+90
  PASS D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)
  FAIL F(t1) > 0 exact (F(t1)~-5.293182e-04)
  -> REJECTED as expected
== NC12 planted dip F - eps (eps=5.2302e-06) at t*=3.27504 inside [3, T0]: exact F_bad(t*)<0, F_bad(3)>0, F_bad(T0)>0: True
    shift-zone [3.000000000000000, 7.0]: intervals=3 J=300 J2=40 subchecks=90 prec=[820] min certified lower bound of F e^(-t/2)=nan fail_at=[3.27509765625] (10.3s)
  -> REJECTED as expected
== NC6 claimed U under-rounded by 2e-18
    root isolation: deg 110, isolated roots 110, real roots >= T0: 0, D(T0) = 3.0895e+88
  PASS D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)
  FAIL U >= t1/(2*pi_lo)  (U=0.303487806321338149)
  -> REJECTED as expected
== NC7 sub-SOTA baseline: t1=tc, U=BCK SOTA
    root isolation: deg 110, isolated roots 110, real roots >= T0: 0, D(T0) = 3.0895e+88
  PASS D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)
  FAIL U < BCK SOTA 0.303490059061597222  (diff = 0.000000e+00)
  -> REJECTED as expected
== NC8 base cutoff tc shrunk
  FAIL base cutoff equals BCK Lean cutoff tc
  -> REJECTED as expected
== NC9 tampered BCK c_0 (+2^-13), SHA bypassed: math must fail
    root isolation: deg 110, isolated roots 110, real roots >= T0: 0, D(T0) = 3.0895e+88
  PASS D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)
  FAIL F(0) < 0  (P(0)~1.1245138791e-04, F(0)~1.220222e-04)
  -> REJECTED as expected
controls time 54.2s
NEGATIVE CONTROLS: ALL REJECTED
TOTAL TIME 103.1s
OVERALL: PASS
real	1m43.431s
 00:36:09 up 8 days, 19:52,  1 user,  load average: 4.20, 5.91, 7.58
```
All 12 controls were rejected:
- NC12 is a genuine dip, confirmed by exact evaluation. Only the shift-zone check catches it.
- Separately, `cert_T440.json` (the coarse-grid candidate) acts as a real, unplanted negative control. The zone check rejects it at t ≈ 47.26.

### Artifacts (absolute paths)
- /home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_7/cert.json: SHA-256 b91aab9b5c38bf5c58c2ed47afc9dab4b859fbc1b1e2438fc462fb2a4fc7518d. It is identical to `cert_T440b.json`.
- /home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_7/verify_win.py: SHA-256 09031eba4416956476ee6aaa42ccaabd7adcabc0382b3c0435e5e45cbbf13cbc.
- /home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_7/BCK-degree-16384.json (ae71adf6…13a8), nc5_gmodes.json, nc11_gmodes.json.
- /home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_7/verify_transcript.txt.
- /home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_7/cert_T420.json: the K=48, T0=420 candidate (U = 0.303488035033870719). It was built but not verified.
- /home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_7/cert_T440.json: REJECTED because of the real dip.
- /home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_7/work/:
  - scripts: glp13.py and glp14.py (LPs), pgrid4.py (P grid to 440), build.py, fchk2.py, ztest.py;
  - LP solutions: d12_*.npy and d14_*.npy;
  - logs: lp13*/lp14* logs and v_T440*_main.txt.

## 4. Assessment
- **Result:** U = 0.303487806321338135 < BCK's 0.303490059061597222, a margin of 2.253e-6. The proof uses exact rationals plus Arb balls. The full verifier ran in 103.1 s with 12 of 12 controls rejected, at load average about 4–6.
- **Dependencies:** unchanged from earlier rounds.
  - BCK's Lean theorem that P >= 0 on [tc, ∞). It is now used only on [440, ∞).
  - python-flint ball arithmetic.
- **Novelty:** this round adds the (K, T0) co-scaling insight, which explains why the +1% gain from K alone in round 6 was a dead end. It also adds higher-degree far-zone shifts. The witness family is unchanged.
- **Risks:**
  - Runtime is 103 s, so under heavier load it could exceed 120 s.
  - The memory cgroup is shared across the session. The LPs (about 2–2.8 GB) must not run at the same time as the verifier.
- **Next step:** K = 64 with T0 ≈ 512 would need about 8500-bit far shifts and a faster set of controls to stay under 120 s. I did not attempt it.
- No lower-bound work was attempted.

STATUS: CANDIDATE_WIN
