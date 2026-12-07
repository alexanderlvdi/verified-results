# VERDICT — tao_93a_sign_uncertainty, round 6

## 1. Live SOTA and open-PR check (2026-12-06, 23:37 UTC)
- I ran `curl -sL https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/93a.md` and saved the output to `src/93a.md`.
  - Live upper bound: `C_93a <= 0.303490059061597222 = 151745029530798611/500000000000000000` [BCK2026].
  - Live lower bound: `C_93a > 0.30283009` [AF2026].
  - Rounds 1–5 have not been merged upstream.
- I ran `curl -sL "https://api.github.com/repos/teorth/optimizationproblems/pulls?state=open&per_page=100"` and saved the output to `src/pulls.json`.
  - There are 14 open PRs. Only one touches 93a: #576, "93a: improved lower bound A_+(1) > 0.5504". It is a lower-bound PR.
  - No open PR touches the 93a upper bound.
- WebSearch for "one-dimensional sign uncertainty constant A_+(1) upper bound 2026" turned up arXiv 2608.15415, 2611.08224 and 2505.15994. They quote A_+(1) <= 0.5671, which is about 0.3216 squared. That is much weaker than BCK. I found no published 1D upper bound below BCK.

## 2. Result (upper bound)
**Certified:** `C_93a = A_+(1)^2 <= U = 4742003607396739/15625000000000000 = 0.303488230873391296`
- Margin against BCK's 0.303490059061597222: **1.8282e-6**.
- For comparison, round 5 reached 1.4543e-6 at U = 0.303488604789460297. This round improves on round 5 by a further 3.74e-7, about 26%.
- The cutoff is `t1 = 953436396562809173/5e17` and the zone end is `T0 = 300`.

### Construction
The witness has the same form as rounds 4–5:
- F = (P + D) e^{-t/2}, with t = 2πx².
- P is BCK's degree-16384 witness (SHA-256 ae71adf6…13a8).
- D = Σ_{k<48} g_k L_{2k}^{(-1/2)}, with dyadic g_k (denominator 2^60).
- f is self-Fourier, F(0) < 0, and F >= 0 on [t1, ∞). Together these give C <= t1/(2π) <= U.

How positivity is established on each range:
- **[t1, T0]:** F > 0, certified directly in Arb using Taylor shifts and sub-cells.
- **[T0, ∞):** D > 0 by FLINT root isolation. P >= 0 there by BCK's Lean theorem, since T0 >= tc.

What changed this round, with measured effects:
1. **The certified zone was pushed from T0 = 200 to T0 = 300.** The barrier was verifier memory, not mathematics. The Arb zone check at about 6100–6550 bits ran out of memory: a single 6100-bit worker together with the parent peaked at about 2.9 GB, and the cgroup cap is 3.98 GB. Three workers, and even two, crashed with BrokenProcessPool (log: `work/v_T260.txt`).
   - **Fix:** the full-length (16385-term) Arb convolution, used both for the monomial conversion and for every Taylor shift, is now computed as a sum of block products (`_cmul`, CHUNK = 4096). This is rigorous because it is plain ball addition.
   - With three workers at 6547, 6363 and 6082 bits, the peak memory.current was 3.73 GB.
   - The P grid was extended to t = 330 (`work/pgrid3.py`).
   - The verifier now accepts T0 up to 310, with new zone breaks at 235, 258, 283 and 310.
2. **Measured LP optimum D(tc)e^{-tc/2}**, K = 48:

| T0 | θ = 0.95, F(0) slack 0.99 | θ = 0.98, F(0) slack 0.995 |
|---|---|---|
| 200 (round 5) | 1.840e-4 | — |
| 260 | 2.130e-4 | 2.196e-4 |
| 300 | 2.244e-4 | 2.313e-4 |

3. **More correction modes is a dead end.** K = 64 at T0 = 200 gives 1.8575e-4, only +1% over K = 48. The K = 96 and K = 128 LP runs died with no output, probably from running out of memory.
4. **Faster controls.** Exact Laguerre evaluation is now memoised on the exact inputs (W, t). This is a pure-function cache, and it cut the controls from 63 s to 53 s.

### Certified ladder this round (each is a full run: main certificate plus 12 controls, OVERALL: PASS)

| cert | U | gain vs BCK | total time | log |
|---|---|---|---|---|
| cert_T260.json (θ = 0.95) | 0.303488375423380807 | 1.684e-6 | 98.4 s | work/v_T260b.txt |
| **cert.json = cert_T300_98.json** | **0.303488230873391296** | **1.828e-6** | **89.9 s** | verify_transcript.txt |

`cert_T260_98.json` (U = 0.30348832342481147) passed the main check only (`work/v_T260_98_main.txt`). I did not run its controls.

## 3. Verification transcript (verbatim excerpt from `verify_transcript.txt`)
Command: `time timeout 180 nice -n 10 python3 -u verify_win.py cert.json`, with 4 threads.
```
  PASS base cutoff equals BCK Lean cutoff tc
  PASS correction: K=48 dyadic even-Laguerre modes (self-Fourier)
  PASS tc <= T0 <= 310 (T0=300.0)
    root isolation: deg 94, isolated roots 94, real roots >= T0: 0, D(T0) = 1.9219e+58
  PASS D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)
  PASS F(0) < 0  (P(0)~-9.6189245928e-06, F(0)~-4.809462e-08)
  PASS 0 < t1 < T0
  PASS F(t1) > 0 exact (F(t1)~5.226381e-12)
  PASS U >= t1/(2*pi_lo)  (U=0.303488230873391274)
  PASS U < BCK SOTA 0.303490059061597222  (diff = 1.828188e-06)
    shift-zone [1.906872793125618, 300.0]: intervals=29 J=300 J2=40 subchecks=4382 prec=[6547, 6363, 6082] min certified lower bound of F e^(-t/2)=1.985e-12 fail_at=[] (28.6s)
  PASS F > 0 on [t1, T0] (Arb full Taylor shifts + 2-level sub-cells)
  time 36.6s
MAIN CERTIFICATE: VALID
== NC1 correction scaled x17/16 (dyadic; F(0)>0 must be caught)
  FAIL F(0) < 0  (P(0)~-9.6189245928e-06, F(0)~5.500823e-07)
  -> REJECTED as expected
== NC2 cutoff t1 lowered by 1e-10 below true root (F(t1)<0)
  FAIL F(t1) > 0 exact (F(t1)~-5.221108e-09)
  -> REJECTED as expected
== NC3 tampered BCK coefficient c_100 (SHA check)
  EXCEPTION (rejected): AssertionError witness SHA-256 mismatch
  -> REJECTED as expected
== NC4 zone end T0 lowered to 3 (D negative on [3,T0]; root isolation must fail)
  FAIL D > 0 on [T0, inf) (FLINT root isolation: no real root >= T0, D(T0)>0, lead>0)
  -> REJECTED as expected
== NC5 correction with extra mode-dip (D tail negative; root isolation must fail)
  FAIL F(t1) > 0 exact (F(t1)~-3.133555e-05)
  -> REJECTED as expected
== NC10 planted dip in ripple zone near t=4 (F(0)<0, F(t1)>0, tail OK; only Arb zone check can catch)
  FAIL F(t1) > 0 exact (F(t1)~-3.995233e-04)
  -> REJECTED as expected
== NC11 planted dip in the EXTENDED zone near t=9 (...)
  FAIL F(t1) > 0 exact (F(t1)~-3.878469e-04)
  -> REJECTED as expected
== NC12 planted dip F - eps (eps=6.4054e-06) at t*=3.61508 inside [3, T0]: exact F_bad(t*)<0, F_bad(3)>0, F_bad(T0)>0: True
    shift-zone [3.000000000000000, 7.0]: intervals=3 J=300 J2=40 subchecks=19 prec=[975] min certified lower bound of F e^(-t/2)=nan fail_at=[3.387434895833333] (10.3s)
  -> REJECTED as expected
== NC6 claimed U under-rounded by 2e-18
  FAIL U >= t1/(2*pi_lo)  (U=0.303488230873391274)
  -> REJECTED as expected
== NC7 sub-SOTA baseline: t1=tc, U=BCK SOTA
  FAIL U < BCK SOTA 0.303490059061597222  (diff = 0.000000e+00)
  -> REJECTED as expected
== NC8 base cutoff tc shrunk
  FAIL base cutoff equals BCK Lean cutoff tc
  -> REJECTED as expected
== NC9 tampered BCK c_0 (+2^-13), SHA bypassed: math must fail
  FAIL F(0) < 0  (P(0)~1.1245138791e-04, F(0)~1.220222e-04)
  -> REJECTED as expected
controls time 53.3s
NEGATIVE CONTROLS: ALL REJECTED
TOTAL TIME 89.9s
OVERALL: PASS
real	1m30.217s
 23:56:07 up 8 days, 19:12,  1 user,  load average: 7.11, 7.91, 7.08
```
All 12 controls were rejected. NC12 is the one that only the shift-zone checker can catch: exact evaluation confirms the planted dip is genuinely negative.

The U value printed in these lines is a float rendering. The exact value is U = 4742003607396739/15625000000000000 = 0.303488230873391296.

### Artifacts (absolute paths)
- `/home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_6/cert.json`: SHA-256 3f2e3633930fa0474514ca026fc275799e1aecbb564e4d94a8cb63a753c1292e. It is identical to `cert_T300_98.json`.
- `/home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_6/verify_win.py`: SHA-256 27b4ead76a3aa9ad33f205367b0254f0638b263db892a1b0e612cc4e3d7cc46e.
- `/home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_6/BCK-degree-16384.json` (ae71adf6…13a8), `nc5_gmodes.json`, `nc11_gmodes.json`.
- `/home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_6/verify_transcript.txt`.
- `/home/ubuntu/fable-daemon/runs/tao_93a_sign_uncertainty/round_6/work/`:
  - scripts: `glp12.py` (LP), `pgrid3.py` (P grid to 330), `build.py` (rounding and t1 bisection), `mainonly.py`, `zt.py`;
  - LP solutions: `d12_*.npy`;
  - logs: `lp*.log` and `v_*.txt`.

## 4. Assessment
- **Result:** U = 0.303488230873391296 < BCK's 0.303490059061597222, a margin of 1.828e-6. The proof uses exact rationals plus Arb balls. The full verifier ran in 89.9 s with 12 of 12 controls rejected, under load average about 7–9.
- **Dependencies:** unchanged from earlier rounds.
  - BCK's Lean theorem that P >= 0 on [tc, ∞). It is now used only on [300, ∞).
  - python-flint ball arithmetic.
- **Honest caveat on novelty:** the witness has the same shape as rounds 4–5. This round's gain comes from engineering that removed the verifier memory barrier (chunked Arb convolutions), so a longer zone can be certified, plus a tighter θ. Increasing the number of correction modes K was measured and is a dead end (+1%).
- **Risks:**
  - Peak memory is 3.73 GB against the 3.98 GB cgroup cap. If a worker is killed for lack of memory, the check fails loudly rather than giving a false pass.
  - Pushing T0 past 310 would need a smaller CHUNK or fewer workers, and the run would then be close to the 120 s limit.
- No lower-bound work was attempted.

STATUS: CANDIDATE_WIN
