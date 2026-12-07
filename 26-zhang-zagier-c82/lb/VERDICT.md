# VERDICT — tao_82a_zhang_zagier, round 4 (lower bound)

## 1. Live SOTA and open-PR check (2026-12-07 00:55:39 UTC)
- Source: `https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/82a.md` (saved as `82a_live.md`).
  - Lower bound: **0.24983225\* = 999329/4000000** [Son2026a].
  - Upper bound: 0.2518731\* [Son2026b].
  - Both are unchanged.
- Open PRs: `https://api.github.com/repos/teorth/optimizationproblems/pulls?state=open&per_page=100` (saved as `prs.json`) returned 20 open PRs. Only one touches 82a: **#582 "82a: lower bound 390363/1562500 = 0.24983232* [LaV2026a] and upper bound 0.2518729* [LaV2026b]"**. That PR is this track's own round-1 and round-3 results, still unmerged. It contains no competing third-party claim.
- WebSearch ("Zhang-Zagier height essential minimum lower bound 0.2498 2026") found nothing newer. The results were arXiv 2201.11174, arXiv 2601.18978 (BMQS) and the teorth page.

## 2. Result
**Certified: C_82a ≥ 249832329/10^9 = 0.249832329 > 0.24983225 = 999329/4000000 (live SOTA).**

| Comparison | Margin |
|---|---|
| Over the live record | 7.9e-8 |
| Over this track's pending round-3 value (0.24983232, PR #582) | 9.0e-9 |
| Certified floor vs round-3 floor (0.249832324533) | +5.4e-9 |

The certified floor is inf F ≥ 0.249832329891682.

### Provenance
The certificate `certificate.json` was produced in this round directory by an earlier, interrupted session of this round. That session's files are timestamped 00:20–00:51 UTC in `work/`, and it died before writing `VERDICT.md`. In this session I did not change the certificate. I re-verified it from scratch, as shown in Section 3.

### Structural change from round 3
- **Larger K.** Round 3 kept Son's K=1600 trigonometric measure. Here it is extended to **K=2000**, adding 400 new Fourier modes a_1601..a_2000.
- **How the new modes were set.** They were filled by a line search (`work/ls.py`) along the direction given by an LP dual measure. That dual comes from a fresh K=1600 SLP solve (`work/r4_dual.npz`, `work/dual.log`). The direction is the dual-weighted gradient of F with respect to the new modes, including the concave energy term E.
- **Unchanged parts.** Same framework (Son2026a §2.1), same 5 primitive polynomials Q_j: [0,1], [-1,1], [1,-2,1,1], [1,-3,4,-2,1], [1,-6,17,-27,26,-16,8,-3,1].
- **Weights.** Weight numerators (/10^16) are [2239218320654815, 1745567015003497, 14369980649, 46724276233305, 7944586595220] and a0 = 866775394146034.
- **Budget.** B = 5102057637441273/10^16 < 1.

### Failed or negligible attempts in this round (measured)
- **Pricing new polynomials.** The earlier session priced candidate polynomials against the LP dual (`work/price.py`, `work/penum.py`, `work/penum.log`) by exhaustive enumeration up to degree 7 plus LLL. No candidate had a negative dual-weighted log score. The budget dual is 0.0 because B = 0.51 and the budget does not bind. So no 6th polynomial helps at first order.
- **SLP step at K=2000.** `work/slp4.py`, run as `timeout 600`, did not finish its first LP within 600 s and produced nothing (`work/slpK2.log`).
- **Extending to K=2400.** The same dual-direction line search on new modes 2001..2400 (`work/ls24.py`) improved the sampled min F by only 6.0e-10. That is too small to certify, and it was not used.

## 3. Verification (fresh run in this session)
- **Verifier:** `verify_win.py`. It is byte-identical to round 3's audited verifier (SHA-256 30f7d437…26c).
- **Method:** a standalone numpy/Fraction verifier that shares no code with `work/`.
  - Exact checks: primitivity, budget and target > SOTA.
  - Energy E: rigorous composite-Simpson bound with a Cauchy remainder.
  - Global floor: gap-free panel bound on [0,π] with a-priori IEEE-754 allowances.
- **Standalone run:** `python3 verify_win.py certificate.json 999329/4000000` gives PASS in 71 s wall time with peak RSS 652 MB.
- **Full check command:** `python3 run_all_checks.py certificate.json`, with 3 workers. Transcript: `checks_transcript_r4.txt`, verbatim below.
```
=== MAIN certificate (90.4s) exit=0
[exact] 5 polys primitive, lead>0; budget B = 5102057637441273/10000000000000000 = 0.5102057637441273 < 1
[exact] target 249832329/1000000000 = 0.249832329000 > SOTA 999329/4000000 = 0.249832250000
[eval] grid N=786432, h=3.995e-06; Horner allowances eps_p=1.20e-13, eps_D=4.88e-12  (33.0s)
[energy] E in [6.968073e-07, 6.968131e-07]  (Simpson remainder 1.18e-12 at r=6/K, float err 3.83e-13)  (33.2s)
[floor] pass-1 panels=786432, to refine=50486  (34.2s)
[floor] refined 50486 panels into 1615552 subpanels  (90.2s)
[floor] worst panel t in [0.484010886,0.484014881]; node eps 2.51e-13; chord loss per panel <= 7.21e-10 (smooth part)
[floor] certified inf F >= 0.249832329891682
[result] floor_lo - target = 8.917e-10; target = 0.249832329000; SOTA = 0.249832250000
[time] 90.2s
PASS: C_82a >= 249832329/1000000000 = 0.249832329000 > SOTA 0.249832250000
--- control target_plus_1e-6     exit=1 FAIL: sampled F(e^it) at t=0.484010886 is 0.249832329903 < target (counterexample point) (33.7s) -> REJECTED
--- control w5_times_1.5         exit=1 FAIL: sampled F(e^it) at t=3.141588659 is 0.246744444797 < target (counterexample point) (33.2s) -> REJECTED
--- control Q5_coeff_changed     exit=1 FAIL: sampled F(e^it) at t=0.535151568 is 0.246450380761 < target (counterexample point) (31.7s) -> REJECTED
--- control a10_plus_1e-4        exit=1 FAIL: sampled F(e^it) at t=2.826894897 is 0.249820374091 < target (counterexample point) (32.2s) -> REJECTED
--- control a0_budget_ge_1       exit=1 FAIL: budget B = 1.4235282243295240 >= 1 (0.2s) -> REJECTED
--- control Q4_nonprimitive      exit=1 FAIL: poly 3: not primitive (content 2) (0.2s) -> REJECTED
--- control target_equals_SOTA   exit=1 FAIL: target 999329/4000000 = 0.249832250000 does not strictly exceed SOTA 999329/4000000 = 0.249832250000 (0.2s) -> REJECTED
--- control Q2_dropped           exit=1 FAIL: sampled F(e^it) at t=1.047193556 is -0.000000745326 < target (counterexample point) (28.7s) -> REJECTED
controls rejected: 8/8
TOTAL TIME 94.0s
ALL CHECKS PASS
```
The earlier session's `checks_transcript.txt` had one control (w5_times_1.5) end with exit=-9, meaning it was killed rather than cleanly rejected. In the fresh run above, that control is cleanly rejected with exit=1.

### Artifacts (absolute paths, SHA-256)
- `/home/ubuntu/fable-daemon/runs/tao_82a_zhang_zagier/round_4/certificate.json` — 2445813cacfeff4d2489b6fd1b1b96c6f060a4a646fcc64c7441db6ad088e4d3
- `/home/ubuntu/fable-daemon/runs/tao_82a_zhang_zagier/round_4/verify_win.py` — 30f7d437d84f5a52d60bbd42029de50e05715a1c46caf5be2eae8f0eec13326c
- `/home/ubuntu/fable-daemon/runs/tao_82a_zhang_zagier/round_4/run_all_checks.py` — 0eba1145ef296cb9735e538fdbc6cacf68751e513afdf8da402be92c89d073e6. It is round 3's runner with the worker count changed from 4 to 3.
- `/home/ubuntu/fable-daemon/runs/tao_82a_zhang_zagier/round_4/checks_transcript_r4.txt`
- Search code: `work/` (`slp4.py`, `ls.py`, `ls24.py`, `make_cert.py`, `price*.py`, `penum.py`, and their logs).

## 4. Caveats
- **Size of the gain.** The gain is cosmetic relative to round 3: +5.4e-9 in the certified floor, coming from 400 extra Fourier modes. It does not change the five-polynomial picture. Most of the 7.9e-8 margin over the live record was already claimed in round 3 (PR #582, still pending).
- **Rigour.** Rigour rests on a-priori IEEE-754 error allowances, not on Arb ball arithmetic. The certified margin is 8.9e-10 above the target, against allowances of about 1e-12 per node. This margin is thinner than round 3's 4.5e-9.
- **Analytic bridge.** The bridge (Fuglede energy, superharmonic reduction to [0,π]) is cited from Son2026a §2.1 and was re-derived by the round-3 auditor. It is not re-derived here.
- **Independence.** The solver and the verifier were written by the same agent. They share no code.

STATUS: CANDIDATE_WIN
