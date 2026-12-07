# VERDICT — tao_82a_zhang_zagier, round 3 (lower bound)

## 1. Live SOTA and open-PR check (2026-12-06 23:42:30 UTC)
- Source: `https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/82a.md` (saved as `82a_live.md`).
  - Lower bound: **0.24983225\*** = 999329/4000000 [Son2026a].
  - Upper bound: 0.2518731\* [Son2026b]. Both are unchanged since rounds 1 and 2.
- Open PRs: `https://api.github.com/repos/teorth/optimizationproblems/pulls?state=open&per_page=100` returned 14 open PRs (saved as `prs.json`): #577, #576, #575, #574, #573, #572, #571, #570, #569, #568, #567, #566, #554, #531. None touches 82a.
- WebSearch for "Zhang-Zagier height essential minimum lower bound 2026": nothing newer than the live table. The results returned arXiv 2201.11174, 2601.18978 (BMQS) and the teorth page.

## 2. Result: lower bound
**Certified: C_82a ≥ 390363/1562500 = 0.24983232 > 0.24983225 = 999329/4000000 (live SOTA).**
- Margin over SOTA: 7.0e-8.
- Certified floor: inf F ≥ 0.249832324533321.

### Structural change from previous rounds
Rounds 1 and 2 worked only on the upper bound. This round switches to the lower bound and re-optimises the dual reference measure itself.

### Framework
The framework is Son2026a §2.1, used unchanged: Smyth auxiliary polynomials, a signed trigonometric reference measure ν on T ∪ (1−T), and the Fuglede energy term E = L·I(ν). The bound is

F(e^{it}) = (1−a0) f(t) + Re p(e^{it}) + Re p(v(t)) + E − Σ c_j log|Q_j(T(e^{it}))|.

Then C_82a ≥ inf_{t∈[0,π]} F, provided B = a0 + Σ c_j deg Q_j < 1.

### Method
- Start from Son's K=1600 measure and the same 5 polynomials Q1..Q5.
- Run a trust-region sequential LP (`work/slp.py`, `work/slp2.py`, scipy HiGHS-IPM) over all 1601 Fourier moments a_k and the 5 weights c_j.
- Linearise the concave energy term E exactly, using an analytic gradient that I checked against finite differences.
- Use dense rows over the whole near-active set. F is flat to within 1e-6 on about 58% of the circle, so this is a semi-infinite LP.
- Accept a step only after a line search on the true F, evaluated on a 98k-point grid.

### Progress of the true minimum of F (float)
| Stage | True min F |
|---|---|
| Son | 0.2498322823 |
| SLP (rejected steps excluded) | 0.2498322928 |
| | 0.2498322980 |
| | 0.2498323189 |
| final | 0.2498323253 |

### Rounding and target
- Weights and moments are rounded to integers over denom = 10^16.
- The certificate keeps K=1600 and the same polynomials. The weight numerators (/10^16) are [2239218320654816, 1745567015003498, 14369980650, 46724276233306, 7944586595221] a0 = 866775394146034.
- Budget B = 5102057637441290/10^16 < 1.
- Target: 2498323200000000/10^16.

### Honest attribution
- The gain is small and comes from re-optimising Son's own measure. It is not from new polynomials or a new K.
- The same verifier certifies Son's unmodified K=1600 certificate at floor 0.249832282126. So about 3.2e-8 of the 7e-8 margin over the printed record was already slack in Son's choice of target.
- The re-optimisation adds +4.2e-8 to the certified floor (0.2498323245 vs 0.2498322821).
- As a check, Son's certificate run at the target 0.24983231 of my intermediate candidate `candidate_lb2.json` FAILS: `son_baseline_check.txt` shows the sampled F 0.249832282152 < target.
- This sits far below the five-polynomial ceiling Son reports (~0.24983269). New polynomials would be needed for any real further progress.

## 3. Verification (fresh run in this round directory)
- **Verifier:** `verify_win.py`, standalone. It imports only sys, json, math, time, fractions and numpy. It shares no code with the solver in `work/`.
- **Exact checks:** primitivity, leading coefficient, degrees, positivity, budget B<1 and target > SOTA, all in `Fraction`. The sum Σa_k²/k is also exact.
- **Energy E:** bounded rigorously with composite Simpson on [0,π/3] and [π/3,π] at N = 3·2^18. The 4th-derivative remainder uses a Cauchy estimate on a complex strip, plus an a-priori IEEE-754 Horner error allowance.
- **Global floor:** gap-free panel bounds on [0,π]. Each panel uses chord, second-derivative, mixed and Lipschitz bounds. R1 and R2 use their exact monotone moduli. About 50k panels are refined adaptively.

Command: `python3 run_all_checks.py certificate.json` (transcript `checks_transcript3.txt`, identical content for `candidate_lb3.json`):
```
[exact] 5 polys primitive, lead>0; budget B = 5102057637441290/10000000000000000 = 0.5102057637441290 < 1
[exact] target 390363/1562500 = 0.249832320000 > SOTA 999329/4000000 = 0.249832250000
[eval] grid N=786432, h=3.995e-06; Horner allowances eps_p=9.73e-14, eps_D=4.19e-12  (27.3s)
[energy] E in [6.968080e-07, 6.968126e-07]  (Simpson remainder 9.14e-13 at r=6/K, float err 3.28e-13)  (27.5s)
[floor] pass-1 panels=786432, to refine=49722  (28.5s)
[floor] refined 49722 panels into 1591104 subpanels  (71.3s)
[floor] worst panel t in [0.530697431,0.530701426]; node eps 2.06e-13; chord loss per panel <= 7.21e-10 (smooth part)
[floor] certified inf F >= 0.249832324533321
[result] floor_lo - target = 4.533e-09; target = 0.249832320000; SOTA = 0.249832250000
[time] 71.3s
PASS: C_82a >= 390363/1562500 = 0.249832320000 > SOTA 0.249832250000
--- control target_plus_1e-6     exit=1 FAIL: sampled F(e^it) at t=0.530697431 is 0.249832324638 < target (counterexample point) (28.7s) -> REJECTED
--- control w5_times_1.5         exit=1 FAIL: sampled F(e^it) at t=3.141588659 is 0.246744444442 < target (counterexample point) (28.7s) -> REJECTED
--- control Q5_coeff_changed     exit=1 FAIL: sampled F(e^it) at t=0.535151568 is 0.246450377695 < target (counterexample point) (28.3s) -> REJECTED
--- control a10_plus_1e-4        exit=1 FAIL: sampled F(e^it) at t=1.568111860 is 0.249820372990 < target (counterexample point) (27.5s) -> REJECTED
--- control a0_budget_ge_1       exit=1 FAIL: budget B = 1.4235282243295255 >= 1 (0.2s) -> REJECTED
--- control Q4_nonprimitive      exit=1 FAIL: poly 3: not primitive (content 2) (0.2s) -> REJECTED
--- control target_equals_SOTA   exit=1 FAIL: target 999329/4000000 = 0.249832250000 does not strictly exceed SOTA 999329/4000000 = 0.249832250000 (0.2s) -> REJECTED
--- control Q2_dropped           exit=1 FAIL: sampled F(e^it) at t=1.047193556 is -0.000000745348 < target (counterexample point) (27.1s) -> REJECTED
controls rejected: 8/8
TOTAL TIME 71.5s
ALL CHECKS PASS
```

### Artifacts (absolute paths, SHA-256)
- `/home/ubuntu/fable-daemon/runs/tao_82a_zhang_zagier/round_3/certificate.json` — 810aa43300935a1bfe2179020ceab94667387dc4e4777fd8d94d94fec4c9b6e3. Same bytes as `candidate_lb3.json`.
- `/home/ubuntu/fable-daemon/runs/tao_82a_zhang_zagier/round_3/verify_win.py` — 30f7d437d84f5a52d60bbd42029de50e05715a1c46caf5be2eae8f0eec13326c
- `/home/ubuntu/fable-daemon/runs/tao_82a_zhang_zagier/round_3/run_all_checks.py` — 231049fb4bde6ed809f3fd2f548a587a15aca47e53978bd26a7ac220404ba942
- Earlier passing candidates, each with 8/8 controls rejected:
  - `candidate_lb.json` (target 0.24983229, `checks_transcript.txt`);
  - `candidate_lb2.json` (target 0.24983231, `checks_transcript2.txt`).
- Search code and logs: `work/slp.py`, `work/slp2.py`, `work/d16.log`, `work/evalF.py`.
- `work/tr.py`, `work/lb.py` and `work/lp_lb*.py` (timestamped 22:3x UTC) come from an earlier, aborted attempt in this directory. Their "true 0.2511" log line leaves out the energy term and is invalid. It is not used or claimed.

## 4. Caveats
- **Rigour:** comes from explicit a-priori IEEE-754 error allowances (Horner γ-bounds, node perturbation 4e-15), not Arb ball arithmetic. The certified margin is 4.5e-9, against total allowances of order 1e-12 per node.
- **Analytic bridge:** the reduction to inf over [0,π] and the energy inequality are cited from Son2026a §2.1 (Fuglede energy non-positivity, superharmonic minimum principle), not re-derived. There is no |z|≥8 tail check; the bridge argues F→+∞ since B<1.
- **Size of the gain:** 7e-8 over the printed record, of which 4.2e-8 is due to this round's re-optimisation. It does not change the five-polynomial picture.
- **Independence:** the verifier and the solver were written in the same session by the same agent. They share no code, but no third party has replayed this.

STATUS: CANDIDATE_WIN
