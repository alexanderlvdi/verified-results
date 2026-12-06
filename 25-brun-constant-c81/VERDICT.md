# VERDICT — tao_97a_and_81a_transfer, round 1

## Live gate (run 2026-12-06 22:50 UTC; files in `live/`)
- `81a` live UB: `2.28105*` [Rex2026], certified value `2.2810409776...`. Open PRs: **none touch 81a** (`live/prs.json`, 14 open PRs).
- `97a` live UB: `<0.851051124384193*` [Malko2026]. PR #566 (97a **lower** bound 0.8510427) still open, so 97a LB is off limits.
  UB/LB gap is about 8.4e-6. Beating the UB needs a new primal spline G that beats Malko's eightfold spline, plus
  Fourier-integral certification. I spent no compute on 97a this round.
- WebSearch: no 2026 unconditional Brun UB beyond PT2018 / Rex2026 turned up (only PT2018 and Dunn 2025 GRH).
- Reproduced Rex2026: `python3 -I ext/rex/certify.py` -> `B < 2.28104097763575832...` (`work_rex_repro.txt`).

## Result (81a, unconditional upper bound)
**B < 2.28103** (certified sum 2.281029745076), with exactly the same data dependencies as PT2018/Rex2026.
**B < 2.281025** (certified sum 2.281024394351), if you also use Nicely's partial sum B(2e16) = 1.83180806343237901198 (the page's [N2010] row).

Both beat the live printed `2.28105` and the certified `2.2810409776`. The margin is about 1.1e-5 (route A) and 1.66e-5 (route B).

### What changed
There is **no new mathematics**. The argument, lemma and constants are unchanged: Rex2026's shifted PT Lemma 3, with RV/MV sieve U(N), C<1.320324,
A6>8.72606, A7>-8.13199, A8<14580.01753, A9<27.63359. Only the two numerical enclosures are tightened:
1. **Sieve tail T** = 2∫(U(⌈y⌉)+2⌈y⌉^{1/2})/(x0+y)^2 dy. Rex's left-endpoint cells (width 0.001·max(1,u/40)) gave
   T ≤ 0.4405229776. I replaced them with a rigorous second-order cell bound in Arb (256/320-bit):
   K(u) ≤ K(u1) − D·(u−u1), where D = 8C(2u1+F_lo(u1))/(u2(u2+F_hi(u2)))^2 ≤ |K'|. F is nondecreasing, and the u-density y²/(x0+y)²
   is increasing, so the cell mean offset is ≥ h/2. The tail beyond e^20000 uses F ≥ F(20000).
   Result: **T ≤ 0.440512221** (solver `src/solve_tail.py 1e-5 --second` gave 0.44051222027; the verifier with different cells gave 0.44051222049).
   For reference, the [Rex2026] row's independent float replay gives 2.2810302 for the total, i.e. T ≈ 0.4405122.
2. **B(4e18)**. I recomputed PT's Lemma 6 with exact integer arithmetic from Oliveira e Silva's π₂ tables (`data/2d00..2d15.txt.gz`,
   sha256 in `data/SHA256SUMS`), using all checkpoints k·10^n in [1e12, 4e18] plus Nicely's B(1e12) ∈ [1.8065924, 1.8065925] (PT's own input).
   Result: B(x0) ∈ [1.8405035410, **1.8405175241**], versus PT's rounded `<1.840518`. Route B starts at 2e16 and gives B(x0) ≤ 1.8405121734.

### Dependency disclosure
- PT2018 published constants (Lemma 1 published version, A8 = 14580.01753). As noted on the live page, Rex's printed value depends on these too.
- Oliveira e Silva π₂ tables. These are the same source as PT Lemma 5/6. The verifier cross-checks π₂(1e7) against its own sieve, and checks π₂(4e18) = 3023463123235320.
- Route A: Nicely's B(1e12) interval, the same input PT used. The verifier checks it is consistent with its own sieve B(1e7) plus the tables.
- Route B adds Nicely's B(2e16) value, treated as exact to 1e-20. It lies inside the table-derived interval [1.8318027763, 1.8318134142].

## Verification (`verify_win.py`, standalone, shares no code with `src/`; transcript `verify_transcript.txt`)
- Run with `timeout 180 nice -n 10 python3 verify_win.py .`. Exit 0, **wall time 21.3 s**, max RSS 64 MB.
- Main output (verbatim):
  `route A (PT dependencies): {"B_x0": [1.8405035410117359, 1.8405175240752139], "T_upper": 0.44051222048963706, "cells": 667150, "total": 2.281029745076, "claim": "2.28103"}`
  `route B (Nicely B(2e16)): {"B_x0": [1.8405088281448767, 1.8405121733506926], "T_upper": 0.44051222048963706, "cells": 667150, "total": 2.281024394351, "claim": "2.281025"}`
- **10/10 negative controls rejected**: overclaim 2.28102; B(x0) replaced by 1.840503; T set to rigorous lower bound 0.439439191115;
  π₂(3e18)+1e13 (non-monotone); bit-flipped table file (sha mismatch); π₂(x0)+1; coarse first-order quadrature (gives T ≤ 0.44094, which cannot certify);
  conjectural A6 = 9.27436 refused; Rex2026 baseline numbers (bound 2.2810409776 is not below itself); route B with understated B(2e16).

## Caveats
- The gain is small (1.1e-5) and purely numerical: a tighter certified evaluation of the existing PT/Rex argument, with no new sieve input.
  A maintainer may consider this a refinement rather than a new method. Per PT §4.3, real progress needs better sieve constants or larger x0.
- No Lean work. 97a was not attempted beyond the gate.

## Artifacts
`cert.json`, `verify_win.py`, `verify_transcript.txt`, `src/solve_tail.py`, `src/bx0.py`, `work_tail.json`, `work_bx0_A.json`,
`work_bx0_B.json`, `work_rex_repro.txt`, `data/` (2.0 MB tables + SHA256SUMS), `live/`.

STATUS: CANDIDATE_WIN
