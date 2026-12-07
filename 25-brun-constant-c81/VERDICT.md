# VERDICT — tao_97a_and_81a_transfer, round 2

## Live gate (2026-12-06 23:14 UTC; files in `live/`)
- `81a` live UB is still **2.28105\*** [Rex2026], certified value 2.2810409776. Round 1's 2.28103 is not on the page.
  `live/prs.json` has 14 open PRs, and none of them touches 81a.
- `97a` UB is still `<0.851051124384193*` [Malko2026]. PR #566 (97a **lower** bound) is still open.
  97a was **not attempted**. A better UB would need a new primal G that beats Malko's spline inside the window
  1/C+ ∈ [0.8510427, 0.8510511], plus Fourier-integral certification. I judged that infeasible within this round.
- WebSearch (2 queries): no unconditional Brun UB newer than PT2018/Rex2026, and no improved explicit twin-prime interval sieve.
  Dunn 2025 is GRH-only.

## Structural hypotheses tested for 81a (measured with `src/solve_tail.py`, a parametrised copy of round 1's tail solver, 1e-4 cells)
- **A8 → 0** (removing the whole error term of PT Lemma 1) lowers T by only 3.6e-5. T = 0.4405122730 becomes 0.4404766035.
  To get even part of that I would need a new rigorous c(α). Switching to α = 1/3 with RV's c = 1.641 is worse:
  H(−1/3) ≈ 251 (float estimate), but α = 1/3 only helps if H(−1/3) < 96.
  For x ≥ 1, c(2/5) is attained as x → 2⁻ (about 0.685), so it cannot be improved. **Dead end** without new analytic lemmas.
- ΔA6 = +0.1 would lower T by 4.3e-4. A6 = 9.27436 − 2 log ρ is fixed by Preissmann's ρ, and I know of no improvement to ρ.
- **New structural step (adopted): the shifted sieve applied inside every π₂ table bin.**
  Rex applies the Montgomery–Vaughan/RV large sieve only on (x0, t]. I apply the same lemma on (a, a+s] for every Oliveira e Silva bin (a, b] in [N1, x0].
  With d = π₂(b) − π₂(a), the count n(t) = #{a < p ≤ t} satisfies n(t) ≤ min(d, M(t−a)), where M(s) = U(⌈s⌉) + 2⌈s⌉^{1/2}.
  The lemma applies because a ≥ 1e12 > z = (s/ρ)^{1/2}. For s < e^16 I use the trivial M(s) = s.
  Abel summation against f(p) = 1/p + 1/(p+2) then caps the bin contribution: the pairs can be packed toward a only at the sieve density, not all placed at a.
  - Route A (from Nicely's B(1e12), K=32 cells): **B(x0) ≤ 1.8405171034590566**, versus 1.8405175240752073 in round 1. Gain 4.206e-7 (`work_bx0_pack_A.json`).
  - Route B (from Nicely's B(2e16)): **B(x0) ≤ 1.8405120384675526**. Gain 1.349e-7 (`work_bx0_pack_B.json`).
  - The tail with finer second-order cells (c = 3e-6, 2,376,970 cells) gives T ≤ 0.4405122170333 (`work_tail.json`).
    The certificate uses the verifier's own, more conservative T ≤ 0.44051222049.

## Result (81a, unconditional upper bound; same lemma/constants as PT2018 + Rex2026)
- **Route A: B < 2.2810294.** Certified sum 2.28102932395 = 1.84051710346 + 0.44051222049.
  Data dependencies are the same as PT2018/Rex2026: the Oliveira e Silva π₂ tables and Nicely's B(1e12) interval, as cited by PT.
- **Route B: B < 2.2810243.** Certified sum 2.28102425896. This route also uses Nicely's B(2e16) from the page's [N2010] row.
- Both beat the live printed **2.28105** and the certified **2.2810409776**. The margins are about 1.17e-5 (A) and 1.67e-5 (B).
- Compared with round 1's candidate (2.28103, certified sum 2.2810297451): the new in-bin packing step lowers the certified sum by about 4.2e-7.
  The verifier's NC12 shows that without the packing step the certified sum (2.2810297446) does not support the new claim.

## Verification (`verify_win.py`, standalone; no code shared with `src/`; transcript `verify_transcript.txt`)
- Command: `/usr/bin/time -v timeout 180 nice -n 10 python3 verify_win.py .`. Exit 0, **wall time 35.3 s**, max RSS 81 MB.
- The verifier has its own implementation of the packed bound. It uses a uniform grid s_j = j·w/500 per bin width with a precomputed Arb (320-bit) M.
  The bound is computed as m₁f(a) + Σ(m_{j+1}−m_j)f(a+s_j), with all terms nonnegative and m made monotone by a right-to-left running minimum.
  It runs in float64 with a 1e-12 relative and 1e-12 absolute slack. It recomputes route A as B(x0) ≤ 1.8405171030638836,
  which is below the solver's 1.84051710346, and route B as 1.8405120372865353.
  The tail is recomputed in Arb with second-order cells: T ≤ 0.44051222048963706 (667,150 cells).
- Verbatim main lines:
  `route A (PT dependencies): {"B_x0": [1.8405035410117359, 1.8405171030638836], "T_upper": 0.44051222048963706, "cells": 667150, "total": 2.28102932395, "claim": "2.2810294"}`
  `route B (Nicely B(2e16)): {"B_x0": [1.8405088281448767, 1.8405120372865353], "T_upper": 0.44051222048963706, "cells": 667150, "total": 2.28102425896, "claim": "2.2810243"}`
- Sanity checks:
  - The verifier's own sieve gives π₂(1e7) = 58980, matching the table.
  - Tables combined with the verifier's own sieve bracket Nicely's B(1e12) and B(2e16).
  - The table sha256 checksums match (`data/SHA256SUMS`, 16/16 OK).
  - π₂(x0) = 3023463123235320.
- **12/12 negative controls rejected**:
  1. overclaim 2.2810293
  2. B(x0) replaced by 1.840503
  3. T set to the rigorous lower bound
  4. π₂(3e18)+1e13
  5. bit-flipped 2d14 file
  6. π₂(x0)+1
  7. coarse first-order quadrature
  8. conjectural A6 = 9.27436
  9. Rex2026 baseline (claim equal to the live certified value)
  10. route B with understated B(2e16)
  11. B(x0) claimed 1.8405171030, just below the recomputed packed bound
  12. in-bin packing dropped (gives 2.2810297446, which fails the claim)

## Caveats / honest assessment
- The improvement over round 1's unmerged candidate is tiny (4.2e-7). The step is structurally new, but it is still a refinement of the same PT/Rex argument.
  The main win over the live page (about 1.2e-5) is mostly round 1's tighter enclosures. Any meaningful further progress needs better sieve constants (ρ, A6/A7) or exact π₂ data beyond 4e18.
- The in-bin step uses PT Lemma 2 on intervals (a, a+s] with a > z, exactly as Rex2026 does on (x0, t]. It inherits the asterisked status of that shifted application.
  The live page's maintainer note accepts that application for Rex2026.
- Lemma 2 is used only for s ≥ e^16, the same threshold Rex used.
- Route B relies on Nicely's B(2e16), which can no longer be checked online. Route A is the one to promote.
- No Lean work. 97a was not attempted.

## Artifacts
`cert.json`, `verify_win.py`, `verify_transcript.txt`, `src/bx0_pack.py`, `src/solve_tail.py`,
`work_bx0_pack_A.json`, `work_bx0_pack_B.json`, `work_tail.json`, `data/` (π₂ tables + SHA256SUMS, 2.0 MB), `live/`.

STATUS: CANDIDATE_WIN
