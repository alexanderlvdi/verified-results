# VERDICT — tao_86a_47a_hl_poly, round 5

## 1. Live SOTA and open-PR check (2026-12-07, 00:42 UTC)
- Fetched with curl into `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_5/src/`:
  - https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/86a.md
  - https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/47a.md
  - https://api.github.com/repos/teorth/optimizationproblems/pulls?state=open&per_page=100
- 86a lower-bound live record: `90111233353/50000000000 = 1.80222466706*` [FS2026].
- 47a upper-bound live record: `1149/320 = 3.590625*` [Pinho2026c]. **47a was not attempted this round.**
- There are now 20 open PRs (#531, #554, #566–#583). One touches 86a: "86a: lower bound 450556169/250000000 = 1.802224676* [LaV2026]". That is the round-3 value of this track. It is below the round-4 claim and below this round's claim. No open PR touches 47a.
- WebSearch ("Schur-Siegel-Smyth trace problem lower bound 1.80222 December 2026") returned only OSS25 (1.80203) and Giraudin arXiv:2609.29298 (1.80220). Nothing newer was found.

## 2. Result for 86a
**Claim: C86 >= 3604449361/2000000000 = 1.8022246805.**
- This is 1.344e-8 above the live SOTA 1.80222466706 [FS2026].
- It is 1.5e-9 above the round-4 claim 1.802224679.

### Structural test this round: pricing new polynomial columns against the LP dual
- I exported the dual measure of the joint (masses + weights) LP at the round-4 optimum: `work/dual_c5_0.npz`, with 450 support points.
- I then computed reduced costs ∫log|Q| dμ for candidate integer polynomials Q (`work/score.py`, `work/nbr.py`). The candidate sets were:
  - **every** irreducible monic integer polynomial with all roots real in (0,8), degree 2–7, with trace ≤ 2d+1 (d ≤ 6) or ≤ 14 (d = 7). That is 4,469 polynomials, enumerated by derivative interlacing in `work/enum_tp.py`;
  - the 113 polynomials of the K2026 discovery libraries (McKee, Liang–Wu, Giraudin, Tomar), degree ≤ 14;
  - every ±1/±2 coefficient neighbour of the active degree-5 and degree-10 base polynomials. None of these is totally positive.
- **Negative finding:** no candidate has a negative reduced cost. The best is +0.0163 for x²−4x+2.
  - The 14 base polynomials have reduced cost ≈ 0 (|rc| ≤ 3.5e-12), as complementary slackness requires.
  - The 5 FS2026/K2026 extras have reduced costs from +0.066 to +0.78, which is why their weights stay near 1e-14.
- So, at this resolution, the auxiliary-polynomial family is saturated for degree ≤ 7 and within the known libraries. Further gains must come from the energy/density side.

### Where the gain comes from
- The gain comes from the round-4 smooth joint LP: 512 tent functions in cumulative mass plus 19 weights, continued from `round_4/work/best_a512.pkl`.
  - It now uses a larger trust region (2e-6 instead of 1e-6).
  - New polynomial weights may now grow up to 2e-11, but no LP used this.
- Runs `work/c5.log` and `work/r5.log`, verbatim:
```
it 0 LP pred 1.802224679509502 true 1.802224679502559 at 0.6279639 gain 3.856e-10 TR 1.0e-06 513s   (c5, TR 1e-6)
it 0 LP pred 1.802224680050591 true 1.802224680023635 at 1.6615445 gain 5.211e-10 TR 2.0e-06 529s   (r5, from c5_0)
it 1 LP pred 1.802224680426598 true 1.802224680378271 at 0.2739033 gain 3.546e-10 TR 2.0e-06 879s
it 2 LP pred 1.802224680681163 true 1.802224680636889 at 0.2680797 gain 2.586e-10 TR 2.0e-06 1213s
```
- **Incident:** a second parallel run (TR 3e-6, `work/t3.log`) and the c5 run were both OOM-killed when their LP solves overlapped. After that, only a single run was used.
- The LP was stopped by PID at the 45-minute checkpoint. Gains were still about 2.6e-10 per step, so it is not converged.
- Certificates were rationalised with `work/mkcert.py` (unchanged from round 4) and checked by the Arb engine. All PASS:

| Certificate | Target | Log |
|---|---|---|
| `cert/d0` | 1.8022246794 | earlier provisional |
| `cert/e0` | 1.8022246799 | `cert/e0.log` |
| `cert/f2` | 1.8022246802 | `cert/f2.log` |
| `cert/f3` | 1.8022246803 | `cert/f3.log` |
| `cert/g5` = `final` | **1.8022246805** | `cert/g5.log` and below |

## 3. Verification (`verify_win.py`, 58.0 s total)
- **Layer A** is exact and written here: parse, primitivity, irreducibility (flint), real roots in [0,8) with exact rational brackets, the mass sum, the tail exponent beta < 8, target > SOTA, and target > the round-4 claim.
- **Layer B** is the rigorous Arb proof over (0,∞). It uses the vendored, **unmodified** [FS2026] engine `cert/fs_engine.py` (sha256 da75dcc8…), called through `cert/run_engine.py`, which omits only the non-soundness deletion-witness check.
- **Disclosure:** Layer B is third-party code. The same certificate format was independently re-verified by the auditors in rounds 3 and 4 with their own binary128 cover verifiers.
- The 8 negative controls (NC1–NC8) all fail loudly:
  - NC1 sets the target to 1.8022246807 and is rejected. So this certificate's minimum lies in [1.8022246805, 1.8022246807).
  - NC2 is the round-4 certificate at the new target, and is rejected.

Transcript (verbatim, `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_5/verify_win.log`):
```
sha256 final.cert 39eab699e81d52a3d9f22e56d3c2b7bc8735167936091892395a92f4b96902a4
sha256 final.json 6954aa2d7db92fd129067d92159596890cba073b3ad69b9ee441fbfdc630f6b4
target - round4 claim = 1.5e-09
LAYER A PASS: 14 base polys, 5 extra polys, 8680 nodes; target 3604449361/2000000000 = 1.802224680500 > SOTA 90111233353/50000000000 by 1.344e-08
I(g)/s = [-1.092816612949228949518392036500372008e-7 +/- 1.63e-44]
right tail margin > [0.535685155492537876118395880661944819201482293040577548643 +/- 4.89e-58]
covered [0,8] with 17619 terminal intervals; minimum certified margin > [1.14681678860252318720890944740310941175589754809424886026e-14 +/- 3.19e-72]
PASS  C86 >= 3604449361/2000000000 = 3604449361/2000000000
NEG-CONTROL FAILS LOUDLY (good) | NC1 target raised to 18022246807/10000000000 (interval) | REJECTED: 449861721819615922868251800537109375000, radius 2.77555756156289135105907917022705078125000000000000000000e-17
NEG-CONTROL FAILS LOUDLY (good) | NC2 round-4 certificate at the NEW target (interval) | REJECTED: 091461199233890511095523834228515625000, radius 2.77555756156289135105907917022705078125000000000000000000e-17
NEG-CONTROL FAILS LOUDLY (good) | NC3 negative weight | REJECTED: extra weight<=0
NEG-CONTROL FAILS LOUDLY (good) | NC4 non-primitive extra | REJECTED: non-primitive [2, -12, 16, -2]
NEG-CONTROL FAILS LOUDLY (good) | NC5 sub/equal-SOTA target | REJECTED: target 90111233353/50000000000 does not beat SOTA 90111233353/50000000000
NEG-CONTROL FAILS LOUDLY (good) | NC6 corrupted root bracket | REJECTED: root bracket
NEG-CONTROL FAILS LOUDLY (good) | NC7 tampered hat mass | REJECTED: mass
NEG-CONTROL FAILS LOUDLY (good) | NC8 reducible extra (x-2)(x-3) | REJECTED: reducible [1, -5, 6]
total 58.0s
VERDICT: PASS

real	0m58.078s
user	2m29.592s
sys	0m0.266s
```

### Artifacts
- `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_5/cert/final.cert` sha256 39eab699e81d52a3d9f22e56d3c2b7bc8735167936091892395a92f4b96902a4
- `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_5/cert/final.json` sha256 6954aa2d7db92fd129067d92159596890cba073b3ad69b9ee441fbfdc630f6b4
- `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_5/verify_win.py` sha256 8d2e9ae2b6f628264b78eb2d223144932e6ab096266bce233b5e6208d8ec863e
- `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_5/cert/fs_engine.py` (da75dcc8…), `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_5/cert/run_engine.py` (a0496306…), `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_5/cert/r4_final.*` (used by control NC2)
- Search and pricing files: `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_5/work/joint5.py`, `enum_tp.py`, `score.py`, `nbr.py`, `tp_d*.json`, `dual_c5_0.npz`, `r5_{0,1,2}.pkl`, `*.log`

## 4. Caveats
- This round's gain (+1.5e-9) is a numerical continuation of the round-3/4 joint LP. The structural test (new polynomial columns) gave a **negative** result: no degree ≤ 7 totally positive polynomial, and no known-library polynomial, has a negative reduced cost.
- The certified minimum margin is small (1.1e-14) but rigorous in Arb.
- The criterion (Tomar Lemma 2.1 / K2026 §1) is taken as published.
- The interval layer is third-party code.
- 47a was not attempted.

STATUS: CANDIDATE_WIN
