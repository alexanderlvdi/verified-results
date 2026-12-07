# VERDICT — tao_86a_47a_hl_poly, round 3

## 1. Live SOTA and open-PR check (2026-12-06, 22:50 UTC)
- Fetched with curl into `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_3/src/`:
  - https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/86a.md
  - https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/47a.md
  - https://api.github.com/repos/teorth/optimizationproblems/pulls?state=open&per_page=100
- 86a LB live record: `90111233353/50000000000 = 1.80222466706*` [FS2026]. The round-1 claim of 1.80222466721 is not upstream.
- 47a UB live record: `1149/320 = 3.590625*` [Pinho2026c]. 47a was **not attempted**.
- There are 14 open PRs (#531, #554, #566–#577). None touches 86a or 47a.
- WebSearch "Schur-Siegel-Smyth trace problem lower bound 1.80222 December 2026" found nothing beyond Giraudin arXiv:2609.29298 (1.80220).

## 2. Result for 86a
**Claim: C86 >= 450556169/250000000 = 1.80222467600.**
- This is 8.94e-9 above the live SOTA 1.80222466706.
- It is 8.79e-9 above the round-1 claim 1.80222466721.

### Diagnosis of the round-2 failure (the structural fix)
- The round-2 joint LP scaled the hat masses with a **piecewise-constant** factor over 256 bins.
- Its Arb-detected wells sit exactly at bin boundaries:

  | Well x | Nearest bin-boundary hat centre |
  |---|---|
  | 1.32088 | 1.320875 |
  | 1.3216484 | 1.321625 |
  | 2.11019 | 2.1101875 |

  This was measured by `/tmp/chk.py` on `round_2/work/best_256.pkl`.
- A jump in the scale factor creates a kink in the density g. The kink puts an x·log x feature into the potential, which the float grid did not resolve.

### Method this round (`work/joint4.py`)
- **Basis:** mass scaling is now **continuous piecewise-linear**: rho_j -> rho_j (1 + sum_b phi_b(u_j) d_b), where phi_b are K tent functions in the cumulative-mass coordinate u. The hat density therefore picks up no new kinks of jump size.
- **Variables:** these K tent coefficients, solved jointly with the 19 polynomial weights.
- **LP:** a trust-region linearised LP (|d_b| <= 1e-6, weights within ±50% per step) on every grid point within 3e-8 of the minimum.
- **Evaluation grid:** 80k uniform points, plus all nodes and the 1/4, 1/2 and 3/4 points between consecutive nodes, with local-minimum refinement.
- **Model accuracy:** float prediction and re-evaluation now agree to within 3e-11.

Search log (`work/search_summary.log`, verbatim):
```
work/j4_k128.log:start min 1.8022246672727142 at 0.47595712532286905 132.05875420570374
work/j4_k128.log:it 0 LP pred 1.802224668092317 true 1.802224668079602 at 0.5019307 gain 8.069e-10 TR 1.0e-06 327s
work/j4_k128.log:it 1 LP pred 1.802224668396868 true 1.802224668387878 at 0.1034566 gain 3.083e-10 TR 1.0e-06 513s
work/j4_k128.log:it 2 LP pred 1.802224668553980 true 1.802224668549916 at 2.9660296 gain 1.620e-10 TR 1.0e-06 696s
work/j4_k128b.log:start min 1.8022246685499157 at 2.966029574853267 142.3558692932129
work/j4_k128b.log:it 0 LP pred 1.802224668635682 true 1.802224668632725 at 1.6540764 gain 8.281e-11 TR 1.0e-06 328s
work/j4_k128b.log:it 1 LP pred 1.802224668685593 true 1.802224668681356 at 0.0685286 gain 4.863e-11 TR 1.0e-06 520s
work/j4_k128b.log:it 2 LP pred 1.802224668689675 true 1.802224668685326 at 0.0685257 gain 3.970e-12 TR 1.0e-06 707s
work/j4_k256.log:start min 1.8022246672727142 at 0.47595712532286905 155.98797631263733
work/j4_k256.log:it 0 LP pred 1.802224673112764 true 1.802224663733158 at 1.5055168 gain -3.540e-09 TR 3.0e-06 369s
work/j4_k256.log:it 1 LP pred 1.802224670285770 true 1.802224670257790 at 0.1224783 gain 2.985e-09 TR 1.0e-06 562s
work/j4_k512.log:start min 1.8022246685499157 at 2.966029574853267 158.65585327148438
work/j4_k512.log:it 0 LP pred 1.802224672595357 true 1.802224672535469 at 0.1224682 gain 3.986e-09 TR 1.0e-06 416s
work/j4_k512.log:it 1 LP pred 1.802224674870132 true 1.802224674843447 at 0.0912293 gain 2.308e-09 TR 1.0e-06 703s
work/j4_k512.log:it 2 LP pred 1.802224676180175 true 1.802224676159676 at 0.2699751 gain 1.316e-09 TR 1.0e-06 1008s
```
- **K=128** saturated near 1.8022246687.
- **K=512**, started from the K=128 iteration-2 state, gained 4.0e-9, then 2.3e-9, then 1.3e-9 per step and had not saturated when it was stopped at the checkpoint.
- **K=1024** exited silently after building its columns (no traceback in the log). Running out of memory in the 35k×1043 LP is a possible cause, but this was not checked.

### Rationalisation and certificates
- Masses are rationalised by `work/mkcert.py` as old·(1+k/10^13) relative to the round-1 masses. Weights are rounded to multiples of 10^-22.
- Every intermediate certificate was run through the interval engine (outputs above, all PASS):

| Certificate | Target |
|---|---|
| c128_it0 | 1.80222466800 |
| c128_it1 | 1.80222466830, also 1.80222466837 |
| c128_it2 | 1.80222466850 |
| c128_b1 | 1.80222466862 |
| c512_0 | 1.80222467240 |
| c512_1 | 1.80222467470 |
| c512_2 = final | 1.80222467600 |

- The certificate has the same 14 base polynomials and 5 extra polynomials as round 1. Only the hat masses and weights changed.
- The LP shrank the extra-polynomial weights about 64×. For example, 5x^4-21x^3+27x^2-11x+1 now has weight 7/12800000000000.

## 3. Verification (`verify_win.py`, 62.5 s total)
- **Layer A** (exact, written here): parsing, primitivity, irreducibility (flint), total reality and root location, exact root brackets, mass sum, the tail exponent beta < 8, target > SOTA, and target > round 1.
- **Layer B** (rigorous Arb interval proof over (0,∞)): the vendored, **unmodified** [FS2026] engine `cert/fs_engine.py` (sha256 da75dcc8…), called through `cert/run_engine.py`. The wrapper omits only the engine's "deletion witness" check, which asserts that the extras are needed and is not a soundness condition.
- **Disclosure:** Layer B is third-party code, not independent of FS2026.

Transcript (verbatim, `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_3/verify_win.log`):
```
sha256 final.cert 5919887667d8e2507b1664559a94ea924be1f5b217cb3a45208949757965976d
sha256 final.json de6a7c7db84357d7749ec2c210afbcea3e31f10761c51820f830cbe5a9588d6d
target - round1 claim = 8.79e-09
LAYER A PASS: 14 base polys, 5 extra polys, 8680 nodes; target 450556169/250000000 = 1.802224676000 > SOTA 90111233353/50000000000 by 8.940e-09
I(g)/s = [-5.12526522235973968936882061359228811e-8 +/- 1.38e-44]
right tail margin > [0.535685104443811437366675032971396582899627578160960517507 +/- 2.10e-58]
covered [0,8] with 16259 terminal intervals; minimum certified margin > [4.23387707100907346333317505968457590103783121691641508398e-13 +/- 3.52e-71]
PASS  C86 >= 450556169/250000000 = 1.80222467600
NEG-CONTROL FAILS LOUDLY (good) | NC1 target raised to 1.80222467620 (interval) | REJECTED: 967697864645742811262607574462890625000, radius 2.77555756156289135105907917022705078125000000000000000000e-17
NEG-CONTROL FAILS LOUDLY (good) | NC2 round-2 joint-density candidate at 1.80222467 (interval) | REJECTED: 113251569502608617767691612243652343750, radius 2.77555756156289135105907917022705078125000000000000000000e-17
NEG-CONTROL FAILS LOUDLY (good) | NC3 negative weight | REJECTED: extra weight<=0
NEG-CONTROL FAILS LOUDLY (good) | NC4 non-primitive extra | REJECTED: non-primitive [2, -12, 16, -2]
NEG-CONTROL FAILS LOUDLY (good) | NC5 sub/equal-SOTA target | REJECTED: target 90111233353/50000000000 does not beat SOTA 90111233353/50000000000
NEG-CONTROL FAILS LOUDLY (good) | NC6 corrupted root bracket | REJECTED: root bracket
NEG-CONTROL FAILS LOUDLY (good) | NC7 tampered hat mass | REJECTED: mass
NEG-CONTROL FAILS LOUDLY (good) | NC8 reducible extra (x-2)(x-3) | REJECTED: reducible [1, -5, 6]
total 62.5s
VERDICT: PASS

real	1m2.565s
user	2m51.907s
sys	0m0.334s
```
- NC1 fails at 1.80222467620. This brackets the true minimum of this certificate's F between 1.80222467600 and 1.80222467620.
- NC2 is the round-2 piecewise-constant-bin candidate at 1.80222467, which fails.

### Artifacts
- `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_3/cert/final.cert`, sha256 5919887667d8e2507b1664559a94ea924be1f5b217cb3a45208949757965976d
- `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_3/cert/final.json`, sha256 de6a7c7db84357d7749ec2c210afbcea3e31f10761c51820f830cbe5a9588d6d
- `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_3/verify_win.py`, `verify_win.log`, `nc/`
- `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_3/cert/fs_engine.py` and `cert/run_engine.py`
- Search: `work/joint4.py`, `work/mkcert.py`, `work/*.pkl`, `work/j4_*.log`

## 4. Caveats
- The certified minimum margin is small (4.2e-13), but it is rigorous in Arb.
- The criterion (Tomar Lemma 2.1 / K2026 §1) is taken as published.
- The interval layer is third-party, as stated in section 3.
- The K=512 search had not converged, so further gains are likely.
- 47a was not attempted.

STATUS: CANDIDATE_WIN
