# VERDICT — tao_82a_zhang_zagier, round 1

## 1. Live SOTA and open-PR check (19:45:00 UTC, 2026-12-06)
- Source: `https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/82a.md` (copy saved as `82a_live.md`).
  - Upper bound: **0.2518731\*** [Son2026b]. Its own certified Arb value is 0.25187302438384557.
  - Lower bound: **0.24983225\*** [Son2026a].
- Open PRs: `https://api.github.com/repos/teorth/optimizationproblems/pulls?state=open&per_page=100` returned 11 open PRs (saved as `prs.json`). None touches 82a: they are #574 91a, #573 9a, #572 4c, #571 98a, #570 5b, #569/#568/#567/#554 22x, #566 97a, #531 71a.
- I did not run the WebSearch step. The only literature I used is what the live page cites.

## 2. Result: upper bound (Doche limit-point construction)
**Certified: C_82a ≤ B_ub = 0.2518728823720683 < 0.2518731 = 2518731/10^7.**
- Margin below the printed SOTA: 2.18e-7.
- Margin below [Son2026b]'s own certified value 0.25187302438: 1.42e-7.

Method:
- I started from the [Son2026b] certificate (Zenodo 10.5281/zenodo.24651446; zip SHA-256 `5120f26e…b505` matched): 5 monic degree-112 denominators and 19 numerators.
- I rebuilt the Doche bound evaluator and the joint LP (HiGHS, grid N up to 100000). Re-solving the LP on Son's own factors gives 0.25187301, so Son's weights were already essentially optimal.
- My own dual-weighted LLL numerator search found no columns with negative reduced cost in the time available.
- **What made the gain:** I added the public numerator libraries of [Pin26c] (rpinho/math-certificates@1941674, `c82/degree104-joint/certificate.json`) and [Pat26f] (vidigoat/optimization-records@e3bae2e, `tao/certificates/c82/v6/certificate.json`) to the column pool and re-solved the LP. Two [Pat26f] numerators came in with positive weight: `N82r10_1bbacf8ab38a` (degree 42) and `n11_10_6` (degree 20).
- Final certificate (`certificate.json`):
  - The same 5 [Son2026b] denominators, with new multiplicities 3277949, 3130298, 440367, 1809926, 270032, so D = 1000000064.
  - 21 numerators: 19 from Son plus the 2 from Pat26f, with exponents q_num/2^20.
  - deg A / D = 0.91296.
- **Credit:** this is a recombination plus LP re-optimisation of published factors (Son2026b denominators and numerators, two Pat26f numerators). I found no new polynomials.

Verifier (`verify_win.py`). It was written from scratch and imports nothing from the search code (`work/lib.py`, `work/lp.py`).
- **H1–H3, checked exactly:** monic denominators; deg A < D using `Fraction`; gcd(S_i, R_j) = 1 via flint `fmpz_poly.gcd`.
- **Mahler part:** Arb at 512 bits, using certified `complex_roots` of R_j(z − z²) and upper bounds of log max(1, |z|). Result: 0.2518665528532374.
- **Integral (1/π)∫_0^π max(0, g):** 113,556 dyadic panels, maximum level 24.
  - On each panel, |w − w_c| ≤ 3h.
  - Root balls come from Arb `complex_roots` at 640 bits.
  - Distance bounds use IEEE + − × √ with explicit relative inflation (8u, 4u).
  - Products of distances use exact `frexp` splitting with a (1 ± 2^-44) factor.
  - Every logarithm and weighted sum is in Arb at 128 bits.
  - Each positive panel contributes w·max(0, g_up)/π.
  - Result: integral ≤ 6.329518830897621e-06.
- A float64 cross-check (`verify_float_crosscheck.py`) gives B = 0.2518728823725146, agreeing to about 4e-13.

## 3. Verification transcript
Command: `python3 run_all_checks.py`, saved in `checks_transcript.txt`; it ran in 83.4 s, under the 120 s limit. Output, verbatim apart from per-level progress lines:
```
MAIN {"D": 1000000064, "degA_over_D": 0.9129611801663793, "mahler_ub": 0.2518665528532374, "integral_ub": 6.329518830897621e-06, "B_ub": 0.2518728823720683, "stats": {"zero": 7636, "pos": 51190, "panels": 113556, "max_level": 24}, "target": "2518731/10000000", "B_lt_target": true}
MAIN also below Son2026b certified value 0.25187302438384557: True
CONTROL 1 non-monic denominator -> REJECTED (H1 fail: denominator SP_d112_e85_q55_s101_a52b49_p_d0 not monic)
CONTROL 2 numerator exponents x1.1 (deg A >= D) -> REJECTED (H2 fail: deg A >= D)
CONTROL 3 numerator sharing factor with R_1 -> REJECTED (H3 fail: gcd(R1copy,SP_d112_e85_q55_s101_a52b49_p_d0) nontrivial)
CONTROL 4 zero exponent -> REJECTED (q must be >0)
CONTROL 5 wrong D -> REJECTED (D mismatch 1000000064 vs 1000000176)
CONTROL 6 sub-true target 0.2518728 (reuses main enclosure) -> REJECTED (certified B_ub=0.251872882372 is not < 314841/1250000)
CONTROL 7 drop the 2 new (pat_) numerators, target 0.2518729 -> REJECTED (cannot certify: partial integral upper bound 2.516881e-05 already >= budget target-mahler 6.347147e-06)
controls rejected: 7/7
TOTAL TIME 83.4s
```
Standalone run: `python3 verify_win.py certificate.json 2518731/10000000` gives the same B_ub = 0.2518728823720683 in 30.0 s.

Artifacts (absolute paths, SHA-256):
- `/home/ubuntu/fable-daemon/runs/tao_82a_zhang_zagier/round_1/certificate.json` — e612bc5132f90ce29ffa6061b8303c38749be0d9cb060290414a72f28c1f4998
- `/home/ubuntu/fable-daemon/runs/tao_82a_zhang_zagier/round_1/verify_win.py` — 58150a9b0c5699f0b24ef820d7e00bb92d3780d8996c0ec3230f669cd59721a5
- `/home/ubuntu/fable-daemon/runs/tao_82a_zhang_zagier/round_1/run_all_checks.py` — 2c1bfb1f09f873bcc905330186c2692f5a4899a3772afccbedc57fd931f06e99
- Search code: `work/` (`lib.py`, `lp.py`, `search.py`, `union.py`, `make_cert.py`). Downloads: `dl/`.

## 4. Caveats
- The gain is small (1.4e-7 below the actual Son2026b value) and comes from recombining existing factors.
- The verifier and the search were written by the same agent. They share no code, but no third party has replayed this.
- The integral enclosure relies on IEEE-754 correct rounding of + − × √ and on Arb's root and log enclosures. Doche's theorem is cited, not re-derived.
- The lower bound was not attempted.

STATUS: CANDIDATE_WIN
