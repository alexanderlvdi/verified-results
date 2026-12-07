# AUDIT — tao_86a_47a_hl_poly round 5 (claim: C86 >= 3604449361/2000000000 = 1.8022246805)
(written incrementally)

## Step 1 — artifacts
- Read ../VERDICT.md, ../cert/final.cert (identical to g5.cert), ../cert/final.json, fs_engine.py (format only).
- sha256 final.cert 39eab699…02a4, final.json 6954aa2d…b6f4 (match VERDICT).
- 14 base monic polys + 5 extra integer polys, 8680 dyadic nodes, 8678 hat masses, target 1.8022246805.

## Step 2 — independent verifier `audit_verify.py` (own code, nothing imported from solver)
- Exact Fraction parse; hat heights/slope jumps c_k recomputed; exact checks Σc=0, Σc·e=0, Σc·e²=2s, masses>=0, declared sum, T>SOTA.
- Roots of all 19 polys recomputed (mpmath 80 digits), each certified real+simple by exact rational sign change on 2e-45 brackets; all in [0,8) (solver brackets ignored).
- I(g)=2Σ_{k<l} c_k c_l H(e_l-e_k), H=t^4(log|t|-25/12)/24, in binary128 with rounding bound.
- Tail x>=8: beta=2s+Σw·deg<8, F-T >= 8-beta·log8+C-Σw_P log|lead_P|-T.
- Cover of [0,8]: own hierarchical scheme (far sources |d|>6h Taylor order 30 with geometric tail debit, exact dyadic recentering; near roots constant bound; near knots 2nd-order with rigorous 3rd-derivative or integral-remainder bound; quadratic exact min; binary128 + 1e-30 relative slack).
### Result on claimed certificate (run_final.log)
```
static OK: 14 base, 5 extras, 8680 nodes, s=0.535258124466091, T=3604449361/2000000000=1.802224680500, T-SOTA=1.3440e-08
roots OK: 80 roots all real, simple, in [0,8)
I(g)/s = -1.092816612949228854718369017332928e-07  (rounding err <= 5.10e-18, sum|terms|=2.730e+12); 6199 knots
tail x>=8: beta=2.722890, margin 0.535685
COVER PASS on [0,8]: 22189 leaves, min certified margin 7.3254e-13 at x~4.750488281; 94.5s
RESULT: PASS  F >= 3604449361/2000000000 on (0,inf)
```
- My I(g)/s = -1.0928166129492288547e-7 agrees with solver's Arb value -1.0928166129492289495e-7 to ~1e-24 (independent computations).
- Certified min margin 7.3e-13 (mine) vs 1.1e-14 (solver's engine): different schemes, both positive.
- Direct 50-digit mpmath point evaluation of F (`audit_point.py`, no Taylor scheme): F-T = 1.81e-10 at x=4.75, 1.82e-10 at x=0.1313211, 3.7e-10 at 0.1245. The true minimum margin is ~1.8e-10, consistent with the solver's NC1 (T+2e-10 rejected).

## Step 3 — planted negative controls (`make_nc.py`, files in `nc_audit/`, log `nc_run.log`)
The cover controls were run on a local subrange to save time. A failure on any subrange is a rejection.

| Control | Mutation | Result |
|---|---|---|
| NC_A | target raised to 1.8022246808 (+3e-10) | **REJECT**: cover cannot certify near x=0.12459. Genuinely refuted: mpmath gives F(4.75) = T+1.81e-10 < T_A |
| NC_B | weight of base poly x-1 raised by 1e-8 (format-valid) | **REJECT**: F(4.75)-T ≈ -1.30e-8 |
| NC_C | off-by-one: hat masses shifted by one index (sum and moments unchanged) | **REJECT**: I(g)/s changes to -2.77e-4; F(4.75)-T ≈ -9.4e-4 |
| NC_D | largest mass ×1.001, declared sum not updated | **REJECT** (static: mass sum mismatch) |
| NC_E | target = SOTA 90111233353/50000000000 | **REJECT** (static: does not beat SOTA) |
| NC_F | one mass made negative, declared sum updated | **REJECT** (static: negative mass, needed for the tail bound) |

All 6 invalid inputs were rejected. NC_A, NC_B and NC_C pass every static check and are caught only by the energy and inequality cover.

## Step 4 — literature / priority
- On 2026-12-07 I fetched the live table teorth/optimizationproblems/constants/86a.md myself. Its lower-bound rows:
  - 1.80203 [OSS25], Math. Comp. 94 (2025), peer-reviewed;
  - 1.80220 [Gir2026], arXiv:2609.29298, replayed;
  - 1.802224664\* [K2026];
  - **1.80222466706\* [FS2026] = 90111233353/50000000000**, the best recorded value, marked with an asterisk as not independently replayed.
- WebSearch found only OSS25 and Giraudin arXiv:2609.29298. I found nothing above FS2026.
- The claim 1.8022246805 is:
  - +1.344e-8 above the best recorded (asterisked) value FS2026;
  - +2.4e-5 above the best replayed, non-asterisked value 1.80220;
  - +1.9e-4 above the peer-reviewed 1.80203.
- It is below the K2026 primal ceiling of 1.802224705451 for this polynomial family, so it is plausible.
- So it beats the community live-table record. It is an unrefereed, tiny numerical increment, not a peer-reviewed world record. It uses the same 14+5 polynomials as round 4 and FS2026; only the masses and weights were re-optimised.
- The criterion (Tomar Lemma 2.1 / K2026; I re-derived the energy, resultant and tail argument formally) is taken as published.

## Caveats
- My cover uses binary128 with an explicit 1e-30 relative rounding slack, not ball arithmetic. The certified margin is 7.3e-13, and the true margin is ~1.8e-10.
- Wall time: the main run took 95 s and the controls ~60 s, so the total slightly exceeds the 120 s target. Nothing was skipped.

## Conclusion
- I independently reproduced F(x) >= 3604449361/2000000000 on (0,∞) with my own parser, roots, energy, tail and cover.
- All 6 planted controls were rejected.
- The claim beats the live recorded record FS2026 by 1.34e-8.

AUDIT_VERDICT: PROMOTE
