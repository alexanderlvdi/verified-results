# AUDIT — tao_86a_47a_hl_poly round 3 (86a lower bound claim C86 >= 450556169/250000000 = 1.802224676)

(Written incrementally.)

## Step 1 — artifacts read
- `../VERDICT.md`, `../cert/final.cert` (SSSH1 format: 14 monic base polys + weights + root brackets, 8680 dyadic nodes, 8678 hat masses), `../cert/final.json` (target, 5 extra polys + weights), `../cert/fs_engine.py`, `../cert/run_engine.py`.
- My verifier ignores the solver's root brackets and its interval engine entirely.

## Step 2 — independent verifier `audit_verify.py` (own code, zero shared code with solver)
Criterion re-derived (no code reused): for a limit measure mu of conjugate distributions (support in [0,inf)),
I(mu) >= 0 (discriminant), int log|Q| dmu >= 0 (resultant, minimal poly monic), and -I(mu - g/s) >= 0 (log-energy
positive definite on mass-zero measures) give 2 int U_g dmu >= I(g)/s; hence if
F(x) = x + I(g)/s - 2U_g(x) - sum w_Q log|Q(x)| >= T on [0,inf) then int x dmu >= T. Non-compactness technicalities
are taken from the published lemma (Tomar Lemma 2.1 / K2026), as the solver did.

Implementation: my own parser (root brackets ignored; all 80 roots recomputed with flint acb at 300 bits, realness
confirmed by exact rational sign change); exact rational hat heights/slope-jumps (sum c = 0 and trapezoid mass = s
asserted exactly); I(g) = 2 sum_{k<l} c_k c_l (d^4(log d - 25/12)/24) over 19.2M pairs in binary128;
tail x>=8 via |x-z|<=x, U_g <= s log x, beta<8; cover of [0,8] by my own hierarchical Taylor scheme (degree 40,
geometric tail bounds, sign-aware quadratic bounds for knots within 4h, constant bounds for roots within 4h),
binary128 with additive slack 1e-16 per panel.
Caveat: binary128 floating point + slack, not Arb ball arithmetic (rounding bound ~1e-18 << margin 8e-14).

### Result on the claimed certificate (`full_run.log`, 12.6 s wall)
- static: 19 polys primitive & irreducible (flint), all weights > 0, masses >= 0, sum(masses) == declared, target > SOTA by 8.94e-9.
- I(g)/s = -5.1252652223597379e-08 (solver's Arb value -5.12526522235973968937e-8: agree to ~2e-24).
- tail: beta = 2.722890 < 8, F - T >= 0.5357 on [8,inf).
- **[0,8] covered with 22540 panels; min certified margin 8.33e-14 (near x = 3.5139). RESULT: PASS.**

## Step 3 — planted negative controls (`make_nc.py`, `nc_run.log`, 36.5 s wall total)
| Control | Mutation | Outcome of my verifier |
|---|---|---|
| NC1 | target raised to 1.80222467620 (+2e-10) | REJECT — cover found F(0.24927) below target by 3.28e-12 |
| NC1b | target = SOTA 90111233353/50000000000 | REJECT (static: does not beat SOTA) |
| NC2 | base weight of (x-1) increased by 1e-8 (format-valid) | REJECT — F(2.2439) below target by 1.14e-9 |
| NC3 | off-by-one: hat masses shifted by one index (sum unchanged) | REJECT — F(0.625) below target by 6.3e-4 |
| NC4 | one hat mass x1.001, declared sum not updated | REJECT (static: mass sum mismatch) |
| NC5 | same mass tamper, declared sum updated consistently | REJECT — F(1.625) below target by 5.7e-8 |
| NC6 | extra polynomial replaced by reducible (x-2)(x-3) | REJECT (static: reducible) |
| NC7 | extra polynomial coefficient tampered (-11x+1 -> -11x+2) | REJECT (static: the result happens to be reducible) |
All 8 corrupted inputs rejected; four of them (NC1, NC2, NC3, NC5) pass every static check and are caught only by the inequality cover.

Sharpness probe (`sharp_run.log`): at target 1.80222467610 (+1e-10) the certificate still PASSES (min margin 1.6e-16). At +2e-10 it FAILS (NC1).
So the certificate's true min F is in (1.80222467610, 1.80222467620). This is consistent with the solver's bracket. The claimed 1.80222467600 holds with about 1e-10 of room.

## Step 4 — literature / priority
- The live teorth/optimizationproblems `constants/86a.md` (re-fetched by me) lists as the best lower bounds:
  - 1.80203 [OSS25], published (Math. Comp. 2025).
  - 1.80220 [Gir2026], arXiv:2609.29298.
  - 1.802224664* [K2026].
  - **1.80222466706* [FS2026] = 90111233353/50000000000**, the current record (asterisked = not yet independently replayed).
- Open PRs, re-fetched: 14. None concerns 86a (the only keyword hit was #569, a 22c trefoil PR).
- WebSearch found no published bound above 1.80220 (peer-reviewed: 1.80203, OSS25).
- The claim 450556169/250000000 = 1.802224676 beats:
  - the live recorded value (FS2026) by 8.94e-9;
  - the best published or arXiv value (Gir2026, 1.80220) by 2.5e-5.
- It is a small increment that reuses the K2026/FS2026 certificate structure: the same 14 base and 5 extra polynomials, with only the hat masses and weights re-optimised. Novelty is numerical, not methodological. Like FS2026, it rests on the published criterion (Tomar Lemma 2.1 / K2026).

## Conclusion
- I independently reproduced F(x) >= 450556169/250000000 on [0, inf) for the saved certificate. My verifier shares no code with the solver: own parser, own roots, own energy computation, own tail argument, own hierarchical cover.
- Caveat: my arithmetic is binary128 plus explicit slack (bound ~1e-18), not Arb balls. The certified margin is 8.3e-14 at the target, and there is about 1e-10 of room overall.
- My verifier rejects all 8 planted invalid controls.
- The value beats the live recorded record 1.80222466706 [FS2026]. It is not a peer-reviewed world record: the 86a table's records here are asterisked, community-certified entries.

AUDIT_VERDICT: PROMOTE
