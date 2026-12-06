# AUDIT — tao_97a_and_81a_transfer round 1 (81a, Brun's constant upper bound)

Claim under audit: **B < 2.28103** (route A, same data as PT2018/Rex2026), and **B < 2.281025** (route B, which also
uses Nicely's B(2e16)). The method is Rex2026's shifted Platt–Trudgian Lemma 3 with unchanged PT constants.
Only the numerical enclosures of the tail T and of B(4e18) are tighter. 97a was not attempted, so there is nothing to audit there.

## What I checked independently (`audit_verify.py`, no code shared with `../src` or `../verify_win.py`)
Run: `timeout 180 nice -n 10 python3 -u audit_verify.py ..`. Wall time **16.8 s**; transcript in `audit_run.txt`.

1. **Tail T** (python-flint arb, 200-bit). I used a different quadrature from the solver: **Chebyshev's integral inequality**.
   On each u-cell, K(u)=8C/(u(u+F)) is decreasing and w(u)=e^{2u}/(x0+e^u)^2 is increasing, so ∫Kw ≤ (1/h)∫K·∫w.
   ∫K is bounded in closed form using F ≥ F_lower(cell left end). The lower bound F_lower is nondecreasing because A7<0.
   ∫w is exact. The tail beyond e^20000 uses w≤1 and F≥F(20000). The y≤e^16 region uses N(y)≤y+1.
   Rounding terms: U(⌈y⌉)≤yK(u)+K(16) and √⌈y⌉≤√y+1. The √ term is 2π/√x0 exactly.
   F = max{0,…} as in PT (10), which I checked in `../ext/pt/pt.txt`.
   Result: **T ≤ 0.4405122255**, using 155,164 cells. With 3× finer cells I get T ≤ 0.4405122186.
   As a non-rigorous cross-check, a float trapezoid of the main integral gives 0.43945618369, against my rigorous 0.43945619348. The two are consistent.
   The solver's T ≤ 0.440512221 is reproduced: my finer run is below it. The page's own float replay gives T≈0.4405122.
2. **B(4e18)**. I parse the Oliveira e Silva tables with my own code: 130,000 checkpoints, 57,000 bins in [1e12, 4e18].
   Per-bin bounds are count·(1/(a+1)+1/(a+3)), summed in exact scaled-integer arithmetic.
   Route A gives B(x0) ∈ [1.8405035410, **1.8405175241**]. Route B gives B(x0) ≤ 1.8405121734. Both match the solver.
   Integrity checks on the tables:
   - entries are monotone and duplicates agree;
   - π2(10^n) matches OEIS A007508 for n = 7..18;
   - π2(4e18) = 3023463123235320 (PT Lemma 5);
   - my own numpy sieve gives π2(1e8) = 440312;
   - a Hardy–Littlewood plausibility check passes: |π2 − 2C₂li₂| ≤ 0.03·√x·log x, with a worst real value of 0.0063.
   The data files are byte-identical to `../ext/tos/` and match `SHA256SUMS`, 16/16. Both are the solver's downloads,
   so this is not independent provenance.
   I also checked the external inputs for consistency. My sieve B(1e8) plus the table bins bracket B(1e12) in [1.80658274, 1.80660210],
   which contains Nicely's [1.8065924, 1.8065925]. Nicely's B(2e16) lies inside the bracket I derive from B(1e12) plus the tables.
3. **Totals.** Route A: 1.8405175241 + 0.4405122255 = **2.2810297495 < 2.28103** ✔. The margin is only 2.5e-7, but I certified it independently.
   Route B: **2.2810243988 < 2.281025** ✔. Both are below Rex2026's certified 2.2810409776 and below the live 2.28105 ✔.

## Negative controls (`audit_controls.py`, transcript `audit_controls.txt`, 33.6 s): 10/10 rejected
| Control | Result |
|---|---|
| NC1 overclaim B<2.28102 | REJECTED |
| NC2 claim 2.2810297 (just below the certified sum) | REJECTED |
| NC3 π2(3999e15) inflated by 1e13, still monotone | REJECTED (HL check, dev ratio 0.117) |
| NC3b π2(3999e15) set above π2(4000e15) | REJECTED (non-monotone) |
| NC4 π2(1e15) off by one | REJECTED (cross-file conflict) |
| NC5 π2(x0) off by one | REJECTED (PT Lemma 5 mismatch) |
| NC6 Nicely B(1e12) replaced by [1.80650,1.80651] | REJECTED (inconsistent with own sieve + tables) |
| NC7 route B with B(2e16)=1.8317 | REJECTED |
| NC8 coarse quadrature (h=0.2) | REJECTED (T bound too large to certify) |
| NC9 conjectural A6=9.27436 | REJECTED (non-PT constants refused) |

Honest note on NC3: in the first run my verifier **accepted** this tamper. The HL threshold was set at √x·log x and was far too loose.
I tightened it to 0.03·√x·log x, about 5× the worst real deviation. Note that this threshold was calibrated after looking at the data.
Even undetected, a single-checkpoint tamper like this only moves pairs between adjacent bins, which changes the B bound by about 1e-12.
Changing the bound materially would need systematic tampering, and that would break the OEIS landmarks or the HL check.

## Priority / literature
- WebSearch (Dec 2026) turned up no published unconditional bound better than **Platt & Trudgian, "Improved bounds on Brun's constant"**.
  That paper (Springer PROMS 313, 2020) gives **B < 2.288490** (arXiv:1803.01925 v1 gives 2.288513). The best conditional bound is Dunn 2025 (GRH), B < 2.1594, which is not comparable.
- The live table's best unconditional entry is **[Rex2026] 2.28105\*** (certified 2.2810409776). It is an unrefereed GitHub note with an asterisk.
  The claim beats this local/live baseline: 2.28103 vs 2.28105, a gain of about 1.1e-5.
  It beats the *published* record (PT 2.288490) only because it relies on Rex2026's shifted-sieve argument, which is not peer-reviewed.
  The new contribution is purely numerical: tighter enclosures of the same integral and partial sum.
  The live page already reports a float replay of 2.2810302 for that integral.
  This audit certifies that number rigorously. It adds no new mathematics.
- Route B additionally depends on Nicely's B(2e16). Nicely's pages are offline, so that value is consistent with the tables but not independently confirmed.
  Route A is the one to promote.

## Conclusion
The route-A bound B < 2.28103 reproduces with an independent rigorous method.
It has the same mathematical dependencies as the live Rex2026 row: PT2018 published constants plus Rex's shifted Lemma 3.
Every planted corruption is rejected.
The improvement is a small numerical refinement and should be labelled that way. It rests on the asterisked Rex2026 argument, not on a published one.

AUDIT_VERDICT: PROMOTE
