# AUDIT — round 2, 81a (Brun's constant) claim B < 2.2810294 (route A)

(written incrementally)

## Step 1: claim and artifacts read
- Claim: B <= B(x0) + T, where B(x0) <= 1.84051710346 (in-bin shifted-sieve packing over the Oliveira e Silva pi2 bins in [1e12, 4e18], starting from Nicely B(1e12) <= 1.8065925) and T <= 0.44051222049 (Rex2026 shifted tail). Sum 2.28102932395 < 2.2810294. Margin 7.6e-8.
- The tables use pi2(x) = #{p <= x : p, p+2 prime}, indexed by the smaller prime (header of 2d00.txt). That matches PT2018.
- PT2018 Lemma 2 (arXiv v1 HTML, read via fetch): pi2(x) < 8Cx/(log x (log x + F(x))) + 2x^{1/2}, with F(x) = max{0, A6 + A7/log x - A8/(x^{a/2} log x) - A9/(x^{1/2} log x)}.
  So the clamp of F at 0 used by the solver is part of the lemma. No explicit x-range is stated (proof cites Riesel-Vaughan (3.20)).

## Step 2: independent verifier (audit_verify.py), main run (`run_main.txt`, 23 s wall)
How it differs from the solver: a greedy-placement (rearrangement) bound per bin on a global geometric integer grid (ratio 1+2e-3), instead of Abel sums on a per-bin uniform grid.
The tail uses first-order cells in u = log y (c = 2e-8, 91.6M cells), with exact y-weights computed via a cancellation-free closed form, and a closed-form partial-fraction tail for u >= 100.
Own sieve to 1e8 matches the table pi2 at 1e6, 1e7, 2e7, 5e7 and 1e8.
- B(x0) upper (packed): **1.8405170898113**. The solver claims 1.84051710346, so my bound is tighter.
- B(x0) upper (no packing): 1.8405175240755. This matches the round-1 value 1.8405175240752 and is an independent cross-check of the table handling.
- T upper: **0.4405122217340**. The solver's figure is 0.44051222049; mine is looser by 1.2e-9 because of the first-order cells.
- TOTAL **2.2810293115 < 2.2810294** -> CERTIFIED. Margin 8.8e-8.
- My T also matches the page's independent float replay of the shifted integral (2.2810302 - 1.840518 = 0.4405122).

## Step 3: negative controls (all must be rejected; logs in `nc_*.txt`, exit codes in `nc_exits.txt`)
| control | mutation | result |
|---|---|---|
| nc_overclaim | claim 2.2810293 | REJECT (total 2.2810293115 >= claim) |
| nc_nopack | drop the new in-bin packing step | REJECT (total 2.2810297458). The new step is essential to the claim. |
| nc_pi2x0 | pi2(x0)+1 | REJECT (mismatch with PT2018 Lemma 5 value) |
| nc_tab_small | pi2(1e7) off by one | REJECT (own sieve gives 58980) |
| nc_tab_big | pi2(2e18) += 1e14 | REJECT (pi2 decreasing at 2.001e18) |
| nc_bn1 | Nicely B(1e12) upper +1e-6 | REJECT (total 2.2810303) |
| nc_A8v1 | arXiv-v1 constant A8 = 22267.54 | REJECT (total 2.2810481). This also reproduces the page note's "2.2810490 with the v1 constant", up to the B(x0) used. |

7/7 rejected; the unmodified run certifies. Caveat: mutations that make the bound *smaller* (e.g. a conjectural A6) would not be caught by a bound-vs-claim check. Constants are therefore hard-coded from PT2018 published values and were checked against the paper text (A6 > 8.72606, A7 > -8.13199, A9 < 27.63359; A8 < 14580.01753 is the published-version value recorded on the 81a page).

## Step 4: data provenance
I re-downloaded all 16 tables `2d00..2d15.txt.gz` from https://sweet.ua.pt/tos/primes/. Their sha256 match `data/SHA256SUMS` byte for byte (ALL16_MATCH_UPSTREAM). The downloads were deleted afterwards.
Nicely B(1e12) in [1.8065924, 1.8065925] is taken as cited in PT2018 Lemma 6; it was not recomputed (a 1e12 enumeration is out of budget). The claim uses route A only; route B (Nicely B(2e16)) was not relied on.

## Step 5: mathematical soundness review
- PT2018 eq. (11): pi2(x) < 8Cx/(log x(log x+F(x))) + 2x^{1/2}, with F = max{0, ...}. The bound comes from the Montgomery-Vaughan large sieve, Theorem 2, which holds for any interval [M+1, M+N].
  The in-bin application to (a, a+s] with a >= 1e12 > z = (s/rho)^{1/2} is the same shifted use as Rex2026, which the 81a page's maintainer check accepted. It counts twin p in the interval, whose p and p+2 avoid 0 and -2 mod q <= z.
  No new assumption is introduced. The step inherits the asterisk on [Rex2026] and the unverified question of whether RV (3.20) holds down to N = e^16 (the solver and I both use N >= 8,886,111 > e^16, Rex's threshold).
- Rearrangement/Abel step: f is decreasing and n(a+s) <= min(d, G(s)) with n nondecreasing. So the k-th pair satisfies p_k >= a+s+1 whenever G(s) < k. This is elementary and correct.
- Tail: sum_{p>x0} f(p) <= 2 int n(x0+y)/(x0+y)^2 dy, with n(x0+y) <= U(ceil y) + 2 ceil(y)^{1/2} for y >= e^16 and the trivial bound below that. This is the same as Rex2026.

## Step 6: priority / literature
- WebSearch (2 queries, Dec 2026): no unconditional bound newer than Platt-Trudgian appears in the literature. The published, peer-reviewed record is **PT2018/2020: B < 2.288490** (arXiv v1: 2.288513). Dunn 2025 (B < 2.1594) is GRH-conditional and not comparable.
- The live 81a page (teorth optimizationproblems) lists **2.28105\* [Rex2026]**, an asterisked GitHub proof note, certified value 2.2810409776.
- The claim **B < 2.2810294** beats the published record (2.288490) by about 7.5e-3 and the live table entry (2.28105 / 2.2810409776) by about 1.2e-5.
  Most of the gain over Rex comes from a tighter enclosure of the same tail integral (round 1). The page's own float replay already gave 2.2810302, so that part is a "tighter certification of Rex's method" and not a new idea. Round 2's genuinely new in-bin step contributes only about 4.3e-7.
  Even so, it is necessary for 2.2810294: without it, the total is 2.2810297 (nc_nopack).
- Promotion means "improves the live table entry, with the same asterisked lemma usage as Rex2026". It is not a peer-reviewed published world record.

## Conclusion
I independently reproduced total 2.2810293115 < 2.2810294 (margin 8.8e-8), with no shared code and a different discretisation. The solver's intermediate claims (B(x0) <= 1.84051710346) are consistent with mine; mine is tighter for B(x0) and 1.2e-9 looser for T.
The tables match upstream, and 7/7 negative controls were rejected. Mathematical assumptions are identical to the accepted Rex2026 row.

AUDIT_VERDICT: PROMOTE
