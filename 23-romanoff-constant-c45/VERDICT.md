# VERDICT — tao_45a_romanoff_ub, round 8

## 1. Live SOTA and open-PR check (2026-12-07, about 00:57 UTC)
- **Raw source:** https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/45a.md, re-fetched to
  `/home/ubuntu/fable-daemon/runs/tao_45a_romanoff_ub/round_8/sota_45a.md`.
  - It is byte-identical to round 7's copy (`diff -q` printed SAME).
  - Live UB: **0.489439341500339\*** [S2026b] (60 primes).
- **Open PRs:** https://api.github.com/repos/teorth/optimizationproblems/pulls?state=open&per_page=100, saved to `prs.json`.
  - 20 PRs are open.
  - The only one that touches 45a is #579, "45a: upper bound 0.489355\* [LaV2026]" (2026-12-07T00:39Z). That is this project's own round-5 submission, not a competing record.
- **WebSearch:** not re-run this round. The round-7 audit (same day) found nothing below the table value.

## 2. Method and result
**Starting point.** The promoted round-7 certificate `cert_r7.json` (S ≤ 0.4893547294, claim < 0.48935474). Its primes, units, orbit groups and grid (3e-5 / 3e-5) are all kept unchanged.

### New lever: mass admission of mined non-primitive-root primes as Jensen fractional units
- **Why it works.** Under the round-4 lemma (audited), any prime q with d = ord_q(2) > 1 is a valid fractional unit. Its factor is 1 with probability 1 − d/q and 1 − 1/d with probability d/q, and the mean is preserved.
  - Because the summand is concave, adding such a unit is a mean-preserving spread, so S can only go down.
  - The gain is roughly proportional to the factor's variance, (q − d)/(q²·d). This is about 1/q³ for primitive-root primes (d = q − 1, worthless) but about 1/q² when k = (q − 1)/d ≥ 2.
- **What was missing.** Earlier rounds mined only primes with small order (DMAX filter). The new miner `mine8.py` sieves all primes below 3·10^6 that are not yet used, computes each exact order, and keeps those with k ≥ 2.
  - It found 126,399 candidates, with total variance score 1.66e-6. The largest scores are at q ≈ 4·10^4 with k = 2. Every k ≥ 2 prime below about 39,569 was already in the certificate.
- **Certificate content.** `cert_r8.json` = cert_r7 + 746 leftover candidates from the round-4 `gains5` pool + the top 10,000 mined primes. In total that is 21,270 primes, including 15,553 fractional units.

### Verifier changes, all evaluation-only
Any Jensen merge, in any order and on any grid, only enlarges S.
1. **Optional two-phase order** (`frac_delta`): l = 1 units (fractional units and orbit groups) are multiplied first, then the clusters.
2. **Sort plus `reduceat` merge** for small products, replacing the full-range bincount. The buckets are identical, so S is reproduced bit-for-bit on cert_r7 apart from about 1e-25 of summation order.
3. **Bucket index from precomputed log-ratios.** Floats only choose which atoms merge.
4. **`lru_cache`** on `isprime` and `mult_order2`.

### Measured sweep
All values are rigorous S from this round's verifier; files are in `exp/*.txt`.

| cert | change vs cert_r7 | grid m/u/frac | S ≤ |
|---|---|---|---|
| cert_r7 (re-run) | — | 3e-5/3e-5/– | 0.4893547294 |
| cB2 | finer grid only | 2e-5/2e-5/– | 0.4893547269 |
| cA3 | +471 gains5 primes | 3e-5/3e-5/– | 0.4893547189 |
| cA2 | +471, finer grid | 2e-5/2e-5/– | 0.4893547164 |
| cF3 | +471, fine fractional phase | 3e-5/3e-5/3e-6 | 0.4893547161 (163 s, too slow) |
| cG30 | +746 gains5 primes | 3e-5/3e-5/3e-5 | 0.4893547169 |
| cK2 | cG30 + 619 mined (d ≤ 20000) | same | 0.4893547137 |
| cK | cG30 + 3987 mined (d ≤ 33333) | same | 0.4893546832 |
| **cH10 = cert_r8** | **cG30 + top 10000 mined** | same | **0.4893546741** |
| cH30 | cG30 + top 30000 mined | same | 0.4893546725 (too slow with controls) |

### Certificate
`/home/ubuntu/fable-daemon/runs/tao_45a_romanoff_ub/round_8/cert_r8.json` (sha256 `23a0494df7889f1dc5489b0f7811761959503c18a2ea07d10503ccc79d4bad26`), claimed_bound 0.48935468.
- **Rigorous S ≤ 0.489354674122702927044887928685** (ceil), so the **upper density is < 0.48935468**.
- **Margin vs live SOTA:** 8.466738e-05.
- **Gain vs promoted round 7:** S is lower by 5.53e-8 (0.4893547294 → 0.4893546741). That is about 5× the round-7 gain, and it comes from new primes, not from the grid.

## 3. Verification transcript
- **Verifier:** `/home/ubuntu/fable-daemon/runs/tao_45a_romanoff_ub/round_8/verify_win.py` (sha256 `34a391a3520546b18a74ff4e8a5ee1cf94950a10627d7aba43b129ca9c60d8d0`). It is standalone and imports nothing from the solver.
- **Histogram:** `dl/hist60.txt.gz`. The gz file's sha256 is `037d5fb8…610c`; the uncompressed text matches the published sha `faeb3840…c046`, which the verifier checks.
- **Command:** `OMP_NUM_THREADS=4 /usr/bin/time -f "%e s %M KB" timeout 178 nice -n 10 python3 -u verify_win.py cert_r8.json --controls`. The machine's load average was about 13–16 during the run.
- **Verbatim output** (`/home/ubuntu/fable-daemon/runs/tao_45a_romanoff_ub/round_8/verify_transcript.txt`):
```
[3.9s] histogram sha/mass/moments OK: 1500762 bins, T0=12252240; 833 clusters, 21270 primes
[25.7s] fractional phase done: 24604 atoms
[78.1s] merged groups: 33115, dropped 94506575, E=136102
[79.1s] rigorous evaluation done
primes = 21270 (fractional units 15553, coupled primes 2583)
rigorous upper sum S = 489354674122702927044887928685e-30 (ceil, 30 digits)
PROVED: upper density < 0.48935468 < SOTA 0.489439341500339 ; margin vs SOTA = 8.466738e-05
negative control rejected as expected: tampered histogram, published sha kept: histogram sha256 mismatch
negative control rejected as expected: class count +1, sha updated (mass check): histogram mass != M0
negative control rejected as expected: bin nu0 shifted by +1, sha updated (moment check): first moment mismatch
negative control rejected as expected: counts spread, mass and first moment kept (2nd moment check): second moment mismatch
negative control rejected as expected: wrong prime 727 appended to order-359 cluster: ord_727(2) != 359
negative control rejected as expected: cluster order 17 divides T0: cluster order 17 not coprime to T0
negative control rejected as expected: duplicate prime 719 (base and cluster): duplicate prime
negative control rejected as expected: duplicate prime inside cluster 33149: duplicate prime
negative control rejected as expected: composite 879 posing as prime: non-(odd prime) in P
negative control rejected as expected: wrong base period T0: T0 mismatch 12252240
negative control rejected as expected: overclaimed bound (S floored at 12 digits): claimed bound not > S (S~0.489354674122703)
negative control rejected as expected: sub-SOTA baseline: 60-prime S2026b set: claimed bound not > S (S~0.489439341502399)
negative control rejected as expected: fractional unit with wrong order d (9257 claimed order 5): ord_9257(2) != 5
negative control rejected as expected: fractional unit 59 claimed order 29 (true order 58): ord_59(2) != 29
negative control rejected as expected: coupled prime 229 on l=19 with d=76 sharing the factor 19: coupled d=76 not coprime to modulus 19
negative control rejected as expected: coupled prime 191 with wrong d (10 instead of 5): ord_191(2) != 10*19
negative control rejected as expected: prime 59 (order 58) posing as pure order-29 cluster prime: ord_59(2) != 29
negative control rejected as expected: fractional unit duplicates base prime 3: duplicate prime (incl. super-clusters)
negative control rejected as expected: fractional unit listed twice: duplicate prime (incl. super-clusters)
negative control rejected as expected: last mined fractional unit 410747 with order off by one: ord_410747(2) != 58679
negative control rejected as expected: composite 39567 = 3*11*11*109 posing as mined fractional prime: order computation failed
negative control rejected as expected: coupled prime 191 also listed as a fractional unit: duplicate prime (incl. super-clusters)
negative control rejected as expected: non-positive frac_delta: frac_delta must be > 0
negative control rejected as expected: prime 2 (order 1, not an obstruction prime) as fractional unit: fractional unit d=1 must be > 1
negative control rejected as expected: composite 91 inside a mixed group: non-(odd prime) 91 in mixed group
negative control rejected as expected: mixed-group prime also listed as a fractional unit: duplicate prime (incl. super-clusters)
negative control rejected as expected: mixed-group prime 3 duplicates a base prime: duplicate prime (incl. super-clusters)
negative control rejected as expected: mixed group listed twice: duplicate prime (incl. super-clusters)
negative control rejected as expected: cluster prime 719 (order 359) also inside a mixed group: duplicate prime (incl. super-clusters)
negative control rejected as expected: same-order group with wrong order (131071, 524287 claimed order 65): ord_131071(2) != 65 (group)
negative control rejected as expected: singleton 'mixed group' (needs >= 2 primes): mixed group needs >= 2 primes
ALL NEGATIVE CONTROLS REJECTED
total runtime 111.8s
112.36 s 792920 KB
```
- **Result:** 32 of 32 negative controls were rejected. Total runtime was 111.8 s, under 120 s, and peak RSS was 0.79 GB.
- **Separate slow control.** The round-7 promoted certificate was checked against the round-8 claim. It was run outside the 120 s budget (`verify_win.py cert_r8.json --controls --slow` would include it). Output is in `slow_control_r7.txt`:
```
rigorous upper sum S = 489354729440858349133505057017e-30 (ceil, 30 digits)
CERTIFICATE REJECTED: claimed bound 12233867/25000000 not > S
```
  So the gain is real: cert_r7, which has the same grid but not the new primes, cannot reach 0.48935468.

## Artifacts
All paths are under `/home/ubuntu/fable-daemon/runs/tao_45a_romanoff_ub/round_8/`:
- `cert_r8.json`, `verify_win.py`, `verify_transcript.txt`, `slow_control_r7.txt`
- `mine8.py` (miner) and `mined3e6.json` (126,399 mined (score, q, d) triples)
- `exp/` (sweep certificates and outputs), `dl/hist60.txt.gz`, `cert_r7.json`, `cert_r6.json`

## Caveats
- **Structural or not.** This is a new admission rule for primes, not new mathematics. Its validity rests entirely on the round-4 lemma that any order d > 1 gives a valid fractional unit, which was audited in rounds 4–7. The miner, the two-phase order and the sort-based merge are new code paths. The sort merge reproduces cert_r7's S to about 1e-25.
- **Remaining headroom.** The mined pool still holds about 4e-7 of variance score, roughly 2e-8 more in S. Most of it is lost to the 3e-5 grid: d > 3·10^4 means a shift of 1/d smaller than δ. A fine fractional-phase grid recovers it (cF3: −2.9e-9 on 471 primes) but exceeds the runtime budget.
- **Base histogram.** It was not regenerated. It is trusted through the published sha256 plus exact mass and first and second moments, the same as the record and rounds 1–7.
- **Floating point.** The evaluation is float64 with counted rounding inflation (E = 136102, relative error about 3e-11) plus an exact Fraction final sum. The margin to the claim is 5.9e-9, about 400× the inflation.
- **Runtime.** It was 111.8 s on a loaded host (load average 13–21), and could exceed 120 s under heavier load.
- **No second verifier.** No independent check was run this round. The round-7 auditor's evaluator takes about 176 s on cert_r7, so it would be slower here.

STATUS: CANDIDATE_WIN
