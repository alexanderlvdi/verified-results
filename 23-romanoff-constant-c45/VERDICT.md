# VERDICT — tao_45a_romanoff_ub, round 5

## 1. Live SOTA and open-PR check (2026-12-06, 23:17 UTC)
- Raw source: https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/45a.md, saved as `/home/ubuntu/fable-daemon/runs/tao_45a_romanoff_ub/round_5/sota_45a.md`.
  - The live upper bound is still **0.489439341500339\*** [S2026b] (60 primes).
- Open PRs: https://api.github.com/repos/teorth/optimizationproblems/pulls?state=open&per_page=100, saved as `/home/ubuntu/fable-daemon/runs/tao_45a_romanoff_ub/round_5/prs.json`.
  - 14 are open. None touches 45a; the only title containing "45" is #573, which is about problem 9a.
- WebSearch: not re-run this round. Rounds 1–4 and the round-4 audit (same day) found nothing below the table value.

## 2. Method
**Starting point.** The promoted round-4 certificate `cert_r4b.json` (S ≤ 0.48935506). Its round-4 sibling `g6_l6` (cap of 6 coupled primes per cluster, plus the 1e7-mined primes, S ≈ 0.4893549926) was the better certificate, but it was too slow to verify (154 s).

**New lever: exact per-unit Jensen pre-merge** (cert field `unit_delta`, in `verify_win.py` `evaluate()`).
- Within ONE independent unit (a cluster, coupled cluster or fractional prime), atoms whose values v fall in the same log-bucket of width `unit_delta` are replaced by one atom.
- That atom has the exact rational total count and the exact conditional mean Σcv/Σc.
- **Why it is sound.** The unit coordinate is independent of every other CRT coordinate, and the summand min(1/(2M), ν/(Tφλ)) is concave in v with the other coordinates fixed. So by Jensen this step can only increase S.
- The verifier checks the exact count and first-moment preservation per unit (`need(... "unit pre-merge mass/mean")`).
- **Effect.** It shrinks the coupled-cluster tables before the outer-product merge. That brings the cap-6 certificate within the time budget.

**Measured on the g6_l6 prime set (main evaluation only):**

| unit_delta | S ≤ | runtime |
|---|---|---|
| none | 0.4893549926253 | 148 s (round 4) |
| 1e-6 | 0.4893549925522 | 114.6 s |
| 1e-5 | 0.4893549926934 | 57 s (2 threads, concurrent run) |
| 1e-4 (chosen) | 0.4893549966284 | 26 s main |

**Tried and failed:**
- Raising the coupling cap to 8 or 12, including new coupled-only moduli via `solver/lift2.py ... both`:
  - Cap 8 timed out at 175 s.
  - Cap 12 needed 2.9 GB, and both runs were OOM-killed (signal 9) when run concurrently.
- The bottleneck is the product merge, not building the exact DP tables (4.3 s for all cap-6 tables).

**Certificate:** `/home/ubuntu/fable-daemon/runs/tao_45a_romanoff_ub/round_5/cert_r5.json` (sha256 `4fd2ea6c01e4ff04ce8ce99d860e0d9d54687d8f189c66eeadef136ecbc87e38`).
- 10524 primes:
  - the [S2026b] 35-prime base (T0 = 12252240, histogram `dl/hist60.txt.gz`, sha `faeb3840…c046`);
  - 833 cluster moduli;
  - 2583 coupled primes;
  - 6854 fractional units.
- merge_delta = 1e-4, unit_delta = 1e-4.
- Rigorous S ≤ **0.489354996628379844350507912414** (ceil, 30 digits), so the **upper density is < 0.489355**.
- Margin vs live SOTA 0.489439341500339: **8.434487e-05**.
- Gain vs the promoted round 4 (S 0.4893550581): about 6.1e-8. This is small.

## 3. Verification transcript
Verifier: `/home/ubuntu/fable-daemon/runs/tao_45a_romanoff_ub/round_5/verify_win.py` (sha256 `94969c1eb4b87976a08c0b79208543cf1bdc08ab78ca13967ea0284ed7757cfc`). It is standalone; it imports nothing from `solver/`. The negative controls read `../round_4/cert_r4b.json`.

Command: `OMP_NUM_THREADS=4 /usr/bin/time -f "%e s %M KB" timeout 175 nice -n 10 python3 verify_win.py cert_r5.json --controls`. Verbatim output (`/home/ubuntu/fable-daemon/runs/tao_45a_romanoff_ub/round_5/verify_transcript.txt`):
```
[3.5s] histogram sha/mass/moments OK: 1500762 bins, T0=12252240; 833 clusters, 10524 primes
[24.8s] merged groups: 10047, dropped 4209259, E=57417
[25.5s] rigorous evaluation done
primes = 10524 (fractional units 6854, coupled primes 2583)
rigorous upper sum S = 489354996628379844350507912414e-30 (ceil, 30 digits)
PROVED: upper density < 0.489355 < SOTA 0.489439341500339 ; margin vs SOTA = 8.434487e-05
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
negative control rejected as expected: overclaimed bound (S floored at 12 digits): claimed bound not > S (S~0.489354996628380)
negative control rejected as expected: sub-SOTA baseline: 60-prime S2026b set: claimed bound not > S (S~0.489439341520924)
negative control rejected as expected: dropped terms: only clusters with order <= 300, same claimed bound: claimed bound not > S (S~0.489356021213157)
negative control rejected as expected: coupled primes dropped, same claimed bound: claimed bound not > S (S~0.489369948807366)
negative control rejected as expected: fractional unit with wrong order d (67 claimed order 5): ord_67(2) != 5
negative control rejected as expected: fractional unit 59 claimed order 29 (true order 58): ord_59(2) != 29
negative control rejected as expected: coupled prime 229 on l=19 with d=76 sharing the factor 19: coupled d=76 not coprime to modulus 19
negative control rejected as expected: round-4 fractional units with order not dividing T0 dropped, same claimed bound: claimed bound not > S (S~0.489375202229715)
negative control rejected as expected: coupled prime 191 with wrong d (10 instead of 5): ord_191(2) != 10*19
negative control rejected as expected: prime 59 (order 58) posing as pure order-29 cluster prime: ord_59(2) != 29
negative control rejected as expected: round-4 promoted certificate cert_r4b (coupling cap 4), round-5 claimed bound: claimed bound not > S (S~0.489355061160874)
negative control rejected as expected: fractional unit duplicates base prime 3: duplicate prime (incl. super-clusters)
negative control rejected as expected: fractional unit listed twice: duplicate prime (incl. super-clusters)
ALL NEGATIVE CONTROLS REJECTED
total runtime 114.1s
114.70 s 776492 KB
```
- Total runtime was 114.1 s (under 120 s, but with only about 6 s of headroom), and peak RSS was 0.78 GB.
- 23 of 23 negative controls were rejected.
- These include a new control: the round-4 promoted certificate checked against the round-5 claim. It gives S ≈ 0.48935506116, which is above 0.489355, so the claim is a real improvement over round 4.
- To meet the time limit, I removed the old round-2 and round-3 certificate controls. The round-4 certificate control is stricter than both.

## Caveats
- The base histogram was not regenerated. It is trusted through the published sha256 plus the exact mass and first and second moment checks, the same as the live record and rounds 1–4.
- The per-unit pre-merge is a new Jensen step. It uses the same concavity and independence argument as the audited round-3/4 lemmas, but no second person has reviewed it.
- The verifier runtime is close to the 120 s limit and may exceed it on a loaded machine.
- The improvement over the promoted round 4 is only 6.1e-8.

STATUS: CANDIDATE_WIN
