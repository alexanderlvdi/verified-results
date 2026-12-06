# VERDICT — tao_45a_romanoff_ub, round 4

## 1. Live SOTA and open-PR check (2026-12-06, 23:06 UTC)
- Raw source: https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/45a.md (re-fetched to `sota_45a.md`).
  - The live upper bound is still **0.489439341500339\*** [S2026b] (60 primes), with exact S = 0.48943934150033801424898548….
- Open PRs: https://api.github.com/repos/teorth/optimizationproblems/pulls?state=open&per_page=100 (re-fetched to `prs.json`).
  - 14 are open (#531–#577). None touches 45a; the only title containing "45" is #573, which is about problem 9a.
- WebSearch "Romanoff constant upper bound 0.4894 obstruction certificate 2026" found nothing below the live table.

## 2. Method and result
- **Starting point.** The saved partial-round checkpoint `cert_try2.json` was re-verified first as a floor.
  - Result: S ≤ 0.489355315735…, runtime 19 s, peak RSS 466 MB.
- **Argument (round-4 generalisation, inherited from the partial round and stated in the `verify_win.py` docstring).** It extends the round-3 Jensen lemma:
  - A fractional unit may have any order d > 1, not only d | T0. T is the lcm of all orders, and the T/(T0·∏l) factor cancels in ν/T.
  - A coupled prime needs only ord_q(2) = d·l with gcd(d, l) = 1.
  - Exact brute-force toy instances with orders that do **not** divide T0 are checked in `self_test_round4()` (5 instances, exact Σ_a min(C, ν) ≤ model for all attained C).
- **New this round (search):**
  1. *Lift.* Fractional units whose order d·l contains an existing cluster modulus l were moved into that cluster as coupled primes (exact coupled DP, which is strictly finer than the per-prime constant). Coupled primes are capped at 4 per cluster.
     - Result: 1235 primes moved, S 0.4893553157 → 0.4893550581.
     - A cap of 5 or 6 gives 0.48935500264 and 0.48935499263, but the verifier then takes 66 s and 154 s, too slow for the 120 s budget.
  2. *Primes up to 1e7.* I searched primes in [4e5, 1e7) with ord_q(2) ≤ 4e4 (`solver/mine6.py`, 9499 found) and ran a greedy (`solver/greedy6.py`).
     - Result: 3868 accepted, but the total gain was only 3.5e-8. Fractional-unit gains are exhausted beyond about 4e5.
     - That candidate, with the lift, is `cert_r4.json` at S ≤ 0.4893550247941. Its main verification takes 30 s, but with all controls it exceeded 120 s, so it is **not** the submitted certificate.
  3. *Joint Jensen over a shared order d (structural idea, examined and not used).* Averaging all primes of the same order over one common shift mod d is valid and strictly finer than per-prime averaging. However, same-order groups in the certificate are almost always one small prime plus one large prime (e.g. {601, 1801}, {67, 20857}), so the collision probability, and hence the gain, is negligible.
- **Verifier changes (`verify_win.py`):**
  - Exact coupled-cluster tables are memoized, as a pure function of their arguments.
  - The merge has a single-chunk fast path: a factor-major outer product, then a stable argsort and `reduceat`. The bins and the rounding count E are the same, and S agrees with the old code to 1.6e-22.
  - This cut the main evaluation time from about 33 s to 24 s on `cert_r4.json`.

**Certificate:** `/home/ubuntu/fable-daemon/runs/tao_45a_romanoff_ub/round_4/cert_r4b.json` (sha256 `9a55216426884868c48722b0383796e2c8a8d6884551c83992239fd3aa6048dd`).
- 6656 primes: the [S2026b] 35-prime base (T0 = 12252240, histogram `dl/hist60.txt.gz` with sha `faeb3840…c046`), 804 pure clusters, 1646 coupled primes and 4077 fractional units. merge_delta = 1e-4.
- Rigorous S ≤ **0.489355058074377111113113466839** (ceil, 30 digits), so the **upper density is < 0.48935506**.
- Margin vs live SOTA 0.489439341500339: **8.428343e-05**.
- Margin vs the promoted round 3 (0.48938949): 3.44e-5.
- Gain over the `cert_try2` floor: 2.58e-7.

## 3. Verification transcript
Verifier: `/home/ubuntu/fable-daemon/runs/tao_45a_romanoff_ub/round_4/verify_win.py` (sha256 `e97a418f4ec96d921e1a0f087042b19b5a8773d0b9e0abf2e09487bb27c8107b`). It is standalone and does not import `solver/`.

Command: `OMP_NUM_THREADS=4 /usr/bin/time -f "%e s %M KB" timeout 175 nice -n 10 python3 verify_win.py cert_r4b.json --controls`. Verbatim output (`verify_transcript.txt`):
```
[3.5s] histogram sha/mass/moments OK: 1500762 bins, T0=12252240; 804 clusters, 6656 primes
[16.5s] merged groups: 10129, dropped 8450188, E=48883
[17.2s] rigorous evaluation done
primes = 6656 (fractional units 4077, coupled primes 1646)
rigorous upper sum S = 489355058074377111113113466839e-30 (ceil, 30 digits)
PROVED: upper density < 0.48935506 < SOTA 0.489439341500339 ; margin vs SOTA = 8.428343e-05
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
negative control rejected as expected: overclaimed bound (S floored at 12 digits): claimed bound not > S (S~0.489355058074377)
negative control rejected as expected: sub-SOTA baseline: 60-prime S2026b set: claimed bound not > S (S~0.489439341520924)
negative control rejected as expected: dropped terms: only clusters with order <= 300, same claimed bound: claimed bound not > S (S~0.489356082347745)
negative control rejected as expected: round-2 875-prime certificate (no Jensen units), round-4 claimed bound: claimed bound not > S (S~0.489437924189044)
negative control rejected as expected: coupled primes dropped, same claimed bound: claimed bound not > S (S~0.489367652019244)
negative control rejected as expected: fractional unit with wrong order d (67 claimed order 5): ord_67(2) != 5
negative control rejected as expected: fractional unit 59 claimed order 29 (true order 58): ord_59(2) != 29
negative control rejected as expected: coupled prime 229 on l=19 with d=76 sharing the factor 19: coupled d=76 not coprime to modulus 19
negative control rejected as expected: round-3 1616-prime certificate (no round-4 units), round-4 claimed bound: claimed bound not > S (S~0.489389486695443)
negative control rejected as expected: round-4 fractional units with order not dividing T0 dropped, same claimed bound: claimed bound not > S (S~0.489377561996181)
negative control rejected as expected: coupled prime 191 with wrong d (10 instead of 5): ord_191(2) != 10*19
negative control rejected as expected: prime 59 (order 58) posing as pure order-29 cluster prime: ord_59(2) != 29
negative control rejected as expected: fractional unit duplicates base prime 3: duplicate prime (incl. super-clusters)
negative control rejected as expected: fractional unit listed twice: duplicate prime (incl. super-clusters)
ALL NEGATIVE CONTROLS REJECTED
total runtime 100.1s
100.29 s 697512 KB
```
- Total runtime was 100.1 s (under 120 s), with peak RSS 0.70 GB.
- 24 of 24 negative controls were rejected. They include:
  - 4 histogram tampers;
  - wrong orders for cluster, fractional and coupled primes;
  - a coupled d sharing a factor with l;
  - a composite posing as a prime;
  - duplicates;
  - wrong T0;
  - an overclaimed bound;
  - the sub-SOTA 60-prime baseline;
  - dropped clusters (S ≈ 0.48935605 > claim);
  - coupled primes dropped (S ≈ 0.4893676);
  - fractional units with order not dividing T0 dropped (S ≈ 0.4893776);
  - the round-2 and round-3 certificates against the round-4 claim.

## Caveats
- The base histogram was not regenerated. It is trusted through the published sha256 and exact checks of its mass and first and second moments, the same as the live record and rounds 1–3.
- The round-4 lemma (orders not dividing T0) is a short extension of the audited round-3 Jensen argument and is covered by exact brute-force toys. No second human or independent author has reviewed it. The auditor should re-derive it.
- The evaluation is rigorous float64 with counted rounding inflation (E = 48883, relative error about 1e-11) plus an exact Fraction final sum. This is far below the 8.4e-5 margin.
- The 100 s runtime leaves about 20 s of headroom under load.
- This round's gains over the saved checkpoint are small (2.6e-7). The main improvement over the promoted round 3 comes from the round-4 generalisation that first appeared in the partial round.

STATUS: CANDIDATE_WIN
