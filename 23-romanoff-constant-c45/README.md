# 23 — Romanoff's Constant (`teorth` Row `45a`): $C_{45} < 0.48935506$

Certifies an upper density bound **`< 0.48935506`** (`S <= 0.489355058074377111113113466839`) on odd integers expressible as $p + 2^k$ using **6,656 primes** (`35` base primes + `804` pure prime-order clusters + `1,646` coupled primes + `4,077` generalized Jensen fractional units).

## Comparison vs SOTA
- **Live Record (`[S2026b]`, Rustam Salavatov, 60 primes):** `0.489439341500339*` (gained `1.568e-6` over `[P2026c]` by computing `1.16e14` pairs across 22,073 chunks).
- **Our Promoted `r3` (Jensen fractional primes with $d \mid T_0$):** `< 0.48938949` (1,616 primes, margin `-4.985e-5`).
- **Our Promoted `r4` (`cert_r4b.json`, general $d > 1$ Jensen + lifted coupled primes):** **`< 0.48935506`** — beats `[S2026b]` by **`8.428e-5`** (**~54× larger** than `[S2026b]`'s own gain over `[P2026c]`).

## Base Histogram Dependency
To keep git history lightweight, the 44 MB `[S2026b]` 35-prime base histogram (`hist60.txt.gz`, `1,500,762` bins, `T_0 = 12,252,240`, SHA-256 `faeb38402213e6d89d06a3fbc962f2192c0498075571697ab6530becd37fc046`) is omitted from git. Place it at `dl/hist60.txt.gz` from [`fortunto2/romanoff-c45`](https://github.com/fortunto2/romanoff-c45) to automatically trigger full `verify_win.py` replay (`verify_transcript.txt`, `AUDIT.md`).

## Verification
```bash
python3 verify.py
```
Offline stdlib checks verify all 6,656 primes, exact `ord_q(2)` values, coprimality, brute-force generalized Round-4 Jensen inequality, and 6 negative controls; runs full `verify_win.py` automatically when `dl/hist60.txt.gz` + `numpy` are present.
