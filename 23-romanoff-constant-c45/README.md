# 23 — Romanoff's Constant (`teorth` Row `45a`): $C_{45} < 0.489355$

Certifies an upper density bound **`< 0.489355`** (`S <= 0.489354996628379844350507912414`) on odd integers expressible as $p + 2^k$ using **10,524 primes** (`35` base primes + `833` prime-order cluster keys + `2,583` coupled primes + `6,854` generalized Jensen fractional units, with exact per-unit Jensen pre-merge `unit_delta = 1e-4` and `merge_delta = 1e-4`).

## Comparison vs SOTA
- **Live Record (`[S2026b]`, Rustam Salavatov, 60 primes):** `0.489439341500339*` (gained `1.568e-6` over `[P2026c]` via `1.16e14` pairs).
- **Our Promoted `r3` -> `r4` -> `r5` (`cert_r5.json`):** **`< 0.489355`** — beats `[S2026b]` by **`8.434e-5`** (**~54× larger** than `[S2026b]`'s own gain, using **175× more primes**).

## Base Histogram Dependency
The 44 MB `[S2026b]` 35-prime base histogram (`hist60.txt.gz`, `1,500,762` bins, `T_0 = 12,252,240`, SHA-256 `faeb38402213e6d89d06a3fbc962f2192c0498075571697ab6530becd37fc046`) is omitted from git (`dl/hist60.txt.gz` from [`fortunto2/romanoff-c45`](https://github.com/fortunto2/romanoff-c45) triggers full `verify_win.py` replay automatically).

## Verification
```bash
python3 verify.py
```
