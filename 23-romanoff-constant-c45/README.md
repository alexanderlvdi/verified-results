# 23 — Romanoff's Constant (`teorth` Row `45a`): $`C_{45} < 0.48935468`$

Certifies an upper density bound **`< 0.48935468`** (`S <= 0.489354674122702927044887928685`) on odd integers expressible as $p + 2^k$ using **21,270 primes** (`35` base primes + `1,052` cluster primes across `833` moduli + `2,583` coupled primes + `15,553` fractional units + `2,047` primes in `999` translation-orbit joint Jensen groups).

## Comparison vs SOTA
- **Live Record (`[S2026b]`, Rustam Salavatov, 60 primes):** `0.489439341500339*` (gained `1.568e-6` over `[P2026c]` via `1.16e14` pairs).
- **Our Promoted `r3..r8` (`cert_r8.json`):** **`< 0.48935468`** — beats `[S2026b]` by **`8.4667e-5`** (**~54× larger** than `[S2026b]`'s own gain, using **354× more primes** and translation-orbit joint Jensen averaging).

## Base Histogram Dependency
The 44 MB `[S2026b]` 35-prime base histogram (`hist60.txt.gz`, `1,500,762` bins, `T_0 = 12,252,240`, SHA-256 `faeb38402213e6d89d06a3fbc962f2192c0498075571697ab6530becd37fc046`) is omitted from git (`dl/hist60.txt.gz` from [`fortunto2/romanoff-c45`](https://github.com/fortunto2/romanoff-c45) triggers full `verify_win.py` replay automatically).

## Verification
```bash
python3 verify.py
```
