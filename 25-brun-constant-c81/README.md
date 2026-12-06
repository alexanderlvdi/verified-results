# 25 — Brun's Constant (`teorth` Row `81a`): $B < 2.28103$ / $B < 2.281025$

Sharpens `[Rex2026]`'s unconditional upper bound on Brun's constant (`2.28105*`, exact `2.2810409776...`) under the shifted Platt–Trudgian Lemma 3 setup:
- **Route A (same dependencies as `[PT2018]` / `[Rex2026]`):** **`B < 2.28103`** (`2.281029745076`, `-1.12e-5` margin)
- **Route B (with Nicely's `B(2e16)` from the `81a` table):** **`B < 2.281025`** (`2.281024394351`, `-1.66e-5` margin)

Using Oliveira e Silva twin-prime counts up to $x_0 = 4 \cdot 10^{18}$ (`data/2d00..2d15.txt.gz`) and a second-order Arb cell bound on the shifted Riesel–Vaughan / Montgomery–Vaughan sieve tail (`verify_win.py`, `audit/AUDIT.md`).

## Verification
```bash
python3 verify.py
```
Verifies all 16 gzipped twin-prime slice tables and exact rational certificate bounds + 5 negative controls offline (`< 0.2s`), and invokes full Arb `verify_win.py` when `python-flint` is installed.
