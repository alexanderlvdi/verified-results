# 26 — Zhang–Zagier Height (`teorth` Row `82a`): $C_{82a} \le 0.2518728823720683$

Improves `[Son2026b]`'s Doche limit-point upper bound (`0.2518731*`, own certified value `0.25187302438`) to **`0.2518728823720683`** (`-2.18e-7` below printed SOTA, `-1.42e-7` below Son's exact value) by jointly re-optimizing multiplicities across `[Son2026b]`'s 5 degree-112 denominators and combining Son + `[Pat26f]` numerator factors.

## Verification
```bash
python3 verify.py
```
Checks exact monic denominators, `sum(mult) = D`, `deg(A) < D`, and 5 negative controls offline (`< 0.1s`); runs full 512-bit Arb root Mahler measure + 113,556 dyadic panel integration (`verify_win.py`) when `python-flint` and `numpy` are installed.
