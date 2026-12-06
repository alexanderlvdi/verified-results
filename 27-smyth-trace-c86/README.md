# 27 — Schur–Siegel–Smyth Trace Constant (`teorth` Row `86a`): $C_{86} \ge 1.80222466721$

Improves `[FS2026]`'s Schur–Siegel–Smyth trace lower bound (`90111233353/50000000000 = 1.80222466706*`) to **`180222466721 / 100000000000 = 1.80222466721`** (`+1.5e-10`) using `[K2026]`'s 8,680-node hat measure with re-optimized weights on its 14 base polynomials plus 5 small integer polynomials (`5x^4-21x^3+27x^2-11x+1`, `x^3-6x^2+8x-1`, `2x^3-9x^2+10x-2`, `x-3`, `x^3-6x^2+7x-1`).

## Verification
```bash
python3 verify.py
```
Runs full exact `Fraction` Layer-A checks (all nodes, masses, primitive polynomials, root brackets, tail exponent, SOTA margin) + 5 negative controls offline in pure stdlib (`< 0.1s`), and delegates to `verify_win.py` when `python-flint` is installed (independently audited in `audit/AUDIT.md` with C binary128 panel prover).
