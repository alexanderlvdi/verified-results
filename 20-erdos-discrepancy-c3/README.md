# 20 — Erdős Discrepancy $C = 3$: $a(3) \ge 169{,}650$ (OEIS A237695)

Constructs an explicit $\pm 1$ sequence of length **$N = 169{,}650$** (updated from `168,250`) whose homogeneous arithmetic-progression partial sums satisfy
$$\max_{d \ge 1,\ k \ge 1} \left|\sum_{j=1}^k x_{jd}\right| \le 3.$$

## Comparison vs SOTA
- **Published Record (Konev & Lisitsa, *AIJ* 2015 / `arXiv:1405.3097`, OEIS `A237695`)**: $a(3) \ge 130{,}000$ (completely multiplicative max $127{,}645$).
- **Our Witness (`sequence_n169650.txt`)**: **$N = 169{,}650$** (**`+39,650`** / **`+30.50%`** longer), found via Le Bras $Q = \{2\}$ streamlining ($`x_{2n} = -x_n`$) and bounded-window relaxed-tail Kissat SAT extension (`stream_roll_v4.py`).

## Verification
```bash
python3 verify.py
```
Pure-stdlib dual-engine check (`< 0.5s`): verifies SHA-256 (`ed9cf4bde88a...`), `N = 169,650`, `max_discrepancy = 3`, slice cross-check parity, and `5/5` negative controls.
