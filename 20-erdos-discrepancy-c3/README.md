# 20 — Erdős Discrepancy $C = 3$: $a(3) \ge 168{,}250$ (OEIS A237695)

Constructs an explicit $\pm 1$ sequence of length **$N = 168{,}250$** (updated from `165,750`) whose homogeneous arithmetic-progression partial sums satisfy
$$\max_{d \ge 1,\ k \ge 1} \left|\sum_{j=1}^k x_{jd}\right| \le 3.$$

## Comparison vs SOTA
- **Published Record (Konev & Lisitsa, *AIJ* 2015 / `arXiv:1405.3097`, OEIS `A237695`)**: $a(3) \ge 130{,}000$ (completely multiplicative max $127{,}645$).
- **Our Witness (`sequence_n168250.txt`)**: **$N = 168{,}250$** (**`+38,250`** / **`+29.42%`** longer), found via Le Bras $Q = \{2\}$ streamlining ($x_{2n} = -x_n$) and relaxed-tail Kissat SAT rolling-window extension (`stream_roll_v3.py`).

## Verification
```bash
python3 verify.py
```
Pure-stdlib dual-engine check (`< 0.5s`): verifies SHA-256 (`dea8c229ffc5...`), `N = 168,250`, `max_discrepancy = 3` (`worst = (1, 91, 3)`), slice cross-check parity, and `5/5` negative controls.
