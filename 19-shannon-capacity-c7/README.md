# 19 — Shannon Capacity of $`C_7`$: $`\Theta(C_7) \ge 3.258840745092082977342885526311`$ (Tao Row 9a)

Strictly beats the live `teorth/optimizationproblems` **Row `9a`** record (`[SparksC72026]`, `PR #562`, upstream commit `49bbfc1cb79f2ab570b1b6644fefd1facd610851`: `3.258840743626256307481363428131`) by **`+1.4658e-9`** ($\Delta M \approx +4.388 \times 10^{352}$ independent vectors in dimension $700$).

## Construction Gain
- Discovers `4` new exact 5D independent-set factors `F[21..24]` of size $19$ with improved $(V, D)$ trade-offs, plus multi-blocker & symmetry-flip row edits across side books `code[4..9]`, while preserving the exact BPZ/Tandon `22,001`-rectangle outer DAG (`379,320` tail checks).

## Verification
```bash
python3 verify.py
```
Pure-stdlib verifier: checks SHA-256 pins of all `6` upstream files in `upstream/data/`, 5D factor independence (`430,242` point pairs), side-code separation (`110,168,669` pairs), exact `(J_k, Q_k)` counts, complete `700`-dimensional outer DAG mass $`M > M_{\text{Sparks}}`$, strict $700$-th root enclosure, and `4` negative controls.
