# `[[244, 12, 5]]` Generalized Triorthogonal Magic-State Distillation Code ($`\gamma = 1.8716 < 2`$)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
> **Update:** Strictly Pareto-dominated at $`d_Z=5`$ by `[[229, 17, 5]]` ($`\gamma = 1.6158`$, `-15 T, +5 k, -7` qubits) in [`53-magic-distill-high-yield-d5-d6`](../53-magic-distill-high-yield-d5-d6/) (keep `50` intact for the `[[244, 12, 5]]` certificate).

We present an explicit pure-$T^{\otimes 12}$ generalized triorthogonal magic-state distillation code **`[[244, 12, 5]]`** (`cert_m8_d5_k12.json`, logical footprint $N = k + r = 47$, $`\dim G_0 = 35`$, $`\dim G_1 = 12`$, exact $Z$-distance $`d_Z = 5`$), achieving overhead exponent $`\gamma = \log(244/12) / \log(5) = 1.8716 < 2`$ at distance $`d_Z = 5`$.

## SOTA Comparison (`arXiv:2610.06535v1` Table V, Pure-$T^{\otimes k}$ $d=5$ Factories)

| Code (`[[n, k, d_Z]]`) | $`\dim G_0`$ | $`k`$ | $`d_Z`$ | Overhead $`\gamma = \frac{\log(n/k)}{\log d_Z}`$ | Comparison vs `[[244, 12, 5]]` | Source |
| :--- | :---: | :---: | :---: | :---: | :--- | :--- |
| `[[127, 5, 5]]` | — | 5 | 5 | `2.0099` (`2.011` rounded in Table V) | `[[244, 12, 5]]` lowers $`\gamma`$ (`1.8716 < 2.0099`) | `arXiv:2610.06535v1` Table V `#94` |
| `2x[[127, 5, 5]] = [[254, 10, 5]]` | — | 10 | 5 | `2.0099` | **`[[244, 12, 5]]`** strictly dominates (`-10 T, +2 k`) | Direct sum of `#94` |
| `[[255, 9, 5]]` | — | 9 | 5 | `2.078` | **`[[244, 12, 5]]`** strictly dominates (`-11 T, +3 k`) | `arXiv:2610.06535v1` Table V `#124` |
| `[[511, 17, 5]]` | — | 17 | 5 | `2.115` | `[[244, 12, 5]]` lowers $`\gamma`$ (`1.8716 < 2.115`) | `arXiv:2610.06535v1` Table V `#163` |
| `[[110, 4, 5]]` | 21 | 4 | 5 | `2.0598` | `[[244, 12, 5]]` lowers $`\gamma`$ (`1.8716 < 2.0598`) | [`49-magic-distill-d5-d6`](../49-magic-distill-d5-d6/) |
| **`[[244, 12, 5]]`** | **35** | **12** | **5** | **`1.8716`** | **Best pure-$T^{\otimes k}$ $`d_Z = 5`$ exponent for $n \le 511$** | [cert_m8_d5_k12.json](cert_m8_d5_k12.json) |

*(Per MSD convention in `arXiv:2610.06535v1` and `arXiv:2609.30860v1`, $`d = d_Z = 5`$ is the exact $Z$-logical minimum weight certified by witness `[0, 2, 108, 133, 238]` and zero logicals of weight $\le 4$; $`d_X`$ is not claimed.)*

## Construction
Over $`\mathbb{F}_2^8`$, puncturing plain $\mathrm{RM}(2,8)$ at $d=5$ is limited to $k \le 3$ because its dual weight-8 words are $3$-flats and any $4$ points lie in a common $3$-flat. Adding a $3$-wise non-covering intersecting family $T$ of $10$ cubic monomials (`47` monomials total in $F$) eliminates dual $3$-flats whose direction matrices have a nonzero $3 \times 3$ minor on rows in $A \in T$, allowing puncturing at $12$ coordinates `P = [0, 114, 76, 137, 54, 213, 195, 230, 248, 146, 237, 43]` while keeping $`\mathrm{wt}(g) \equiv 0 \pmod 2`$ on $`G_0`$ (`35` rows) and $`\mathrm{wt}(g) \equiv 7 \pmod 8`$ on $`G_1`$ (`12` rows).

## Standalone Verification
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
`verify.py` (Python 3 + `python-sat`, `~40s`) verifies `SHA256SUMS`, exact triorthogonality on all `47` rows / `1,081` pairs / `16,215` triples, CSS orthogonality $`H_X H_Z^\top \equiv 0 \pmod 2`$, exact rank `k = 12`, mod-8 transversal-$T$ phase identity, **two independent exact $`d_Z = 5`$ proofs** (meet-in-the-middle exhaustive enumeration of weights $\le 4$ AND `Cadical153` SAT UNSAT at weight $\le 4$) plus explicit weight-5 witness `[0, 2, 108, 133, 238]`, knapsack SOTA gate, and `13/13` planted negative controls.
