# Generalized Triorthogonal Magic-State Distillation Codes at $`d_Z \in \{5, 6\}`$ (`[[66, 2, 5]]`, `[[97, 3, 5]]`, `[[110, 4, 5]]`, `[[134, 2, 6]]`)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
> **Note:** For higher-$k$ $`d_Z \in \{5,6\}`$ factories (including `[[229, 17, 5]]`, which strictly Pareto-dominates `[[244, 12, 5]]` in folder `50`), see [`53-magic-distill-high-yield-d5-d6`](../53-magic-distill-high-yield-d5-d6/).

We present four new pure-$T^{\otimes k}$ generalized triorthogonal magic-state distillation (MSD) codes (`n > 54`) with exact $Z$-distances $`d_Z \in \{5, 6\}`$, explicit minimal-footprint stabilizer/logical parity matrices ($N = k + r$), exact minimum-weight logical-$Z$ witnesses, and standalone executable OpenQASM 2.0 Clifford+T distillation circuits (`{cx, cz, s, sdg, z, t}`):

## Summary & Primary-Source SOTA Comparison

| Code (`[[n, k, d_Z]]`) | Logical Footprint $N = k+r$ | Output State | Exact $`d_Z`$ (Witness) | Overhead $`\gamma = \frac{\log(n/k)}{\log d_Z}`$ | Published Best SOTA (2012–2026) | Margin vs Published Best | Files |
| :--- | :---: | :---: | :---: | :---: | :--- | :--- | :--- |
| **`[[66, 2, 5]]`** (`triorth_66_2_5`) | **18** (`k=2, r=16`) | $T^{\otimes 2}$ (**strongly triorthogonal**: `0 CZ`, `0 S/Z`) | **5** (`wt 5`) | **2.1725** | `[[102, 2, 5]]` ($N=28$, `arXiv:2611.41321v1` Sec. 6 Corollary); `2x[[49, 1, 5]] = [[98, 2, 5]]` ($N=24$, $\gamma=2.418$, Bravyi–Haah 2012 / `arXiv:2609.30860v1` Table 2); `[[68, 2, 4]]` ($N=19$, `arXiv:2611.41321v1`); no $k=2, d=5$ in `arXiv:2610.06535v1` Table V | **$-32\ T$ (`-32.7%`) & $-6$ qubits** vs `[[98,2,5]]`; **$-36\ T$** vs `[[102,2,5]]`; beats `[[68,2,4]]` (`-2 T` at $d=5>4$); beats `[[49,1,5]]` exponent | [triorth_66_2_5.json](certs/triorth_66_2_5.json), [triorth_66_2_5.qasm](circuits/triorth_66_2_5.qasm) |
| **`[[97, 3, 5]]`** (`triorth_97_3_5`) | **23** (`k=3, r=20`) | $T^{\otimes 3}$ | **5** (`wt 5`) | **2.1602** | `[[125, 3, 5]]` ($N=29$, $\gamma=2.318$, Haah–Hastings 2018 / `arXiv:2610.06535v1` Table V `#92`); `[[127, 5, 5]]` restricted to $k=3$ (`127`, `#94`); `3x[[49, 1, 5]] = [[147, 3, 5]]` ($N=36$) | **$-28\ T$ (`-22.4%`) & $-6$ qubits** vs `[[125,3,5]]`; **$-50\ T$** vs `3x[[49,1,5]]`; lower $\gamma$ than `[[49,1,5]]` & `[[125,3,5]]` | [triorth_97_3_5.json](certs/triorth_97_3_5.json), [triorth_97_3_5.qasm](circuits/triorth_97_3_5.qasm) |
| **`[[110, 4, 5]]`** (`triorth_110_4_5`) | **25** (`k=4, r=21`) | $T^{\otimes 4}$ | **5** (`wt 5`) | **2.0598** | `[[127, 5, 5]]` ($N=19$, $\gamma=2.011$) restricted to $k=4$ (`127`, `arXiv:2610.06535v1` Table V `#94`); `[[125, 3, 5]] + [[49, 1, 5]] = [[174, 4, 5]]`; `4x[[49, 1, 5]] = [[196, 4, 5]]` ($N=48$) | **$-17\ T$** vs restricted `[[127,5,5]]`; **$-64\ T$** vs `[[125,3,5]]+[[49,1,5]]`; **$-86\ T$ (`-43.9%`) & $-23$ qubits** vs `4x[[49,1,5]]` | [triorth_110_4_5.json](certs/triorth_110_4_5.json), [triorth_110_4_5.qasm](circuits/triorth_110_4_5.qasm) |
| **`[[134, 2, 6]]`** (`triorth_134_2_6`) | **36** (`k=2, r=34`) | $T^{\otimes 2}$ | **6** (`wt 6`) | **2.3468** | `[[138, 2, 6]]` (`arXiv:2611.41321v1` Sec. 6 Corollary); `2x[[95, 1, 7]] = [[190, 2, 7]]` (`arXiv:2408.12752` Table I); no $k=2, d=6$ in `arXiv:2610.06535v1` Table V | **$-4\ T$** vs `[[138,2,6]]` | [triorth_134_2_6.json](certs/triorth_134_2_6.json), [triorth_134_2_6.qasm](circuits/triorth_134_2_6.qasm) |

*(Per MSD convention in `arXiv:2609.30860v1`, `arXiv:2610.06535v1`, and `arXiv:2611.41321v1`, $`d = d_Z = \min\{\mathrm{wt}(v) : G_0 v = 0,\; G_1 v \neq 0\}`$ certifies phase-error suppression; $`d_X`$ is not claimed.)*

## Method
1. **Distance-Guarded $\phi$-Projected TODD + Anchored $\mathrm{RM}(m-4, m)$ 4-Cube LNS:** Starting from matrix-product constructions of `arXiv:2611.41321v1` (Proposition III.14 / Section 6 Corollary) using a verified `[[17, 1, 5]]` doubly-even self-orthogonal CSS seed and the `[23, 11, 8]` Golay even subcode (plus `[[49, 1, 5]]` doubling from `arXiv:2408.12752`), we run exact $`(S_1, S_2, S_3)`$-preserving TODD coset reductions and anchored 4-cube moves guarded at every step by an exact meet-in-the-middle $`d_Z`$ invariant, followed by $`\mathbb{F}_2`$ stabilizer row-basis compression to minimal logical footprint $N = k + r$.
2. **Clifford+T Synthesis:** Nearest-neighbor parity synthesis yields standalone OpenQASM 2.0 circuits (`triorth_66_2_5.qasm`: `276 CX, 66 T, 0 CZ, 0 S/Z`).

## Standalone Verification
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
`verify.py` verifies `SHA256SUMS`, full $`\mathbb{F}_2`$ ranks (`rk(G0)=r`, `rk([G1;G0])=k+r`), exhaustive generalized triorthogonality and $T^{\otimes k}$ phase polynomial, **two independent exact $`d_Z`$ proofs** (a standalone C combinatorial meet-in-the-middle checker and an independent `Cadical195` SAT UNSAT proof for $`\mathrm{wt}(v) \le d_Z - 1`$) plus explicit weight-$`d_Z`$ witnesses, exact exhaustive $`2^{18} = 262{,}144`$-state $`\mathbb{Z}_8`$ verification of `triorth_66_2_5.qasm`, symbolic $`\mathbb{Z}_8`$ + $20{,}000$-sample verification of the larger `.qasm` circuits, and rejects `7/7` planted negative controls (`NC1`–`NC7`).
