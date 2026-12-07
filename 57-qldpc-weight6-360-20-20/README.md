# Weight-6 Non-Abelian `LP-22` qLDPC Breakthrough: `[[360, 20, 20]]` ($`kd^2/n = 22.22`$)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Higher-Rate `d = 20` Frontier (`k = 24`):** See [`65-qldpc-weight6-448-24-20`](../65-qldpc-weight6-448-24-20/) for our commuting $2 \times 2$ adjugate **`[[448, 24, 20]]`** code (`+4` logical qubits at $d=20$; `57` remains our peak $`kd^2/n = 22.22`$ code).

**Author:** Alexander LaVerdi

An exact-distance-proved, $(3,6)$-biregular CSS quantum LDPC code **`[[360, 20, 20]]`** ($w = 6$, uniform column weight $3$, connected Tanner graph, $`kd^2/n = 22.2222`$), constructed via non-abelian Lifted Product `LP-22` over `SmallGroup(90, 5)` $`\cong C_3 \times C_3 \times D_{10}`$.

## Algebraic Construction

Over the non-abelian group algebra $`\mathbb{F}_2[G]`$ for $`G = \mathrm{SmallGroup}(90, 5) \cong C_3 \times C_3 \times D_{10}`$ ($m = 90$, $n = 4m = 360$, explicit Cayley multiplication table `group_mul_table` stored in `codes/code_360_20_20.json`), set
$$A = \begin{pmatrix} e + g_{59} & g_{11} \\ e & g_{9} + g_{37} \end{pmatrix}, \qquad B = \begin{pmatrix} e + g_{69} + g_{71} \end{pmatrix},$$
with $`H_X = [A_L \mid \operatorname{diag}_2(B_R)]`$ and $`H_Z = [\operatorname{diag}_2(B_R)^\top \mid A_L^\top]`$, where $`A_L`$ acts by left multiplication ($x \mapsto s \cdot x$) and $`B_R`$ acts by right multiplication ($x \mapsto x \cdot t$). Associativity $(s \cdot x) \cdot t = s \cdot (x \cdot t)$ guarantees $`A_L B_R = B_R A_L`$ and hence $`H_X H_Z^\top = 0 \pmod 2`$.

## Exact Verification Summary

- **Code parameters:** `[[360, 20, 20]]`, $`\operatorname{rank}_{\mathbb{F}_2}(H_X) = \operatorname{rank}_{\mathbb{F}_2}(H_Z) = 170`$, $k = 360 - 170 - 170 = 20$.
- **Regularity & connectivity:** Row weights uniformly $6$ ($w = 6$), column weights uniformly $3$, single connected Tanner component over all $360$ qubits.
- **Symmetry:** Verified $2$ explicit automorphism generators generating a subgroup of order $45$ acting in $8$ orbits of size $45$ on the $360$ qubits.
- **Exact distance proof:** Connected-cluster orbit-branched leaf partition (`cluster_split.cpp`, `stop_rem=2`) combined with `Cadical195` proves `UNSAT` at weight $\le 19$ on **both** $Z$ ($8,861$ leaves) and $X$ ($8,745$ leaves) sectors; explicit weight-$20$ logical witnesses `witness_Z` and `witness_X` establish $`d_Z = d_X = d = 20`$ exactly.
- **Negative controls:** `verify.py` verifies `SHA256SUMS` and rejects all $7$ planted negative controls (including `neg6`, a valid $(3,6)$-regular connected `SmallGroup(90, 5)` `LP-22` `[[360, 12, <=10]]` mutant falsely claiming $d=12$ and caught directly by `cluster_split` + `Cadical195` SAT at weight $10$).

## Live SOTA Comparison (Weight-6 CSS qLDPC)

| Source / Code | $w$ | `[[n, k, d]]` | $`kd^2/n`$ | Exact $d$? | Comparison vs `[[360, 20, 20]]` |
|---|---|---|---|---|---|
| **This package** (`LP-22`, $`C_3\times C_3\times D_{10}`$) | **$6$** | **`[[360, 20, 20]]`** | **$22.22$** | **Yes (`Cadical195`)** | — |
| Prior verified ([`56-qldpc-weight6-372-20-20`](../56-qldpc-weight6-372-20-20/), `comm2x2` $`\mathbb{Z}_{93}`$) | $6$ | `[[372, 20, 20]]` | $21.51$ | Yes (`Cadical195`) | **$-12$ fewer qubits** at identical $k=20, d=20$ ($+0.72$ $`kd^2/n`$) |
| Prior verified ([`47-qldpc-weight6-340-16-20`](../47-qldpc-weight6-340-16-20/), `LP-22` $`\mathbb{Z}_{85}`$) | $6$ | `[[340, 16, 20]]` | $18.82$ | Yes (`Cadical195`) | $+4$ logical qubits at $d=20$ ($+3.40$ $`kd^2/n`$) |
| Prior verified ([`42-qldpc-weight6-280-12-20`](../42-qldpc-weight6-280-12-20/), `LP-22` $`\mathbb{Z}_{70}`$) | $6$ | `[[280, 12, 20]]` | $17.14$ | Yes (`Cadical195`) | $+8$ logical qubits at $d=20$ ($+5.08$ $`kd^2/n`$) |
| Liang et al., *PRX Quantum* 2025 (`arXiv:2503.03827`, Tables 4 & 8) | $6$ | `[[340, 16, 18]]` | $15.25$ | Yes | $+4$ qubits, $+2$ distance ($+6.97$ $`kd^2/n`$) |
| Liang et al., *PRX Quantum* 2025 (`arXiv:2503.03827`, Table 8) | $6$ | `[[372, 14, 20]]` | $15.05$ | Yes | **$-12$ qubits and $+6$ logical qubits** at $d=20$ |
| Qian & Li, 2026 (`arXiv:2608.08996v1`, Sec. 3.1 / Table 1) | $6$ | `[[336, 12, 20]]` | $14.29$ | Yes | $+8$ logical qubits at $d=20$ ($+7.94$ $`kd^2/n`$) |
| Bravyi et al., *Nature* 2024 (`arXiv:2308.07915`, Table 1) | $6$ | `[[288, 12, 18]]` | $13.50$ | Yes | $+8$ qubits, $+2$ distance ($+8.72$ $`kd^2/n`$) |
| Bravyi et al., *Nature* 2024 (`arXiv:2308.07915`, Table 1) | $6$ | `[[144, 12, 12]]` | $12.00$ | Yes | $+8$ qubits, $+8$ distance ($+10.22$ $`kd^2/n`$) |
| Qian & Li, 2026 (`arXiv:2608.08996v1`, $w=7$) | $7$ | `[[288, 16, 18]]` | $18.00$ | Yes | Higher $`kd^2/n`$ at strictly lower weight $w=6$ |
| Qian & Li, 2026 (`arXiv:2608.08996v1`, $w=9$) | $9$ | `[[288, 18, 18]]` | $20.25$ | Yes | Higher $`kd^2/n`$ at strictly lower weight $w=6$ |

*(At $n=360$, Bravyi et al. *Nature* 2024 Table 1 lists an unproved upper-bound candidate `[[360, 12, <=24]]`; our code achieves $+8$ logical qubits ($k=20$ vs $12$) with exact proved distance $d=20$.)*

## Usage

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```
