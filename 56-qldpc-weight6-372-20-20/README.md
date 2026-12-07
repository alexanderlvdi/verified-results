# Weight-6 qLDPC Breakthrough: `[[372, 20, 20]]` ($`kd^2/n = 21.51`$)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Subsequent Weight-6 Peak (`kd^2/n = 22.22`):** See [`57-qldpc-weight6-360-20-20`](../57-qldpc-weight6-360-20-20/) for our non-abelian `LP-22` **`[[360, 20, 20]]`** code (`-12` fewer qubits at identical $k=20, d=20$; keep `56` intact for the commuting $2 \times 2$ adjugate $`\mathbb{Z}_{93}`$ ansatz).

**Author:** Alexander LaVerdi

An exact-distance-proved, $(3,6)$-biregular CSS quantum LDPC code **`[[372, 20, 20]]`** ($w = 6$, uniform column weight $3$, connected Tanner graph, $`kd^2/n = 21.5054`$), constructed from a **commuting $2 \times 2$ adjugate matrix-polynomial CSS ansatz** over $`\mathbb{F}_2[\mathbb{Z}_{93}]`$.

## Algebraic Construction

Over the group algebra $`R = \mathbb{F}_2[\mathbb{Z}_{93}]`$ ($m = 93$, $n = 4m = 372$), define
$$M = \begin{pmatrix} x^2 & x^{75} \\ x^7 & x^{26} \end{pmatrix}, \qquad A = I_2 + M = \begin{pmatrix} 1 + x^2 & x^{75} \\ x^7 & 1 + x^{26} \end{pmatrix},$$
$$B = x^{38} I_2 + \operatorname{adj}(x^7 M) = \begin{pmatrix} x^{38} + x^{33} & x^{82} \\ x^{14} & x^{38} + x^9 \end{pmatrix},$$
and set $`H_X = [A \mid B]`$ and $`H_Z = [B^\top \mid A^\top]`$. Since $`\operatorname{adj}(M) = \operatorname{tr}(M) I_2 + M`$ for any $2 \times 2$ matrix over a commutative ring, $`B = (x^{38} + x^9 + x^{33}) I_2 + x^7 M`$ is a polynomial in $M$, so $AB = BA$ holds identically and
$$H_X H_Z^\top = A (B^\top)^\top + B (A^\top)^\top = AB + BA = 0 \pmod 2.$$
Unlike Lifted Product `LP-22` codes (where $`B = b I_2`$ is scalar-diagonal), $B$ has non-zero off-diagonal blocks ($x^{82}, x^{14}$).

## Exact Verification Summary

- **Code parameters:** `[[372, 20, 20]]`, $`\operatorname{rank}_{\mathbb{F}_2}(H_X) = \operatorname{rank}_{\mathbb{F}_2}(H_Z) = 176`$, $k = 372 - 176 - 176 = 20$.
- **Regularity & connectivity:** Row weights uniformly $6$ ($w = 6$), column weights uniformly $3$, single connected Tanner component over all $372$ qubits.
- **Symmetry:** Invariant under the cyclic block-shift permutation $x \mapsto x + 1 \pmod{93}$ across all $4$ blocks ($|\mathrm{Aut}| \ge 93$, $4$ qubit orbits of size $93$).
- **Exact distance proof:** Connected-cluster orbit-branched leaf partition (`cluster_split.cpp`, `stop_rem=2`) combined with `Cadical195` proves `UNSAT` at weight $\le 19$ on **both** $Z$ (`7,583` leaves) and $X$ (`7,846` leaves) sectors; explicit weight-$20$ logical witnesses `witness_Z` and `witness_X` establish $`d_Z = d_X = d = 20`$ exactly.
- **Negative controls:** `verify.py` verifies `SHA256SUMS` and rejects all $7$ planted negative controls (including `neg6`, a valid $(3,6)$-regular connected $`\mathbb{Z}_{93}`$ `LP-22` `[[372, 10, <=14]]` code falsely claiming $d=16$ and caught directly by `cluster_split` + `Cadical195` SAT).

## Live SOTA Comparison (Weight-6 CSS qLDPC)

| Source / Code | $w$ | `[[n, k, d]]` | $`kd^2/n`$ | Exact $d$? | Comparison vs `[[372, 20, 20]]` |
|---|---|---|---|---|---|
| **This package** (`comm2x2` $`\mathbb{Z}_{93}`$) | **$6$** | **`[[372, 20, 20]]`** | **$21.51$** | **Yes (`Cadical195`)** | — |
| Prior verified ([`47-qldpc-weight6-340-16-20`](../47-qldpc-weight6-340-16-20/), `LP-22`) | $6$ | `[[340, 16, 20]]` | $18.82$ | Yes (`Cadical195`) | $+4$ logical qubits at $d=20$ ($+2.69$ $`kd^2/n`$) |
| Prior verified ([`42-qldpc-weight6-280-12-20`](../42-qldpc-weight6-280-12-20/), `LP-22`) | $6$ | `[[280, 12, 20]]` | $17.14$ | Yes (`Cadical195`) | $+8$ logical qubits at $d=20$ ($+4.37$ $`kd^2/n`$) |
| Liang et al., *PRX Quantum* 2025 (`arXiv:2503.03827`, Tables 4 & 8) | $6$ | `[[340, 16, 18]]` | $15.25$ | Yes | $+4$ qubits, $+2$ distance ($+6.26$ $`kd^2/n`$) |
| Liang et al., *PRX Quantum* 2025 (`arXiv:2503.03827`, Table 8) | $6$ | `[[372, 14, 20]]` | $15.05$ | Yes | **Same $n=372, d=20$, $+6$ qubits ($+42.9\%$ rate)** |
| Qian & Li, 2026 (`arXiv:2608.08996v1`, Sec. 3.1 / Table 1) | $6$ | `[[336, 12, 20]]` | $14.29$ | Yes | $+8$ logical qubits at $d=20$ ($+7.22$ $`kd^2/n`$) |
| Bravyi et al., *Nature* 2024 (`arXiv:2308.07915`, Table 1) | $6$ | `[[288, 12, 18]]` | $13.50$ | Yes | $+8$ qubits, $+2$ distance ($+8.01$ $`kd^2/n`$) |
| Bravyi et al., *Nature* 2024 (`arXiv:2308.07915`, Table 1) | $6$ | `[[144, 12, 12]]` | $12.00$ | Yes | $+8$ qubits, $+8$ distance ($+9.51$ $`kd^2/n`$) |
| Qian & Li, 2026 (`arXiv:2608.08996v1`, Sec. 3.1, $w=7$) | $7$ | `[[288, 16, 18]]` | $18.00$ | Yes | Higher $`kd^2/n`$ at strictly lower weight $w=6$ |
| Qian & Li, 2026 (`arXiv:2608.08996v1`, Sec. 3.1, $w=9$) | $9$ | `[[288, 18, 18]]` | $20.25$ | Yes | Higher $`kd^2/n`$ at strictly lower weight $w=6$ |

*(Unproved upper-bound candidates in the literature such as `[[360, 12, <=24]]` and `[[784, 24, <=24]]` in `arXiv:2308.07915` lack exact distance proofs and are not counted as proved distances.)*

## Usage

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```
