# Weight-6 CSS qLDPC `(k >= 24, d = 20)` Pareto Frontier: `[[448, 24, 20]]` ($`kd^2/n = 21.43`$)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Companion `d = 20` Codes:** See [`57-qldpc-weight6-360-20-20`](../57-qldpc-weight6-360-20-20/) for our peak $`kd^2/n = 22.22`$ non-abelian `LP-22` **`[[360, 20, 20]]`** code (`k = 20`), and [`56-qldpc-weight6-372-20-20`](../56-qldpc-weight6-372-20-20/) for **`[[372, 20, 20]]`** (`comm2x2` $`\mathbb{Z}_{93}`$). This package extends the weight-6 `d = 20` Pareto frontier to **`k = 24`** (`+4` logical qubits / `+20%` over `56`/`57`).

**Author:** Alexander LaVerdi

An exact-distance-proved, $(3,6)$-biregular CSS quantum LDPC code **`[[448, 24, 20]]`** ($w = 6$, uniform column weight $3$, connected Tanner graph, $`kd^2/n = 21.4286`$), constructed from a **commuting $2 \times 2$ adjugate matrix-polynomial CSS ansatz** over the non-cyclic abelian group algebra $`\mathbb{F}_2[C_4 \times C_{28}]`$.

## Algebraic Construction

Over the abelian group algebra $`R = \mathbb{F}_2[C_4 \times C_{28}]`$ ($m = 112$, $n = 4m = 448$, `mode = 1`), define
$$A = \begin{pmatrix} 1 + x^1 & x^{68} \\ x^{53} & 1 + x^{34} \end{pmatrix}, \qquad B = \begin{pmatrix} x^{45} + x^{34} & x^{68} \\ x^{53} & x^{45} + x^1 \end{pmatrix},$$
and set $`H_X = [A \mid B]`$ and $`H_Z = [B^\top \mid A^\top]`$. Since $`B = (x^{45} + x^1 + x^{34}) I_2 + A`$ in the commutative ring $R$, $AB = BA$ holds identically and $`H_X H_Z^\top = AB + BA = 0 \pmod 2`$.

## Exact Verification Summary

- **Code parameters:** `[[448, 24, 20]]`, $`\operatorname{rank}_{\mathbb{F}_2}(H_X) = \operatorname{rank}_{\mathbb{F}_2}(H_Z) = 212`$, $k = 448 - 212 - 212 = 24$.
- **Regularity & connectivity:** Row weights uniformly $6$ ($w = 6$), column weights uniformly $3$, single connected Tanner component over all $448$ qubits.
- **Symmetry:** Verified $2$ explicit stabilizer automorphism generators generating a subgroup of order $112$ ($`C_4 \times C_{28}`$ block translations acting in $4$ qubit orbits of size $112$).
- **Exact distance proof:** Connected-cluster orbit-branched leaf partition (`cluster_split.cpp`, `stop_rem=2`) combined with `Cadical195` proves `UNSAT` at weight $\le 19$ on **both** $Z$ (`7,331` leaves) and $X$ (`7,420` leaves) sectors; explicit weight-$20$ logical witnesses establish $`d_Z = d_X = d = 20`$ (`witness_Z` and `witness_X` in [code_448_24_20.json](codes/code_448_24_20.json), following `56`/`57` sector naming).
- **Negative controls:** `verify.py` verifies `SHA256SUMS` and rejects all $7$ planted negative controls (including `neg6`, a valid $(3,6)$-regular connected $`C_4 \times C_{28}`$ mutant falsely claiming $d=12$ and caught directly by `cluster_split` + `Cadical195` SAT at weight $10$).

## Live SOTA Comparison (Weight-6 CSS qLDPC)

| Source / Code | $w$ | `[[n, k, d]]` | $`kd^2/n`$ | Exact $d$? | Comparison vs `[[448, 24, 20]]` |
|---|---|---|---|---|---|
| **This package** (`comm2x2` $`C_4 \times C_{28}`$) | **$6$** | **`[[448, 24, 20]]`** | **$21.43$** | **Yes (`Cadical195`)** | **`(k >= 24, d = 20)` Pareto frontier** |
| Companion ([`57-qldpc-weight6-360-20-20`](../57-qldpc-weight6-360-20-20/), `LP-22`) | $6$ | `[[360, 20, 20]]` | **$22.22$** | Yes (`Cadical195`) | **`+4` logical qubits (`+20%`)** at $d=20$ |
| Companion ([`56-qldpc-weight6-372-20-20`](../56-qldpc-weight6-372-20-20/), `comm2x2` $`\mathbb{Z}_{93}`$) | $6$ | `[[372, 20, 20]]` | $21.51$ | Yes (`Cadical195`) | **`+4` logical qubits (`+20%`)** at $d=20$ |
| Liang et al., *PRX Quantum* 2025 (`arXiv:2503.03827`, Table VIII) | $6$ | `[[372, 14, 20]]` | $15.05$ | Yes | **`+10` logical qubits (`+71.4%`)** at $d=20$ ($+6.38$ $`kd^2/n`$) |
| Qian & Li, 2026 (`arXiv:2608.08996v1`, Sec. 3.1 / Table 1) | $6$ | `[[336, 12, 20]]` | $14.29$ | Yes | **`+12` logical qubits (`2x` rate)** at $d=20$ ($+7.14$ $`kd^2/n`$) |
| Bravyi et al., *Nature* 2024 (`arXiv:2308.07915`, Table 1) | $6$ | `[[288, 12, 18]]` | $13.50$ | Yes | **`+12 k, +2 d`** ($+7.93$ $`kd^2/n`$) |

*(Bravyi et al. *Nature* 2024 Table 1 also lists an unproved upper-bound candidate `[[784, 24, <=24]]`; here $k = 24$ with proved exact $d = 20$ requires $n = 448$, saving $336$ physical qubits.)*

## Usage

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```

Requires `numpy`, `python-sat` (`Cadical195`), and `g++`. Compiles `cluster_split.cpp` inside a temporary directory and runs all exact distance proofs and `7/7` negative controls.
