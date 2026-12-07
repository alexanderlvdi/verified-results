# Compact Pure-$T$ Magic-State Distillation Codes: `[[388, 40, 5]]` ($`\gamma = 1.4118`$) and Three $`d_Z \in \{4, 5\}`$ Factories

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Companion Packages:** Supersedes [`54-magic-distill-393-39-5`](../54-magic-distill-393-39-5/) (`[[393, 39, 5]]`, $\gamma = 1.4354$) with **`[[388, 40, 5]]`** ($`-5\,T, +1\,k, -2`$ physical qubits, $`\gamma = 1.4118`$), and extends [`61-magic-distill-non-triply-even`](../61-magic-distill-non-triply-even/) (`[[276, 22, 5]]` $\to$ `[[274, 22, 5]]`, `[[285, 23, 5]]`, `[[248, 38, 4]]`). [`71-magic-distill-371-41-5`](../71-magic-distill-371-41-5/) (`[[371, 41, 5]]`, `[[273, 23, 5]]`, `[[262, 22, 5]]`) subsequently supersedes the three $`d_Z = 5`$ codes here.

**Author:** Alexander LaVerdi

## Summary

Shortening Bravyi–Haah triorthogonal parents at $s$ coordinates and greedily re-extending inside the Clifford-corrected triorthogonal class (`P^{*3} \subseteq \text{even-weight code}`) creates intermediate-length parent codes between catalogued lengths. Puncturing these shortened-and-extended parents yields **four** new pure-$`T^{\otimes k}`$ generalized triorthogonal magic-state distillation factories (`logical_T_powers` in $`\{1, 3, 5, 7\} \pmod 8`$, Clifford-equivalent to $|T\rangle^{\otimes k}$ under the standard catalogue `pure_t` convention):

| Code $`[[n, k, d_Z]]`$ | Qubits $N = k+r$ | $T/\text{state}$ | Overhead $`\gamma = \log(n/k)/\log d_Z`$ | Witness ($`d_Z`$) | Prior SOTA Baseline ($`n' \le n`$) | Strict Improvement | Certificate |
|---|---:|---:|---:|---|---|---|---|
| **`[[388, 40, 5]]`** | **75** ($r=35$) | **9.70** | **`1.4118`** | `[0, 7, 119, 174, 379]` | `[[393, 39, 5]]` (`54`, $`\gamma=1.4354`$; `n'<=388`: `[[286, 24, 5]]` `1.5396`) | **Dominates `54`**: **`-5 T, +1 k, -2 N`** (`-0.0236` global $\gamma$) | [cert_sx_432_77_s4_r5_d5.json](certs/cert_sx_432_77_s4_r5_d5.json) |
| **`[[285, 23, 5]]`** | 54 ($r=31$) | 12.39 | **`1.5639`** | `[0, 1, 2, 10, 27]` | `[[276, 22, 5]]` (`61`, $`\gamma=1.5716`$), closure $k \le 21$ | **`+2 k` vs closure**, **`-0.0077 γ`** | [cert_sx_310_55_s2_r1_d5.json](certs/cert_sx_310_55_s2_r1_d5.json) |
| **`[[274, 22, 5]]`** | **53** ($r=31$) | 12.45 | **`1.5671`** | `[0, 1, 2, 10, 13]` | `[[276, 22, 5]]` (`61`, $N=54$), `[[208, 16, 5]]` (`1.5937`) | **Dominates `[[276, 22, 5]]`**: **`-2 T, -1 N`**, `+2 k` vs closure | [cert_sx_298_54_s2_r1_d5.json](certs/cert_sx_298_54_s2_r1_d5.json) |
| **`[[248, 38, 4]]`** | **56** ($r=18$) | 6.53 | **`1.3531`** | `[0, 2, 135, 141]` | `[[249, 39, 4]]` (`58`), `n'<=248` best `1.3577` | Shorter (`248 < 249`), **`-0.0046 γ`** in $`n' \le 248`$ | [cert_sx286_d4_k38.json](certs/cert_sx286_d4_k38.json) |

*(Scope notes: `d_Z` is certified while `d_X` is not claimed; pure-$T$ comparison covers all `814` pure-$T$ catalogue rows, `arXiv:2610.06535v1` Table V, `arXiv:2611.41321`, and folders `49`–`61`, with `0` dominating `pure_t` rows for every entry above; mixed `T·CS·CCZ` protocols such as `[[255, 39, 5]]` distil different resource states.)*

## Construction & Verification

Shortening a triorthogonal parent $[N, R]$ at $s$ coordinates preserves triorthogonality on length $N - s$. Since adding any new generator $w$ satisfying $|w| \equiv 0 \pmod 2$, $w \cdot (p \wedge p') = 0$, $`w \cdot (w_a \wedge p) = 0`$, and $`w \cdot (w_a \wedge w_b) = 0`$ is purely linear over $`\mathbb{F}_2`$, iterative nullspace extension recovers $\approx s/2$ dimensions and populates intermediate-length parents (such as `[428, 75]` from `432_77` with $s=4$). Incremental meet-in-the-middle puncturing (`gp2`) then discovers all four certificates.

Run the standalone verifier (`numpy` and `python-sat` required):

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` verifies `SHA256SUMS`, exact triorthogonality over all row triples, CSS commutation ($`H_X H_Z^\top = 0`$), exact rank $k$, exact phase identity (`|x| mod 8`), all four weight-$`d_Z`$ witnesses, exact vectorized NumPy meet-in-the-middle `UNSAT <= d_Z - 1` proofs across all 4 codes (plus `Cadical153` slot-SAT `UNSAT` on the three $n \le 300$ codes, and external ordered-slot `CaDiCaL` SAT `UNSAT` confirmed on `[[388, 40, 5]]`), the live SOTA & direct-sum closure gate, and `19/19` planted negative controls.
