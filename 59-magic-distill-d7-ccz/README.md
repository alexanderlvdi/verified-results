# Distance-7 $T^{\otimes 2}$ and Distance-6/8 $\mathrm{CCZ}$ Magic-State Distillation Factories

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Companion Multi-CCZ Factories:** See [`60-magic-distill-ccz-d6`](../60-magic-distill-ccz-d6/) for our $`d_Z = 6`$ $\mathrm{CCZ}^{\otimes 3}$ (`[[346, 9, 6]]`, $115.33\,T/\mathrm{CCZ}$) and $\mathrm{CCZ}^{\otimes 4}$ (`[[446, 12, 6]]`, $111.50\,T/\mathrm{CCZ}$) factories (`59` remains smallest for $k=6, N=29$ and $`d_Z \in \{7, 8\}`$).
>
> **Companion Distance-7 Pure-$T$ Factories:** See [`63-magic-distill-d7-t3-t4`](../63-magic-distill-d7-t3-t4/) for $`d_Z = 7`$ pure-$T^{\otimes 3}$ (`[[207, 3, 7]]`, `N=39`, `69.00 T/state`) and $T^{\otimes 4}$ (`[[248, 4, 7]]`, `N=38`, `62.00 T/state`).

**Author:** Alexander LaVerdi

## Summary

We construct three generalized triorthogonal magic-state distillation factories improving on the $`d_Z = 7`$ pure-$`T^{\otimes k}`$ and $`d_Z \in \{6, 8\}`$ multi-qubit $\mathrm{CCZ}^{\otimes m}$ distillation frontiers:

| Factory | Target State | Code $`[[n, k, d_Z]]`$ | Qubits $N=k+r$ | Cost / Exponent | Prior SOTA Baseline | Improvement | Files |
|---|---|---|---:|---|---|---|---|
| **`triorth_162_2_7`** | $T^{\otimes 2}$ | **`[[162, 2, 7]]`** | 38 ($r=36$) | `81.0 T/state`, $`\gamma = 2.2583`$ | `2x[[95,1,7]] = [[190,2,7]]` (`arXiv:2408.12752` Table I); `[[184,2,7]]` (`arXiv:2611.41321v1` Cor. VI.1); `2x[[127,1,7]] = [[254,2,7]]` (`arXiv:2610.06535v1` Table V `#93`) | **$-28\ T$** vs `[[190,2,7]]`, **$-22\ T$** vs `[[184,2,7]]`, **$-92\ T$** vs `[[254,2,7]]` | [json](certs/triorth_162_2_7.json), [qasm](circuits/triorth_162_2_7.qasm) |
| **`ccz2_242_6_6`** | $\mathrm{CCZ}^{\otimes 2}$ | **`[[242, 6, 6]]`** | 29 ($r=23$) | `121.0 T/CCZ` | `[[256, 6, 6]]` (`arXiv:2610.06535v1` Table VI `#277`, $N=23$); `2x[[128,3,6]]` (`#258`) | **$-14\ T$** (`121` vs `128 T/CCZ`) | [json](certs/ccz2_242_6_6.json), [qasm](circuits/ccz2_242_6_6.qasm) |
| **`ccz1_256_3_8`** | $\mathrm{CCZ}^{\otimes 1}$ | **`[[256, 3, 8]]`** | 28 ($r=25$) | `256.0 T/CCZ` at $`d_Z=8`$ | `[[255, 3, 7]]` (`arXiv:2610.06535v1` Table VI `#273`, $N=38$, $`d_Z=7`$) | **$+1$ distance ($`d_Z=8`$ vs $7$), $-10$ qubits ($28$ vs $38$)** | [json](certs/ccz1_256_3_8.json), [qasm](circuits/ccz1_256_3_8.qasm) |

## Construction

1. **`[[162, 2, 7]]` ($T^{\otimes 2}$):** Starting from the direct sum `2 x [[95, 1, 7]] = [[190, 2, 7]]` (`arXiv:2408.12752`), distance-guarded TODD + 4-cube LNS ($`d_Z \ge 7`$ checked at every move) and stabilizer row-basis compression reduce $T$-count $190 \to 162$ and $N = 52 \to 38$.
2. **`[[242, 6, 6]]` ($\mathrm{CCZ}^{\otimes 2}$):** Over $`\mathbb{F}_{2^7} \cup \{0\}`$ ($n=128$), extended BCH checks $`G_0 = [1, \operatorname{Tr}(x), \operatorname{Tr}(x^3)]`$ ($r=15$) admit a triorthogonal $\mathrm{CCZ}$ triple (`[[128, 3, 6]]`); applying distance-guarded TODD/LNS to `2 x [[128, 3, 6]]` and stabilizer compression yields `[[242, 6, 6]]` ($N=29$).
3. **`[[256, 3, 8]]` ($\mathrm{CCZ}^{\otimes 1}$):** Over $`\mathbb{F}_{2^8} \cup \{0\}`$ ($n=256$), extended BCH checks $`G_0 = [1, \operatorname{Tr}(x), \operatorname{Tr}(x^3), \operatorname{Tr}(x^5)]`$ ($r=25$, $d^\perp = 8$) admit a compatible even-weight triple $`(u_0, u_1, u_2)`$ with $`|u_0 \odot u_1 \odot u_2| \equiv 1 \pmod 2`$, realizing $\mathrm{CCZ}$ at $`d_Z = 8`$ on $N = 28$ qubits.

## Verification

Run the standalone verifier (runtime $\approx 18\text{ s}$):

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` checks `SHA256SUMS`, exact $`\mathbb{F}_2`$ ranks, generalized triorthogonality and cubic phase polynomials ($T^{\otimes k}$ or $\mathrm{CCZ}^{\otimes m}$), exact $`d_Z`$ witnesses (`[0,6,7,14,15,18,19]`, `[0,1,2,4,167,170]`, `[0,1,2,3,4,5,6,7]`), exhaustive Bloom-accelerated C meet-in-the-middle `UNSAT <= d_Z - 1` proofs (incl. $w \le 7$ on `[[256, 3, 8]]`), exact symbolic $`\mathbb{Z}_8`$ phase-polynomial equivalence on all OpenQASM 2.0 `{cx, cz, s, sdg, z, t}` circuits across all $2^N$ computational basis states, and $7/7$ planted negative controls.
