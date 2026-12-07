# Distance-7 $T^{\otimes 3}$ (`[[207, 3, 7]]`) and $T^{\otimes 4}$ (`[[248, 4, 7]]`) Magic-State Distillation Factories

**Author:** Alexander LaVerdi

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Status Note:** Live `shubhamj810/magic-state-factory-repo` (commit `7f738166`) already contains exact `[[205, 3, 7]]` and `[[217, 7, 7]]` codes that dominate `[[207, 3, 7]]` and `[[248, 4, 7]]`. This folder is retained as an archival verified construction.
>
> **Companion Distance-7/8 CCZ Factories:** See [`59-magic-distill-d7-ccz`](../59-magic-distill-d7-ccz/) for `[[162, 2, 7]]` ($\mathrm{CCZ}$, `T=162`), `[[242, 6, 6]]` ($\mathrm{CCZ}^{\otimes 2}$, `T=242`), and `[[256, 3, 8]]` ($\mathrm{CCZ}$, `T=256`).

## Summary

We construct two pure-$T^{\otimes k}$ triorthogonal CSS magic-state distillation factories at $Z$-distance $`d_Z = 7`$ below the published 2024–2026 paper baselines listed below (subsequently superseded by newer entries in the live catalog):

| Factory | Output | Physical Qubits $N$ | $T$-count $n$ | $`d_Z`$ | $T/\text{state}$ | Exponent $`\gamma = \frac{\log(n/k)}{\log d_Z}`$ | Witness Weight | Artifacts | Reference / Baseline Comparison |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| **`[[207, 3, 7]]`** | $T^{\otimes 3}$ | **39** | **207** | **7** | **69.00** | **2.1759** | 7 (`[0, 1, 7, 18, 27, 148, 162]`) | [json](certs/triorth_207_3_7.json), [qasm](circuits/triorth_207_3_7.qasm) | Beats $3 \times [[95, 1, 7]] = [[285, 3, 7]]$ (`arXiv:2408.12752` Table I, $N=78$) by **$-78\,T$ and $-39$ qubits**; beats $[[184, 2, 7]] + [[95, 1, 7]] = [[279, 3, 7]]$ (`arXiv:2611.41321v1` + `2408.12752`, $N=73$) by **$-72\,T$ and $-34$ qubits**; beats $[[162, 2, 7]] + [[95, 1, 7]] = [[257, 3, 7]]$ (`59-magic-distill-d7-ccz` + `2408.12752`, $N=64$) by **$-50\,T$ and $-25$ qubits**; beats $3 \times [[127, 1, 7]] = [[381, 3, 7]]$ (`arXiv:2610.06535v1` Table V `#93`, $N=66$) by **$-174\,T$ and $-27$ qubits**. |
| **`[[248, 4, 7]]`** | $T^{\otimes 4}$ | **38** | **248** | **7** | **62.00** | **2.1209** | 7 (`[0, 1, 11, 49, 100, 126, 214]`) | [json](certs/triorth_248_4_7.json), [qasm](circuits/triorth_248_4_7.qasm) | Beats $4 \times [[127, 1, 7]] = [[508, 4, 7]]$ (`#93`, $N=88$) by **$-260\,T$ and $-50$ qubits**; beats $4 \times [[95, 1, 7]] = [[380, 4, 7]]$ ($N=104$) by **$-132\,T$ and $-66$ qubits**; beats $2 \times [[184, 2, 7]] = [[368, 4, 7]]$ (`arXiv:2611.41321v1` Cor. VI.1, $N=94$) by **$-120\,T$ and $-56$ qubits**; beats $2 \times [[162, 2, 7]] = [[324, 4, 7]]$ (`59-`, $N=76$) by **$-76\,T$ and $-38$ qubits**; beats $[[207, 3, 7]] + [[95, 1, 7]] = [[302, 4, 7]]$ ($N=65$) by **$-54\,T$ and $-27$ qubits**. |

Both factories strictly improve the $`d_Z = 7`$ overhead exponent $\gamma$ over `59-magic-distill-d7-ccz` (`[[162, 2, 7]]`, $\gamma = 2.2583$) and `arXiv:2408.12752` (`[[95, 1, 7]]`, $\gamma = 2.3398$).

## Verification

Run the standalone zero-shared-code verifier (`verify.py`):

```bash
python3 verify.py
```

It checks:
1. `SHA256SUMS` integrity across all certificates and OpenQASM 2.0 circuits.
2. Exact $`\mathbb{F}_2`$ ranks ($`\operatorname{rk}(G_1)=k, \operatorname{rk}(G_0)=r, \operatorname{rk}(G)=N`$) and triorthogonality tensors ($`w_1 \equiv 1`$ on $`G_1`$, $`w_1 \equiv 0`$ on $`G_0`$, $`w_2 \equiv 0`$, $`w_3 \equiv 0 \pmod 2`$).
3. Exact Bloom-accelerated C meet-in-the-middle proof of $\mathrm{UNSAT}$ for all weight $\le 6$ logical $Z$-errors ($`d_Z \ge 7`$), plus explicit weight-7 logical $Z$ witnesses ($`d_Z = 7`$).
4. Exact symbolic $`\mathbb{Z}_8`$ phase-polynomial extraction from the raw OpenQASM 2.0 Clifford+$T$ circuits (`cx`, `t`, `s`, `sdg`, `z`, `cz`), verifying ancilla uncomputation and exact linear phase polynomial $`\sum_{j=0}^{k-1} x_j \pmod 8`$.
5. Seven planted negative controls (`NC1`–`NC7`).
