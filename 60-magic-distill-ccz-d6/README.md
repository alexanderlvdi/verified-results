# Distance-6 $\mathrm{CCZ}^{\otimes 3}$ (`[[346, 9, 6]]`) and $\mathrm{CCZ}^{\otimes 4}$ (`[[446, 12, 6]]`) Magic-State Distillation Factories

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

We construct two compact distance-6 multi-$\mathrm{CCZ}$ generalized triorthogonal CSS magic-state distillation factories strictly dominating all composite constructions from `arXiv:2610.06535v1` Table VI and [`59-magic-distill-d7-ccz`](../59-magic-distill-d7-ccz/) (`[[242, 6, 6]]`) in the $N < 40, n < 512$ regime:

| Factory | Output | Physical Qubits $N$ | $T$-count $n$ | $`d_Z`$ | $T/\mathrm{CCZ}$ | Witness Weight | Reference / Baseline Comparison | Files |
| --- | --- | ---: | ---: | ---: | ---: | --- | --- | --- |
| **`[[346, 9, 6]]`** | $\mathrm{CCZ}^{\otimes 3}$ | **35** | **346** | **6** | **115.33** | 6 (`[0, 1, 2, 5, 8, 10]`) | Beats $3 \times [[128, 3, 6]] = [[384, 9, 6]]$ (`arXiv:2610.06535v1` Table VI `#258`, $N=54$) by **$-38\,T$ and $-19$ qubits**; beats `#277 + #258` ($N=41$) by **$-38\,T$ and $-6$ qubits**; beats `[[242, 6, 6]] + [[128, 3, 6]] = [[370, 9, 6]]` ($N=47$) by **$-24\,T$ and $-12$ qubits**. | [json](certs/ccz3_346_9_6.json), [qasm](circuits/ccz3_346_9_6.qasm) |
| **`[[446, 12, 6]]`** | $\mathrm{CCZ}^{\otimes 4}$ | **39** | **446** | **6** | **111.50** | 6 (`[0, 1, 5, 61, 324, 418]`) | Beats $4 \times [[128, 3, 6]] = [[512, 12, 6]]$ (`#258`, $N=72$) and $2 \times [[256, 6, 6]] = [[512, 12, 6]]$ (`#277`, $N=46$) by **$-66\,T$**; beats $2 \times [[242, 6, 6]] = [[484, 12, 6]]$ ($N=58$) by **$-38\,T$ and $-19$ qubits**; beats `[[346, 9, 6]] + [[128, 3, 6]] = [[474, 12, 6]]` ($N=53$) by **$-28\,T$ and $-14$ qubits**. | [json](certs/ccz4_446_12_6.json), [qasm](circuits/ccz4_446_12_6.qasm) |

*(Note on scope: `arXiv:2610.06535v1` Table VI `#284` reports a larger blocksize $13$-$\mathrm{CCZ}$ factory `[[512, 39, >=6]]` at $N=85, n=512$ ($39.38\,T/\mathrm{CCZ}$); in the sub-512 / $N<40$ regime for $3$ and $4$ $\mathrm{CCZ}$ outputs, Table VI has no intermediate entries between `#277 [[256, 6, 6]]` and `#284 [[512, 39, >=6]]`.)*

## Verification

Run the standalone zero-shared-code verifier (`verify.py`, runtime $< 10\text{ s}$):

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```

It checks:
1. `SHA256SUMS` integrity across all certificates and OpenQASM 2.0 circuits.
2. Exact $`\mathbb{F}_2`$ ranks ($`\operatorname{rk}(G_1)=k, \operatorname{rk}(G_0)=r, \operatorname{rk}(G)=N`$) and generalized triorthogonality tensors ($`w_1 \equiv 0`$, $`w_2 \equiv 0`$, and $`w_3 \equiv 1 \pmod 2`$ exclusively on the disjoint $\mathrm{CCZ}$ triples $\{3t, 3t+1, 3t+2\}$).
3. Exact Bloom-accelerated C meet-in-the-middle proof of $\mathrm{UNSAT}$ for all weight $\le 5$ logical $Z$-errors ($`d_Z \ge 6`$), plus explicit weight-6 logical $Z$ witnesses ($`d_Z = 6`$).
4. Exact symbolic $`\mathbb{Z}_8`$ phase-polynomial extraction from the raw OpenQASM 2.0 Clifford+$T$ circuits (`cx`, `t`, `s`, `sdg`, `z`, `cz`), verifying exact ancilla uncomputation and exact cubic polynomial $`\sum_{t=0}^{k/3-1} x_{3t} x_{3t+1} x_{3t+2}`$.
5. Seven planted negative controls (`NC1`–`NC7`) verifying rejection of corrupted digests, broken triorthogonality, inflated distance $`d_Z=7`$, invalid witnesses, dropped $T$/`CZ` gates, and swapped logical triples.
