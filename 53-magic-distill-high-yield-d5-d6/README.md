# High-Yield Distance-5 and Distance-6 Generalized Triorthogonal Magic-State Distillation Factories

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Subsequent $`d_Z = 5`$ Record:** See [`54-magic-distill-393-39-5`](../54-magic-distill-393-39-5/) for our **`[[393, 39, 5]]`** factory ($`\gamma = 1.4354`$, $+13\,k$ over direct-sum closure at $n \le 393$).

**Author:** Alexander LaVerdi

## Summary

We construct four generalized triorthogonal magic-state distillation codes ($U = T^{\otimes k}$ up to Clifford corrections) at CSS $Z$-distance $`d_Z \in \{5, 6\}`$ that strictly improve upon the $n \le 511$ pure-$T^{\otimes k}$ Pareto frontier in `arXiv:2610.06535v1` Table V and our prior [`50-magic-distill-244-12-5`](../50-magic-distill-244-12-5/) (`[[244, 12, 5]]`, $N=47$, $\gamma = 1.8716$):

| Code $`[[n, k, d_Z]]`$ | Qubits $N = k+r$ | Yield Exponent $`\gamma = \log(n/k)/\log d_Z`$ | Prior SOTA Baseline | Improvement | Files |
|---|---:|---:|---|---|---|
| **`[[162, 6, 5]]`** | 26 ($r=20$) | `2.0478` | `[[127,5,5]]+[[49,1,5]] = [[176,6,5]]` (`arXiv:2610.06535v1` Table V `#94+#26`, $N=31$) | **$-14\ T$, $-5$ qubits** | [triorth_162_6_5.json](certs/triorth_162_6_5.json), [qasm](circuits/triorth_162_6_5.qasm) |
| **`[[209, 9, 5]]`** | 30 ($r=21$) | `1.9542` | `[[255, 9, 5]]` (`arXiv:2610.06535v1` Table V `#124`, $N=25$, $\gamma = 2.0781$) | **$-46\ T$** at same $k=9, d=5$ | [triorth_209_9_5.json](certs/triorth_209_9_5.json), [qasm](circuits/triorth_209_9_5.qasm) |
| **`[[229, 17, 5]]`** | 40 ($r=23$) | **`1.6158`** | `[[244, 12, 5]]` (repo `50`, $N=47$, $\gamma=1.8716$); `[[511, 17, 5]]` (`arXiv:2610.06535v1` `#163`, $\gamma=2.1154$) | **Strictly dominates `[[244,12,5]]` ($-15\ T, +5\ k, -7$ qubits); $-282\ T$ vs `[[511,17,5]]`** | [triorth_229_17_5.json](certs/triorth_229_17_5.json), [qasm](circuits/triorth_229_17_5.qasm) |
| **`[[488, 24, 6]]`** | 60 ($r=36$) | **`1.6812`** | `[[496, 16, 6]]` (`arXiv:2610.06535v1` Table V `#159`, $N=78$, $\gamma=1.9163$); `[[248, 8, 6]]` (`#122`, $\gamma=1.9163$); `[[511, 9, \ge 6]]` (`#162`) | **Strictly dominates `[[496,16,6]]` ($-8\ T, +8\ k, -18$ qubits); $-0.2351\ \gamma$** | [triorth_488_24_6.json](certs/triorth_488_24_6.json), [qasm](circuits/triorth_488_24_6.qasm) |

## Construction

1. **Direct-sum TODD + distance-guarded LNS (`[[162, 6, 5]]`, `[[209, 9, 5]]`):** Starting from direct sums of generalized triorthogonal blocks (`[[127, 5, 5]] + [[49, 1, 5]]` and `[[127, 5, 5]] + [[110, 4, 5]]`), distance-preserving LNS/TODD search (`d_Z >= 5` enforced at every move) and stabilizer row-basis compression reduce $T$-count and total qubit count $N$.
2. **Triorthogonal Reed–Muller cubic subcode puncturing + TODD (`[[229, 17, 5]]`, `[[488, 24, 6]]`):** Over $`\mathbb{F}_2^8`$ ($256$ coordinates) and $`\mathbb{F}_2^9`$ ($512$ coordinates), we extend $RM(2,m)$ with a maximal mutually triorthogonal subspace of cubic polynomials inside $RM(3,m)$ ($N=45$ for $m=8$, $N=60$ for $m=9$), puncture $k$ linearly independent coordinates preserving $`d_Z \ge 5`$ or $`d_Z \ge 6`$ (`[[239, 17, 5]]` and `[[488, 24, 6]]`), and apply distance-guarded TODD/LNS + stabilizer compression (`[[239, 17, 5]] -> [[229, 17, 5]]`, $N=45 \to 40$).
3. **Explicit Clifford+$T$ synthesis:** Each certificate in `certs/*.json` compiles to an explicit OpenQASM 2.0 `{cx, cz, s, sdg, z, t}` circuit in `circuits/*.qasm` realizing $T^{\otimes k} \otimes I^{\otimes r}$ with zero ancilla overhead.

## Verification

Run the standalone verifier (runtime $< 6\text{ s}$):

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` independently verifies `SHA256SUMS`, exact $`\mathbb{F}_2`$ ranks ($`\operatorname{rank}(G_1)=k`$, $`\operatorname{rank}(G_0)=r`$, $`\operatorname{rank}([G_1;G_0])=N`$), odd/even row weights and even pairwise/triple intersections, exact $`d_Z`$ witnesses, exhaustive C meet-in-the-middle `UNSAT <= d_Z - 1` distance certification, exact symbolic $`\mathbb{Z}_8`$ phase-polynomial equivalence of every OpenQASM 2.0 circuit across all $2^N$ computational basis states, and 7 planted negative controls.
