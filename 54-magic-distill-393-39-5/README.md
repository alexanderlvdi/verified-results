# `[[393, 39, 5]]` Triorthogonal Magic-State Distillation Code (`γ = 1.4354`)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Superseded by [`71-magic-distill-371-41-5`](../71-magic-distill-371-41-5/) (`[[371, 41, 5]]`, $`\gamma = 1.3686`$) and [`66-magic-distill-388-40-5`](../66-magic-distill-388-40-5/) (`[[388, 40, 5]]`):** See [`71-magic-distill-371-41-5`](../71-magic-distill-371-41-5/) (`[[371, 41, 5]]`, $`9.05\,T/\text{state}`$, $`\gamma = 1.3686`$) and [`66-magic-distill-388-40-5`](../66-magic-distill-388-40-5/) (`[[388, 40, 5]]`, `N = 75`, $`9.70\,T/\text{state}`$, $`\gamma = 1.4118`$) for strictly dominating parameters; this folder preserves the triply-even `[[432, 77]]` parent construction.
>
> **Companion $`d_Z = 5`$ Non-Triply-Even Factories ($`n \le 365`$):** See [`61-magic-distill-non-triply-even`](../61-magic-distill-non-triply-even/) for `[[286, 24, 5]]` ($`\gamma=1.5396`$), `[[276, 22, 5]]`, `[[365, 29, 5]]`, and `[[349, 27, 5]]`.

**Author:** Alexander LaVerdi

## Summary

We construct an explicit **`[[393, 39, 5]]`** pure-$T$ (logical $`(T^\dagger)^{\otimes 39}`$, Clifford-equivalent to $T^{\otimes 39}$) triorthogonal magic-state distillation (MSD) code on $N = 77$ qubits ($`r = \dim(G_0) = 38`$, $`k = \dim(G_1) = 39`$) with overhead exponent
$`\gamma = \frac{\log(393 / 39)}{\log 5} \approx 1.4354.`$

Under the pure-$T^{\otimes k}$ CSS $Z$-distance convention (`arXiv:2610.06535v1`, `arXiv:2609.30860v1`, and the Jain–Wills–Singh factory catalogue):
- **Beats direct-sum closure ($`n \le 393, d_Z \ge 5`$):** Any direct sum of previously known pure-$T$ codes of length $n \le 393$ and $`d_Z \ge 5`$ achieves at most $k \le 26$ (we achieve $k = 39$, $+13$ logical magic states).
- **Beats best prior $`d_Z = 5`$ yield exponent ($`n \le 393`$):** Strictly improves on `[[208, 16, 5]]` ($`\gamma = 1.5937`$), our [`53-magic-distill-high-yield-d5-d6`](../53-magic-distill-high-yield-d5-d6/) record `[[229, 17, 5]]` ($`\gamma = 1.6158`$), and `[[357, 25, 5]]` ($`\gamma = 1.6522`$).
- **Scope:** Distills $k = 39$ separate single-qubit magic states (distinct from mixed `T`/`CS`/`CCZ` protocols such as `[[255, 39, 5]]`), and certifies CSS phase-error distance $`d_Z = 5`$ ($`d_X`$ is not claimed).

## Construction

Starting from the catalogue's `[[374, 58, 4]]` code, we reconstruct its length-$432$, dimension-$77$ triply-even parent code (every row weight $\equiv 0 \pmod 8$, every pair overlap $\equiv 0 \pmod 4$, every triple overlap even; previously catalogued only at $`d_Z = 4`$ as `[[374, 58, 4]]` and $`d_Z = 6`$ as `[[416, 16, 6]]`). Puncturing $k = 39$ linearly independent coordinates chosen via exact meet-in-the-middle column-sum invariant search at $`d_Z = 5`$ leaves $n = 393$ coordinates in [`cert_p432_d5_k39.json`](cert_p432_d5_k39.json).

## Verification

Run the standalone verifier (runtime $\approx 12\text{ s}$, requires `python-sat`):

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` verifies `SHA256SUMS`, exact triorthogonality across all $`\binom{77}{3} = 76{,}076`$ row triples, CSS commutation ($`H_X H_Z^\top = 0`$), $k = 39$, exact phase identity (`logical_T_powers = [7]*39`), the weight-$5$ logical-$Z$ witness `[0, 1, 5, 144, 350]`, an exact exhaustive meet-in-the-middle `UNSAT` proof for weight $\le 4$, the live pure-$T$ direct-sum closure & $\gamma$ gate, and $16/16$ planted negative controls.
