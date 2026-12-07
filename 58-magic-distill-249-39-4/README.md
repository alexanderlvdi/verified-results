# `[[249, 39, 4]]` Triorthogonal Magic-State Distillation Code ($`\gamma = 1.3373`$)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Subsequent $`d_Z = 4`$ Record:** See [`61-magic-distill-non-triply-even`](../61-magic-distill-non-triply-even/) for **`[[338, 54, 4]]`** ($`\gamma = 1.3230 < 1.3373`$, $+4\,k$ vs $n \le 338$ closure; `58` remains best for $n \le 249$).

**Author:** Alexander LaVerdi

## Summary

We construct an explicit **`[[249, 39, 4]]`** pure-$T$ (logical $`(T^\dagger)^{\otimes 39}`$, Clifford-equivalent to $T^{\otimes 39}$) triorthogonal magic-state distillation (MSD) code on $N = 57$ qubits ($`r = \dim(G_0) = 18`$, $`k = \dim(G_1) = 39`$) with overhead exponent
$`\gamma = \frac{\log(249 / 39)}{\log 4} \approx 1.3373.`$

Under the pure-$T^{\otimes k}$ CSS $Z$-distance convention (`arXiv:2610.06535v1`, `arXiv:2609.30860v1`, and the Jain–Wills–Singh factory catalogue):
- **Beats direct-sum closure ($`n \le 249, d_Z \ge 4`$):** Any direct sum of previously known pure-$T$ codes of length $n \le 249$ and $`d_Z \ge 4`$ achieves at most $k \le 37$ (we achieve $k = 39$, $+2$ logical magic states).
- **Beats best prior $`d_Z = 4`$ yield exponent ($`n \le 249`$):** Strictly improves on `[[243, 37, 4]]` ($`\gamma = 1.3577`$) and our [`46-magic-distill-224-32-4`](../46-magic-distill-224-32-4/) record `[[224, 32, 4]]` ($`\gamma = 1.4037`$).
- **Scope:** Distills $k = 39$ separate single-qubit magic states and certifies CSS phase-error distance $`d_Z = 4`$ ($`d_X`$ is not claimed).

## Construction

Starting from the length-$288$, dimension-$57$ triply-even parent code (`288_57`), puncturing $k = 39$ linearly independent coordinates found via exact meet-in-the-middle column-sum invariant search at $`d_Z = 4`$ leaves $n = 249$ coordinates in [`cert_p288_d4_k39.json`](cert_p288_d4_k39.json).

## Verification

Run the standalone verifier (runtime $\approx 4\text{ s}$, requires `python-sat`):

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` verifies `SHA256SUMS`, exact triorthogonality across all $`\binom{57}{3}`$ row triples, CSS commutation ($`H_X H_Z^\top = 0`$), $k = 39$, exact phase identity (`logical_T_powers = [7]*39`), the weight-$4$ logical-$Z$ witness `[5, 6, 159, 240]`, **both** exact exhaustive meet-in-the-middle enumeration and `Cadical153` SAT `UNSAT` for weight $\le 3$, the live pure-$T$ direct-sum closure & $\gamma$ gate, and $16/16$ planted negative controls.
