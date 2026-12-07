# Compact $d_Z = 5$ Pure-$T$ Magic-State Distillation Factories: `[[839, 131, 5]]` ($`\gamma = 1.1538`$) and `[[838, 130, 5]]` ($`\gamma = 1.1578`$)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

We construct two explicit generalized triorthogonal pure-$T$ magic-state distillation codes that improve the $`d_Z \ge 5`$, $`n \le 839`$ regime over the Jain–Wills–Singh catalogue (`arXiv:2610.06535v1`, `magic-state-factory-repo` commit `7f738166`, and `pure-t-msd-frontier` commit `750fc6cf`), where the prior best overhead was `[[838, 122, 5]]` ($`\gamma = 1.1973`$):

| Code $`[[n, k, d_Z]]`$ | Overhead $`\gamma = \log(n/k)/\log(d_Z)`$ | $T$-gates / logical | Prior Best in Window ($`d' \ge 5, n' \le n`$) | Certificate |
|---|---:|---:|---|---|
| **`[[839, 131, 5]]`** | **`1.1538`** | `6.40` | `[[838, 122, 5]]` (`1.1973`) | [cert_C844_128_5.b2i0s3.json](certs/cert_C844_128_5.b2i0s3.json) |
| **`[[838, 130, 5]]`** | **`1.1578`** | `6.45` | `[[838, 122, 5]]` (`1.1973`) | [cert_C844_128_5.b2i0s1.b2i0s21.json](certs/cert_C844_128_5.b2i0s1.b2i0s21.json) |

Both codes are non-dominated in the $`(n, k, d_Z)`$ frontier (including direct-sum closures) and strictly improve the distillation overhead $`\gamma`$ for $`n' \le 839`$ ($`838`$) and $`d' \ge 5`$. Note that larger codes such as `[[850, 128, 6]]` ($`\gamma = 1.0566`$) and `[[879, 145, 5]]` ($`\gamma = 1.1200`$) achieve lower $`\gamma`$ at $`n > 839`$.

## Verification

Run the standalone Python verifier (`numpy` + `python-sat`):

```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` validates `SHA256SUMS`, checks triorthogonality, CSS commutativity ($`H_X H_Z^T = 0`$), exact logical count $k$, exact $`\mathbb{Z}_8`$ phase-polynomial identity, exact meet-in-the-middle distance $`d_Z = 5`$ (plus weight-5 logical witnesses), strict Pareto and $`\gamma`$ dominance over all 861 known $`d \ge 3`$ pure-$T$ codes (across all $`d' \ge d`$), and rejects `21/21` planted negative controls.

An independent class-multiset cube-and-conquer CaDiCaL 1.5.3 SAT proof script is also provided in [src/satms.py](src/satms.py) (13,276 UNSAT instances covering all weight $`\le 4`$ supports; reproducible via `python3 src/satms.py certs/cert_C844_128_5.b2i0s3.json 4 6 <part> 4 1` for `<part>` in `0..3`).
