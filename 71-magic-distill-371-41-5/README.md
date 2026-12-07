# Compact Pure-$T$ Magic-State Distillation Factories: `[[371, 41, 5]]` ($`\gamma = 1.3686`$) and Eight $`d_Z \in \{4, 5\}`$ Codes

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

Using $`P`$-anchored shorten-and-re-extend walks on generalized triorthogonal parent codes paired with survival-screened greedy puncturing, we improve the compact ($`n \le 523`$) pure-$T$ distance-$5$ magic-state distillation frontier over our prior `[[388, 40, 5]]` ($`\gamma = 1.4118`$) code in `66-magic-distill-388-40-5/` to **`[[371, 41, 5]]`** ($`\gamma = 1.3686`$, `9.05` $T$-gates per output), using `17` fewer physical qubits and `+1` additional logical qubit. Eight additional non-dominated $`d_Z \in \{4, 5\}`$ pure-$T$ factories at $`n \le 523`$ are included, improving on the Jain–Wills–Singh catalogue (`arXiv:2610.06535v1`, `magic-state-factory-repo` commit `7f738166`) and our prior packages.

| Code $`[[n, k, d_Z]]`$ | Overhead $`\gamma = \log(n/k)/\log(d_Z)`$ | $T$-gates / logical | Prior Best in Regime | Certificate |
|---|---:|---:|---|---|
| **`[[371, 41, 5]]`** | **`1.3686`** | `9.05` | `[[388, 40, 5]]` (`1.4118`, `66-`) | [cert_a_B0.a2s7.a2s1027.json](certs/cert_a_B0.a2s7.a2s1027.json) |
| **`[[273, 23, 5]]`** | **`1.5372`** | `11.87` | `[[285, 23, 5]]` (`1.5641`, `66-`) | [cert_a_C0.a2s19.a2s102.a2s201.json](certs/cert_a_C0.a2s19.a2s102.a2s201.json) |
| **`[[262, 22, 5]]`** | **`1.5393`** | `11.91` | `[[274, 22, 5]]` (`1.5671`, `66-`) | [cert_a_D0.a2s7.a2s313.json](certs/cert_a_D0.a2s7.a2s313.json) |
| **`[[366, 36, 5]]`** | **`1.4411`** | `10.17` | `[[273, 23, 5]]` (`1.5372` in window) | [cert_B.b10i0s31.json](certs/cert_B.b10i0s31.json) |
| **`[[523, 61, 5]]`** | **`1.3350`** | `8.57` | `[[524, 62, 5]]` (`1.3260` catalogue) | [cert_C524.b2i0s1.json](certs/cert_C524.b2i0s1.json) |
| **`[[336, 54, 4]]`** | **`1.3187`** | `6.22` | `[[338, 54, 4]]` (`1.3230`, `61-`) | [cert_a_E1.json](certs/cert_a_E1.json) |
| **`[[406, 72, 4]]`** | **`1.2478`** | `5.64` | `[[407, 73, 4]]` (`1.2395` catalogue) | [cert_a_L1x.json](certs/cert_a_L1x.json) |
| **`[[404, 70, 4]]`** | **`1.2643`** | `5.77` | `[[336, 54, 4]]` (`1.3187` in window) | [cert_L1x.b4i0s51.json](certs/cert_L1x.b4i0s51.json) |
| **`[[425, 79, 4]]`** | **`1.2138`** | `5.38` | `[[407, 73, 4]]` (`1.2395` in window) | [cert_C429.b8i0s1.json](certs/cert_C429.b8i0s1.json) |

## Verification

Run the standalone Python verifier (`numpy` + `python-sat`):

```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` validates `SHA256SUMS`, checks triorthogonality, CSS commutativity, exact logical count $k$, exact $`\mathbb{Z}_8`$ phase-polynomial identity, exact meet-in-the-middle distance $`d_Z`$ (plus `Cadical153` SAT UNSAT for $`n \le 300`$), strict Pareto/$`\gamma`$ dominance over the catalogue + prior packages, and rejects `12/12` negative controls.
