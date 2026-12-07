# $`\mathrm{GF}(2^8)`$ Ancilla-Free Multiplication at $T = 107$ (`P = 0x11b`)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

We establish a strict new ancilla-free ($24$-qubit) Clifford+T upper bound **`T = 107`** for multiplication in $`\mathrm{GF}(2^8)`$ (`P = 0x11b`, $`x^8 + x^4 + x^3 + x + 1`$, CNOT-isomorphic to any irreducible degree-$8$ polynomial over $`\mathbb{F}_2`$, including `0x11d`), together with an exact orbit-symmetric **`T = 108`** certificate (`gf2_8_T108_sym.txt`), beating all published 2024–2026 baselines (`123` T) by **`-16` T** (`-13.0%`) and improving upon our prior `113` T record ([`30-quantum-gf2m-tcount`](../30-quantum-gf2m-tcount/)) by **`-6` T**.

## SOTA Comparison

| Method / Source | Polynomial | Ancilla-Free $T$-Count | Margin of `T = 107` | Artifact / Reference |
| :--- | :---: | :---: | :---: | :--- |
| `AlphaTensor-Quantum` (`arXiv:2402.14396`) | `0x11b` / iso | `168` | **$-61$ T** (`-36.3%`) | `arXiv:2603.29894v2` Table 1 |
| `FastTODD` (`arXiv:2407.08695v2`) | iso | `123` | **$-16$ T** (`-13.0%`) | `arXiv:2603.29894v2` Table 1 |
| `VarTODD + GigaEvo` (`arXiv:2603.29894v2`) | iso | `123` | **$-16$ T** (`-13.0%`) | `arXiv:2603.29894v2` Table 1 |
| Prior record ([`30-quantum-gf2m-tcount`](../30-quantum-gf2m-tcount/)) | `0x11d` (iso) | `113` | **$-6$ T** (`-5.3%`) | `WIN_gf2_8.txt` |
| Symmetric orbit MITM (`⟨F⁴, C, S, μ₃⟩`) | `0x11b` | **108** | — | [gf2_8_T108_sym.txt](gf2_8_T108_sym.txt) |
| **Kicked TODD from `108` (`this work`)** | `0x11b` | **107** | **New global record** | [gf2_8_T107.txt](gf2_8_T107.txt) |

## Method
1. **Subfield-Symmetry Quotient Orbit Meet-in-the-Middle (`T = 108`):** Under the order-36 symmetry group $`\langle F^4, C, S, \mu_3 \rangle`$ acting on the $24$-bit parity space (`471,995` orbits, `428` distinct cubic equations of rank `64`), exact meet-in-the-middle search (`mitm5`) over $2$–$4$ size-18 orbits plus a small-orbit quotient component (`<= 39`) proves `108` is achievable (and exact minimum within that sub-class) in [gf2_8_T108_sym.txt](gf2_8_T108_sym.txt).
2. **Kicked TODD (`T = 107`):** Running kicked TODD (`todd64d`) from the symmetric `108` certificate drops the $T$-count to **`107`** ([gf2_8_T107.txt](gf2_8_T107.txt)).

## Standalone Verification
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
`verify.py` (Python 3 + `numpy`) checks `SHA256SUMS`, Rabin irreducibility of `0x11b`, exact $`\mathbb{F}_2`$ degree-1/2/3 signatures on both `gf2_8_T107.txt` and `gf2_8_T108_sym.txt`, **exhaustive mod-8 phase verification across all $`2^{24} = 16{,}777{,}216`$ computational basis states** confirming equality with an `S`/`CZ` Clifford residual and `+1` global phase, and rejects `8/8` planted negative controls (`NC1`–`NC8`).
