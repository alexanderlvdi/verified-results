# $`\mathrm{GF}(2^{12})`$ Ancilla-Free Multiplication at $T = 189$ (`P = 0x1053`)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

We establish a strict new ancilla-free ($36$-qubit) Clifford+$T$ upper bound **`T = 189`** for multiplication in $`\mathrm{GF}(2^{12})`$ (`P = 0x1053`, $`x^{12} + x^6 + x^4 + x + 1`$, CNOT-isomorphic to any irreducible degree-$12$ polynomial over $`\mathbb{F}_2`$). This improves upon all published 2024–2026 baselines (`243` T in `arXiv:2603.29894v2` Table 1; `281` T for `FastTODD` in `gf_comparison.csv`) by **`-54` T** (`-22.2%`) and lowers our prior **`195` T** Toom–Cook tower record in [`30-quantum-gf2m-tcount`](../30-quantum-gf2m-tcount/) by **`-6` T**.

## SOTA Comparison

| Method / Source | Polynomial | Ancilla-Free $T$-Count | Margin of `T = 189` | Artifact / Reference |
| :--- | :---: | :---: | :---: | :--- |
| `FastTODD` (`gf2^12_126410`) | `0x1053` | `281` | **$-92$ T** (`-32.7%`) | `VarTodd gf_comparison.csv` |
| `VarTODD + GigaEvo V` | `0x1053` / iso | `243` | **$-54$ T** (`-22.2%`) | `arXiv:2603.29894v2` Table 1 |
| Prior record ([`30-quantum-gf2m-tcount`](../30-quantum-gf2m-tcount/)) | `0x1053` | `195` | **$-6$ T** (`-3.1%`) | `circuits/gf2_12_T195.qasm` |
| **Kicked TODD from `195` (`this work`)** | `0x1053` | **189** | **New global record** | [gf2_12_T189.txt](gf2_12_T189.txt) |

## Method

Starting from the $5$-point Toom–Cook $`\mathbb{F}_{16}^3`$ tower multiplier ($5 \times 39 = 195$ $T$ gates over `P = 0x1053` from [`30-quantum-gf2m-tcount`](../30-quantum-gf2m-tcount/)), applying global kicked TODD optimization (`KICK=1`) across the $36$-qubit parity matrix reduces the $T$-count from `195` to **`189`** ([gf2_12_T189.txt](gf2_12_T189.txt), $189$ distinct nonzero parity rows).

## Verification

Run the standalone verifier (Python 3 + `numpy`, runtime $< 5\text{ s}$):

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` verifies `SHA256SUMS`, trial-division irreducibility of `0x1053`, exact $`\mathbb{F}_2`$ degree-1/2/3 phase signatures across all $`\binom{36}{3} = 7{,}140`$ cubic triples (necessary and sufficient for exact $S/\mathrm{CZ}$ Clifford residual), direct mod-8 phase agreement across $`2^{16} = 65{,}536`$ sampled computational basis states with $+1$ global phase, and rejects `8/8` planted negative controls (`NC1`–`NC8`).
