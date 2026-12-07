# $`\mathrm{GF}(2^{10})`$ Ancilla-Free Multiplication at $T = 143$ (`P = 0x409`)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

We establish a strict new ancilla-free ($30$-qubit) Clifford+$T$ upper bound **`T = 143`** for multiplication in $`\mathrm{GF}(2^{10})`$ (`P = 0x409`, $`x^{10} + x^3 + 1`$, CNOT-isomorphic to any irreducible degree-$10$ polynomial over $`\mathbb{F}_2`$), together with an exact symmetry-optimal **`T = 150`** certificate ([gf2_10_T150_sym.txt](gf2_10_T150_sym.txt)) under the order-$90$ symmetry group $`\langle F^2, C, S, \mu_3 \rangle`$. This strictly improves on all published 2024–2026 baselines (`157` T in `arXiv:2603.29894v2` Table 1) by **`-14` T** (`-8.9%`) and improves upon our prior **`153` T** record in [`44-quantum-atq-suite-gf210`](../44-quantum-atq-suite-gf210/) by **`-10` T**.

## SOTA Comparison

| Method / Source | Polynomial | Ancilla-Free $T$-Count | Margin of `T = 143` | Artifact / Reference |
| :--- | :---: | :---: | :---: | :--- |
| `AlphaTensor-Quantum` (`arXiv:2402.14396`) | iso | `334` | **$-191$ T** | `arXiv:2603.29894v2` Table 1 |
| `FastTODD` (Khoruzhii / Vandaele init) | iso | `173` / `227` | **$-30$ T** / **$-84$ T** | `arXiv:2603.29894v2` Table 1 |
| `arXiv:2602.15285v2` (`Auto + MC`) | iso | `173` | **$-30$ T** | `arXiv:2602.15285v2` Table 1 |
| `VarTODD + GigaEvo` (`arXiv:2603.29894v2`) | iso | `157` | **$-14$ T** (`-8.9%`) | `arXiv:2603.29894v2` Table 1 |
| Prior record ([`44-quantum-atq-suite-gf210`](../44-quantum-atq-suite-gf210/)) | `comp1` (iso) | `153` | **$-10$ T** (`-6.5%`) | `gf_2pow10_mult_comp1_T153.qasm` |
| Exact $`\langle F^2, C, S, \mu_3 \rangle`$ minimum (`this work`) | `0x409` | **150** | **$-7$ T** via TODD | [gf2_10_T150_sym.txt](gf2_10_T150_sym.txt) |
| **Kicked TODD from `150` (`this work`)** | `0x409` | **143** | **New global record** | [gf2_10_T143.txt](gf2_10_T143.txt) |

## Method

1. **Free-Orbit Quotient Completion for $`\langle F^2, C, S, \mu_3 \rangle`$ (`T = 150` exact min):** Under the order-$90$ symmetry group $`\langle F^2, C, S, \mu_3 \rangle`$ acting on $`\mathbb{F}_2^{30}`$ (`11,895,512` free $90$-orbits over a rank-$48$ signature space $W'$), completing each free orbit with at most one size-$45$ orbit (hashed modulo the rank-$20$ small-orbit span) plus exact $`2^{20}`$ Dijkstra over small orbits yields $8$ optimal symmetric solutions of weight **`150`** (`EXACT_MIN_ONE_FREE 150`, proving $150$ is the exact minimum over all $`\langle F^2, C, S, \mu_3 \rangle`$-invariant certificates, since non-free-only certificates have exact minimum $165$ and two free or size-$45$ orbits weigh $\ge 180$).
2. **Kicked TODD (`T = 143`):** Running kicked TODD (`KICK=1`) from [gf2_10_T150_sym.txt](gf2_10_T150_sym.txt) lowers the $T$-count to **`143`** ([gf2_10_T143.txt](gf2_10_T143.txt)).

## Verification

Run the standalone verifier (Python 3 + `numpy` + `g++` with OpenMP, runtime $\approx 15\text{ s}$):

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` verifies `SHA256SUMS`, irreducibility of `0x409`, exact $`\mathbb{F}_2`$ degree-1/2/3 phase signatures and $`2^{16}`$-state sampled mod-8 equivalence on both `gf2_10_T143.txt` and `gf2_10_T150_sym.txt`, **exhaustive C++ mod-8 phase verification across all $`2^{30} = 1{,}073{,}741{,}824`$ computational basis states** (`exh10.cpp`) for both certificates confirming `0` mismatches against `z · (x · y mod P)` up to an `S`/`CZ` Clifford residual with `+1` global phase, and rejects `11/11` planted negative controls (`NC1`–`NC8` + `3` `EXH NC`).
