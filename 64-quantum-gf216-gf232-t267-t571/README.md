# Ancilla-Free Quantum Multipliers over $`\mathrm{GF}(2^{16})`$ ($T = 267$) and $`\mathrm{GF}(2^{32})`$ ($T = 571$)

**Author:** Alexander LaVerdi

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Related Extensions:** See [`30-quantum-gf2m-tcount`](../30-quantum-gf2m-tcount/) for $`\mathrm{GF}(2^2)`$–$`\mathrm{GF}(2^{10})`$ benchmarks, [`51-quantum-gf28-t107`](../51-quantum-gf28-t107/) for $`\mathrm{GF}(2^8)`$ ($T=107$), [`55-quantum-gf210-t143`](../55-quantum-gf210-t143/) for $`\mathrm{GF}(2^{10})`$ ($T=143$), and [`62-quantum-gf212-t189`](../62-quantum-gf212-t189/) for $`\mathrm{GF}(2^{12})`$ ($T=189$).

## Summary

We construct explicit ancilla-free Clifford+$T$ phase-polynomial realizations of binary finite-field multiplication $|x, y, z\rangle \mapsto (-1)^{z \cdot (xy \bmod P)} |x, y, z\rangle$ over $`\mathrm{GF}(2^{16})`$ and $`\mathrm{GF}(2^{32})`$, slashing $T$-count below both the published VarTODD+GigaEvo records (`arXiv:2603.29894v2`, Table 1) and our own prior Toom–Cook baselines:

| Field | Qubits ($n=3m$) | Irreducible Polynomial $P(x)$ | New $T$-count | Prior Local Baseline | Published SOTA (`2603.29894v2`) | Improvement | Certificate |
| --- | --- | --- | --- | --- | --- | --- | --- |
| $`\mathrm{GF}(2^{16})`$ | 48 | `0x1100b` ($x^{16}+x^{12}+x^3+x+1$) | **267** | `273` | `383` (FastTODD `423`, VarTODD `409`) | **`-116 T`** (`-30.3%` vs SOTA, `-6` vs prior) | [gf2_16_T267.txt](circuits/gf2_16_T267.txt) |
| $`\mathrm{GF}(2^{32})`$ | 96 | `0x11000000d` ($x^{32}+x^{28}+x^3+x^2+1$) | **571** | `585` | `1177` (FastTODD `1275`, VarTODD `1231`) | **`-606 T`** (`-51.5%` vs SOTA, `-14` vs prior) | [gf2_32_T571.txt](circuits/gf2_32_T571.txt) |

Both certificates are synthesized via kicked TODD starting from recursive $`\mathrm{GF}(16)^k`$ Toom–Cook tower initializations using a 128-bit/wide-bitset TODD engine (`n=48` and `n=96`), requiring zero ancilla qubits and leaving only an $S/\mathrm{CZ}$ diagonal Clifford residual with global phase $+1$.

## Verification

Run the standalone exact verifier (`numpy` required):

```bash
python3 verify.py
```

`verify.py` validates `SHA256SUMS`, verifies polynomial irreducibility of `0x1100b` and `0x11000000d`, checks exact $`\mathbb{F}_2`$ phase-polynomial signatures at degrees $1$, $2$, and $3$ ($`N_a \equiv 0`$, $`N_{ab} \equiv 0`$, $`N_{abc} \equiv f_{abc} \pmod 2`$), checks the diagonal $S/\mathrm{CZ}$ Clifford residual and $+1$ global phase across $65{,}536$ sampled basis states modulo $8$, and passes `16/16` planted negative controls (`NC1`–`NC8` per field: bitflip, dropped row, duplicate row, wrong irreducible, reducible polynomial, $`x_0 \leftrightarrow z_0`$ swap, replaced row, and sub-SOTA threshold).
