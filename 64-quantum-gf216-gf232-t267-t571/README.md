# Ancilla-Free Quantum Multipliers over $`\mathrm{GF}(2^m)`$ for $`m \in \{11, 13, 16, 32, 64, 128, 163\}`$

**Author:** Alexander LaVerdi

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Related Finite-Field Packages:** See [`30-quantum-gf2m-tcount`](../30-quantum-gf2m-tcount/) for $`\mathrm{GF}(2^8)`$–$`\mathrm{GF}(2^{64})`$ baselines and OpenQASM circuits, [`51-quantum-gf28-t107`](../51-quantum-gf28-t107/) for $`\mathrm{GF}(2^8)`$ ($T=107$), [`55-quantum-gf210-t143`](../55-quantum-gf210-t143/) for $`\mathrm{GF}(2^{10})`$ ($T=143$), and [`62-quantum-gf212-t189`](../62-quantum-gf212-t189/) for $`\mathrm{GF}(2^{12})`$ ($T=189$).

## Summary

We construct explicit ancilla-free Clifford+$T$ phase-polynomial realizations of binary finite-field multiplication $|x, y, z\rangle \mapsto (-1)^{z \cdot (xy \bmod P)} |x, y, z\rangle$ across **seven** finite fields ($m \in \{11, 13, 16, 32, 64, 128, 163\}$), cutting $T$-count strictly below both published records (`arXiv:2603.29894v2` Table 1 and ancilla-free `arXiv:2602.15285v2` Table 3 at $7\,T/\text{Toffoli}$) and all prior local baselines:

| Field | Qubits ($n=3m$) | Irreducible Polynomial $P(x)$ | New $T$-count | Prior Local | Published SOTA | Improvement | Certificate |
| --- | ---: | --- | ---: | ---: | --- | --- | --- |
| $`\mathrm{GF}(2^{11})`$ | 33 | `0x805` ($x^{11}+x^2+1$) | **181** | 183 (`30`) | `215` (`2603.29894v2`; VarTodd `255`/`283`) | **`-34 T`** (`-15.8%` vs SOTA, `-2` vs `30`) | [gf2_11_T181.txt](circuits/gf2_11_T181.txt) |
| $`\mathrm{GF}(2^{13})`$ | 39 | `0x201b` ($x^{13}+x^4+x^3+x+1$) | **219** | 221 (`30`) | `293` (`2603.29894v2`; VarTodd `325`/`327`) | **`-74 T`** (`-25.3%` vs SOTA, `-2` vs `30`) | [gf2_13_T219.txt](circuits/gf2_13_T219.txt) |
| $`\mathrm{GF}(2^{16})`$ | 48 | `0x1100b` ($x^{16}+x^{12}+x^3+x+1$) | **267** | 273 (`30`) | `383` (`2603.29894v2` Table 1; FastTODD `423`) | **`-116 T`** (`-30.3%` vs SOTA, `-6` vs `30`) | [gf2_16_T267.txt](circuits/gf2_16_T267.txt) |
| $`\mathrm{GF}(2^{32})`$ | 96 | `0x11000000d` ($x^{32}+x^{28}+x^3+x^2+1$) | **571** | 585 (`30`) | `1177` (`2603.29894v2` Table 1; FastTODD `1275`) | **`-606 T`** (`-51.5%` vs SOTA, `-14` vs `30`) | [gf2_32_T571.txt](circuits/gf2_32_T571.txt) |
| $`\mathrm{GF}(2^{64})`$ | 192 | `0x1000000000000001b` ($x^{64}+x^4+x^3+x+1$) | **1396** | 1454 (`30`) | `2100` (`300 Toff`, `2602.15285v2`; `3729` in `2603.29894v2`) | **`-704 T`** (`-33.5%` vs `2602.15285v2`, `-58` vs `30`) | [gf2_64_T1396.txt](circuits/gf2_64_T1396.txt) |
| $`\mathrm{GF}(2^{128})`$ | 384 | `0x100000000000000000000000000000087` ($x^{128}+x^7+x^2+x+1$) | **3102** | 3223 | `4704` (`672 Toff`, `2602.15285v2` Table 3) | **`-1602 T`** (`-34.1%` vs SOTA, `-121` vs local) | [gf2_128_T3102.txt](circuits/gf2_128_T3102.txt) |
| $`\mathrm{GF}(2^{163})`$ | 489 | `0x800000000000000000000000000000000000000c9` ($x^{163}+x^7+x^6+x^3+1$) | **4108** | 4252 | — (`3m = 489` ancilla-free NIST B-163 field) | **`-144 T`** vs local CRT | [gf2_163_T4108.txt](circuits/gf2_163_T4108.txt) |

## Methods

1. **Wide-Bitset / 128-bit Kicked TODD on $`\mathrm{GF}(16)^k`$ & Wide CRT Towers:** Scaling TODD kernels to 48-, 96-, 192-, and 384-bit linear forms (`n = 3m`) yields **`T = 267`** ($m=16$), **`T = 571`** ($m=32$), **`T = 1396`** ($m=64$), and **`T = 3102`** ($m=128$) with zero ancillas and an $S/\mathrm{CZ}$ diagonal Clifford residual.
2. **Higher-Multiplicity Local CRT Places + Exact DP Knapsack:** Incorporating local ring certificates ($x^4$ at `37`, $x^5$ at `51`, $x^6$ at `71`, $`(x^2+x+1)^2`$ at `35`, $`(x^3+x+1)^2`$ at `81`, $`(x^4+x+1)^2`$ at `113`) inside an exact place-selection knapsack produces optimal starting specifications for kicked TODD at $m=11$ (`187 -> 181`), $m=13$ (`226 -> 219`), and directly yields **`T = 4108`** on the 489-qubit NIST curve field $`\mathrm{GF}(2^{163})`$.

## Verification

Run the standalone exact verifier (`numpy` required):

```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` validates `SHA256SUMS`, verifies Rabin irreducibility over $`\mathbb{F}_2`$ for all seven polynomials, checks exact $`\mathbb{F}_2`$ phase-polynomial signatures at degrees $1$, $2$, and $3$ ($`N_a \equiv 0`$, $`N_{ab} \equiv 0`$, $`N_{abc} \equiv f_{abc} \pmod 2`$) across all $`3m`$ variables, checks the diagonal $S/\mathrm{CZ}$ Clifford residual and $+1$ global phase across $`4{,}096`$–$`65{,}536`$ sampled basis states modulo $8$, and passes `56/56` planted negative controls (`NC1`–`NC8` per field: parity bitflip, dropped row, duplicate row, wrong irreducible, reducible polynomial, $`x_0 \leftrightarrow z_0`$ swap, replaced row, and sub-SOTA threshold).
