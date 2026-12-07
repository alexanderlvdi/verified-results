# AND-Depth-1 Quadratic 8-Bit & 9-Bit S-Box Records

We construct eight exact **AND-depth 1** Boolean straight-line circuits over `{AND, XOR}` improving the best known multiplicative complexity (minimum `#AND` at AND-depth 1) for **8-bit** quadratic power maps over $`\mathbb{F}_{2^8}`$ (`0x11d`: $`x^8+x^4+x^3+x^2+1`$) and **9-bit** quadratic power maps and sums over $`\mathbb{F}_{2^9}`$ (`0x211`: $`x^9+x^4+1`$), beating Tables XI and XII of Bolzer, Duval, and Minier (*arXiv:2601.08368v1* / IACR ePrint 2025/1505 / IEEE TCSI).

## Summary & SOTA Comparison

| Dimension | Map | Published SOTA (`arXiv:2601.08368v1` AND / XOR) | Ours (AND / XOR / NOT, depth) | Margin | File |
| :---: | :--- | :---: | :---: | :---: | :--- |
| 8-bit ($`\mathbb{F}_{2^8}`$) | $`x^3`$ | 14 / 77 (Table XI) | **13** / 153 / 0, depth 1 | **-1 AND** | [x3_gf256_13AND.json](circuits/x3_gf256_13AND.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$) | $`x^9`$ | 14 / 75 (Table XI) | **13** / 145 / 0, depth 1 | **-1 AND** | [x9_gf256_13AND.json](circuits/x9_gf256_13AND.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$) | $`x^{129}`$ | 14 / 81 (Table XI) | **13** / 135 / 0, depth 1 | **-1 AND** | [x129_gf256_13AND.json](circuits/x129_gf256_13AND.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$) | $`x^3`$ | 19 / 94 (Table XII) | **18** / 184 / 0, depth 1 | **-1 AND** | [x3_gf512_18AND.json](circuits/x3_gf512_18AND.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$) | $`x^5`$ | 20 / 109 (Table XII) | **18** / 241 / 0, depth 1 | **-2 AND** | [x5_gf512_18AND.json](circuits/x5_gf512_18AND.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$) | $`x^3 \oplus x^5`$ | 18 / 100 (Table XII) | **17** / 197 / 0, depth 1 | **-1 AND** | [x3p5_gf512_17AND.json](circuits/x3p5_gf512_17AND.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$) | $`x^3 \oplus x^9`$ | 18 / 93 (Table XII) | **17** / 211 / 0, depth 1 | **-1 AND** | [x3p9_gf512_17AND.json](circuits/x3p9_gf512_17AND.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$) | $`x^3 \oplus x^5 \oplus x^{17}`$ | 18 / 96 (Table XII) | **17** / 188 / 0, depth 1 | **-1 AND** | [x3p5p17_gf512_17AND.json](circuits/x3p5p17_gf512_17AND.json) |

- **Immediate linear-equivalence corollary:** Because $`x^{33} = (x^9)^{32}`$ over $`\mathbb{F}_{2^8}`$ is a linear Frobenius post-composition of $`x^9`$, $`x^{33}`$ also admits a 13-AND depth-1 implementation (vs. 14 / 76 in Table XI).
- **Transparent scope & XOR tradeoff:** These results are **upper bounds only** on multiplicative complexity at AND-depth 1 (no lower bounds are claimed). Because the circuits use unoptimized linear XOR trees, their XOR counts (`135`–`241`) exceed those of Bolzer–Duval–Minier (`75`–`109`); thus the improvement is strictly in minimum `#AND` at AND-depth 1, not in `(AND, XOR)` total gate count.

## Algebraic Reformulation
Let $Q$ be the $`\mathbb{F}_2`$-linear subspace of alternating bilinear forms representing the quadratic parts of the coordinate functions of $`F : \mathbb{F}_2^n \to \mathbb{F}_2^n`$. A $k$-AND depth-1 realization exists if and only if there exists a $k$-dimensional subspace $W \supseteq Q$ spanned by $k$ rank-2 alternating forms $`u_i \wedge v_i`$ (corresponding to $`(u_i \cdot x)(v_i \cdot x)`$). For $n=8$, local subspace search over $W = Q + \mathrm{span}(E)$ finds $k=13$ solutions; for $n=9$, Frobenius-orbit symmetry ($x \mapsto x^2$) reduces the search to single-orbit plane extensions, yielding $k=18$ and $k=17$ circuits.

## Paper & Verification
- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Standalone zero-shared-code verifier (`< 2s`):
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
Verifies `SHA256SUMS`, exhaustively evaluates all 256 inputs ($n=8$) and 512 inputs ($n=9$) against schoolbook polynomial multiplication mod `0x11d` / `0x211`, confirms exact `AND_depth = 1` and strict `AND < SOTA`, and rejects `10/10` planted negative controls.
