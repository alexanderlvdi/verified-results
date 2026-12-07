# AND-Depth-1 Quadratic 8-Bit & 9-Bit S-Box Records (13 Pareto-Dominating + 1 AND-Only)

We construct **fourteen** exact **AND-depth 1** Boolean straight-line circuits over `{AND, XOR}` improving upon Tables XI and XII of Bolzer, Duval, and Minier (*arXiv:2601.08368v1* / IACR ePrint 2025/1505 / IEEE TCSI):
- **13 circuits Pareto-dominate** Bolzer–Duval–Minier in **both `#AND` and `#XOR`**: **11** strictly beat **both** AND and XOR counts, and **2** ($`S_{81}`$ and 9-bit $`x^5`$) strictly beat AND while tying XOR.
- **1 circuit** (9-bit $`x^3 \oplus x^9`$) strictly beats AND (`17` vs `18`) with unoptimized XOR (`211` vs `93`).

## Summary & SOTA Comparison

| Dimension | Map / S-Box | Published SOTA (`arXiv:2601.08368v1` AND / XOR) | Ours (AND / XOR / NOT, depth) | Margin | File |
| :---: | :--- | :---: | :---: | :---: | :--- |
| 8-bit ($`\mathbb{F}_{2^8}`$, `0x11d`) | $`x^3`$ | 14 / 77 (Table XI) | **13 / 74** / 0, depth 1 | **-1 AND, -3 XOR** | [x3_gf256_dom.json](circuits/x3_gf256_dom.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$, `0x11d`) | $`x^9`$ | 14 / 75 (Table XI) | **13 / 71** / 0, depth 1 | **-1 AND, -4 XOR** | [x9_gf256_dom.json](circuits/x9_gf256_dom.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$, `0x11d`) | $`x^{129}`$ | 14 / 81 (Table XI) | **13 / 64** / 0, depth 1 | **-1 AND, -17 XOR** | [x129_gf256_dom.json](circuits/x129_gf256_dom.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$, `0x11d`) | $`x^{33}`$ | 14 / 76 (Table XI) | **13 / 70** / 0, depth 1 | **-1 AND, -6 XOR** | [x33_gf256_dom.json](circuits/x33_gf256_dom.json) |
| 8-bit ($`\mathrm{LUT}`$, `0x11d` Table XI) | $`S_{81}`$ | 14 / 70 (Table XI) | **13 / 70** / 0, depth 1 | **-1 AND, 0 XOR** | [S81_dom.json](circuits/S81_dom.json) |
| 8-bit ($`\mathbb{F}_{2^9}`$ trunc.) | $`X^3\text{ truncated}`$ | 14 / 70 (Table XI) | **13 / 68** / 0, depth 1 | **-1 AND, -2 XOR** | [X3trunc_dom.json](circuits/X3trunc_dom.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$, `0x11d`) | $`x^{17}`$ | 10 / 48 (Table XI) | **9 / 43** / 0, depth 1 | **-1 AND, -5 XOR** | [x17_gf256_dom.json](circuits/x17_gf256_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^3`$ | 19 / 94 (Table XII) | **18 / 92** / 0, depth 1 | **-1 AND, -2 XOR** | [x3_gf512_dom.json](circuits/x3_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^5`$ | 20 / 109 (Table XII) | **18 / 109** / 0, depth 1 | **-2 AND, 0 XOR** | [x5_gf512_dom.json](circuits/x5_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^9`$ | 18 / 100 (Table XII) | **16 / 96** / 0, depth 1 | **-2 AND, -4 XOR** | [x9_gf512_dom.json](circuits/x9_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^{65}`$ | 18 / 97 (Table XII) | **16 / 94** / 0, depth 1 | **-2 AND, -3 XOR** | [x65_gf512_dom.json](circuits/x65_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^3 \oplus x^5`$ | 18 / 100 (Table XII) | **17 / 97** / 0, depth 1 | **-1 AND, -3 XOR** | [x3p5_gf512_dom.json](circuits/x3p5_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^3 \oplus x^9`$ | 18 / 93 (Table XII) | **17** / 211 / 0, depth 1 | **-1 AND** (AND-only) | [x3p9_gf512_17AND.json](circuits/x3p9_gf512_17AND.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^3 \oplus x^5 \oplus x^{17}`$ | 18 / 96 (Table XII) | **16 / 90** / 0, depth 1 | **-2 AND, -6 XOR** | [x3p5p17_gf512_dom.json](circuits/x3p5p17_gf512_dom.json) |

- **Transparent scope:** All 13 `*_dom.json` circuits strictly Pareto-dominate `arXiv:2601.08368v1` in **both** `#AND` and `#XOR` (verified directly by `verify.py`); only 9-bit $`x^3 \oplus x^9`$ (`17 / 211` vs `18 / 93`) remains an AND-only upper bound.

## Algebraic Reformulation & Linear XOR Compression
Let $Q$ be the $`\mathbb{F}_2`$-linear subspace of alternating bilinear forms representing the quadratic parts of the coordinate functions of $`F : \mathbb{F}_2^n \to \mathbb{F}_2^n`$. Quotient-space bucket search (`qs2`) and Frobenius-orbit enumeration yield minimal `#AND` decompositions $W = Q + \mathrm{lift}(U)$ spanned by $k$ rank-2 forms $`u_i \wedge v_i`$. Subsequent Boyar–Peralta / Paar-guided linear SLP compression on the input linear forms and quadratic-to-output projection compresses the XOR gate count to Pareto-dominate all 13 corresponding Bolzer–Duval–Minier entries simultaneously.

## Paper & Verification
- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Standalone zero-shared-code verifier (`< 1s`):
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
Verifies `SHA256SUMS`, differential uniformity sanity checks on [spec_S81_lut.txt](spec_S81_lut.txt) ($`\delta=8`$) and $`X^3\text{ truncated}`$ ($`\delta=4`$), exhaustively evaluates all 256 inputs ($n=8$) and 512 inputs ($n=9$), confirms exact `AND_depth = 1`, `AND < SOTA`, and `XOR <= SOTA` across all 13 `*_dom.json` circuits (plus `AND < 18` on `x3p9_gf512_17AND.json`), and rejects `11/11` planted negative controls.
