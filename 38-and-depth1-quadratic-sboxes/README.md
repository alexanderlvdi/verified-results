# AND-Depth-1 Quadratic 7-Bit, 8-Bit & 9-Bit S-Box Records (All 30 Strictly Pareto-Dominating)

We construct **thirty** exact **AND-depth 1** Boolean straight-line circuits over `{AND, XOR, NOT}` that **all strictly Pareto-dominate** Tables X, XI, and XII of Bolzer, Duval, and Minier (*arXiv:2601.08368v1* / IACR ePrint 2025/1505 / IEEE TCSI):
- **12 circuits strictly improve both `#AND` and `#XOR`** (across 8-bit and 9-bit, including 9-bit $`x^3 \oplus x^9`$ at **`17 / 87 / 0`** vs `18 / 93`),
- **2 circuits strictly improve `#AND` while tying `#XOR`** ($`S_{81}`$: `13 / 70`, 9-bit $`x^5`$: `18 / 109`),
- **16 circuits strictly improve `#XOR` at published minimum `#AND`** (11 at 7-bit Table X — all 5 improved LUTs plus all 6 $`\mathbb{F}_{2^7}`$ power maps beating Table X by `5` to `15` XORs — and 5 at 8-bit Table XI, with zero regressions; on $`S_{73}`$, `XOR=46, NOT=3` gives `XOR+NOT = 49 < 50`).

## Summary & SOTA Comparison

| Dimension | Map / S-Box | Published SOTA (`arXiv:2601.08368v1` AND / XOR) | Ours (AND / XOR / NOT, depth) | Margin | File |
| :---: | :--- | :---: | :---: | :---: | :--- |
| 7-bit LUT | $`S_{71}`$ | 10 / 51 (Table X) | **10 / 45** / 0, depth 1 | **0 AND, -6 XOR** | [S71_dom.json](circuits/S71_dom.json) |
| 7-bit LUT | $`S_{72}`$ | 10 / 48 (Table X) | **10 / 43** / 0, depth 1 | **0 AND, -5 XOR** | [S72_dom.json](circuits/S72_dom.json) |
| 7-bit LUT | $`S_{73}`$ | 11 / 50 (Table X) | **11 / 46** / 3, depth 1 | **0 AND, -4 XOR** (`-1` XOR+NOT) | [S73_dom.json](circuits/S73_dom.json) |
| 7-bit LUT | $`S_{74}`$ | 7 / 30 (Table X) | **7 / 29** / 0, depth 1 | **0 AND, -1 XOR** | [S74_dom.json](circuits/S74_dom.json) |
| 7-bit LUT | $`S_{76}`$ | 10 / 43 (Table X) | **10 / 34** / 0, depth 1 | **0 AND, -9 XOR** | [S76_dom.json](circuits/S76_dom.json) |
| 7-bit ($`\mathbb{F}_{2^7}`$, `0x83`) | $`x^5`$ | 11 / 56 (Table X) | **11 / 46** / 0, depth 1 | **0 AND, -10 XOR** | [x5_gf128_dom.json](circuits/x5_gf128_dom.json) |
| 7-bit ($`\mathbb{F}_{2^7}`$, `0x83`) | $`x^9`$ | 11 / 53 (Table X) | **11 / 47** / 0, depth 1 | **0 AND, -6 XOR** | [x9_gf128_dom.json](circuits/x9_gf128_dom.json) |
| 7-bit ($`\mathbb{F}_{2^7}`$, `0x83`) | $`x^{17}`$ | 11 / 54 (Table X) | **11 / 46** / 0, depth 1 | **0 AND, -8 XOR** | [x17_gf128_dom.json](circuits/x17_gf128_dom.json) |
| 7-bit ($`\mathbb{F}_{2^7}`$, `0x83`) | $`x^{33}`$ | 11 / 58 (Table X) | **11 / 48** / 0, depth 1 | **0 AND, -10 XOR** | [x33_gf128_dom.json](circuits/x33_gf128_dom.json) |
| 7-bit ($`\mathbb{F}_{2^7}`$, `0x83`) | $`x^{65}`$ | 11 / 52 (Table X) | **11 / 47** / 0, depth 1 | **0 AND, -5 XOR** | [x65_gf128_dom.json](circuits/x65_gf128_dom.json) |
| 7-bit ($`\mathbb{F}_{2^7}`$, `0x83`) | $`x^3 \oplus x^5`$ | 10 / 57 (Table X) | **10 / 42** / 0, depth 1 | **0 AND, -15 XOR** | [x3p5_gf128_dom.json](circuits/x3p5_gf128_dom.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$, `0x11d`) | $`x^3`$ | 14 / 77 (Table XI) | **13 / 74** / 0, depth 1 | **-1 AND, -3 XOR** | [x3_gf256_dom.json](circuits/x3_gf256_dom.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$, `0x11d`) | $`x^9`$ | 14 / 75 (Table XI) | **13 / 71** / 0, depth 1 | **-1 AND, -4 XOR** | [x9_gf256_dom.json](circuits/x9_gf256_dom.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$, `0x11d`) | $`x^{129}`$ | 14 / 81 (Table XI) | **13 / 64** / 0, depth 1 | **-1 AND, -17 XOR** | [x129_gf256_dom.json](circuits/x129_gf256_dom.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$, `0x11d`) | $`x^{33}`$ | 14 / 76 (Table XI) | **13 / 70** / 0, depth 1 | **-1 AND, -6 XOR** | [x33_gf256_dom.json](circuits/x33_gf256_dom.json) |
| 8-bit ($`\mathrm{LUT}`$, Table XI) | $`S_{81}`$ | 14 / 70 (Table XI) | **13 / 70** / 0, depth 1 | **-1 AND, 0 XOR** | [S81_dom.json](circuits/S81_dom.json) |
| 8-bit ($`\mathbb{F}_{2^9}`$ trunc.) | $`X^3\text{ truncated}`$ | 14 / 70 (Table XI) | **13 / 68** / 0, depth 1 | **-1 AND, -2 XOR** | [X3trunc_dom.json](circuits/X3trunc_dom.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$, `0x11d`) | $`x^{17}`$ | 10 / 48 (Table XI) | **9 / 43** / 0, depth 1 | **-1 AND, -5 XOR** | [x17_gf256_dom.json](circuits/x17_gf256_dom.json) |
| 8-bit LUT ($`A_{81}`$) | $`S_{A81}`$ | 14 / 68 (Table XI) | **14 / 64** / 0, depth 1 | **0 AND, -4 XOR** | [SA81_dom.json](circuits/SA81_dom.json) |
| 8-bit LUT | $`S_{82}`$ | 11 / 48 (Table XI) | **11 / 47** / 0, depth 1 | **0 AND, -1 XOR** | [S82_dom.json](circuits/S82_dom.json) |
| 8-bit LUT | $`S_{83}`$ | 10 / 46 (Table XI) | **10 / 45** / 0, depth 1 | **0 AND, -1 XOR** | [S83_dom.json](circuits/S83_dom.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$, `0x11d`) | $`x^5`$ | 12 / 71 (Table XI) | **12 / 64** / 0, depth 1 | **0 AND, -7 XOR** | [x5_gf256_dom.json](circuits/x5_gf256_dom.json) |
| 8-bit ($`\mathbb{F}_{2^8}`$, `0x11d`) | $`x^{65}`$ | 12 / 68 (Table XI) | **12 / 64** / 0, depth 1 | **0 AND, -4 XOR** | [x65_gf256_dom.json](circuits/x65_gf256_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^3`$ | 19 / 94 (Table XII) | **18 / 92** / 0, depth 1 | **-1 AND, -2 XOR** | [x3_gf512_dom.json](circuits/x3_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^5`$ | 20 / 109 (Table XII) | **18 / 109** / 0, depth 1 | **-2 AND, 0 XOR** | [x5_gf512_dom.json](circuits/x5_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^9`$ | 18 / 100 (Table XII) | **16 / 96** / 0, depth 1 | **-2 AND, -4 XOR** | [x9_gf512_dom.json](circuits/x9_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^{65}`$ | 18 / 97 (Table XII) | **16 / 94** / 0, depth 1 | **-2 AND, -3 XOR** | [x65_gf512_dom.json](circuits/x65_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^3 \oplus x^5`$ | 18 / 100 (Table XII) | **17 / 97** / 0, depth 1 | **-1 AND, -3 XOR** | [x3p5_gf512_dom.json](circuits/x3p5_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^3 \oplus x^9`$ | 18 / 93 (Table XII) | **17 / 87** / 0, depth 1 | **-1 AND, -6 XOR** | [x3p9_gf512_dom.json](circuits/x3p9_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^3 \oplus x^5 \oplus x^{17}`$ | 18 / 96 (Table XII) | **16 / 90** / 0, depth 1 | **-2 AND, -6 XOR** | [x3p5p17_gf512_dom.json](circuits/x3p5p17_gf512_dom.json) |

## Algebraic Reformulation & Linear XOR Compression
Let $Q$ be the $`\mathbb{F}_2`$-linear subspace of alternating bilinear forms representing the quadratic parts of the coordinate functions of $`F : \mathbb{F}_2^n \to \mathbb{F}_2^n`$. Quotient-space bucket search (`qs2`) and Frobenius-orbit enumeration yield minimal `#AND` decompositions $W = Q + \mathrm{lift}(U)$ spanned by $k$ rank-2 forms $`u_i \wedge v_i`$. Subsequent Boyar–Peralta / Paar-guided linear SLP compression on the input linear forms and quadratic-to-output projection compresses `#XOR` to strictly Pareto-dominate all 30 entries across Tables X, XI, and XII simultaneously.

## Paper & Verification
- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Standalone zero-shared-code verifier (`< 1s`):
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
Verifies `SHA256SUMS`, differential uniformity sanity checks on [spec_S81_lut.txt](spec_S81_lut.txt) ($`\delta=8`$) and $`X^3\text{ truncated}`$ ($`\delta=4`$), exhaustively evaluates all $`2^7 = 128`$ ($n=7$), $`2^8 = 256`$ ($n=8$), and $`2^9 = 512`$ ($n=9$) inputs across all 30 circuits, confirms exact `AND_depth = 1` and strict `(AND, XOR)` Pareto dominance, and rejects `12/12` planted negative controls.
