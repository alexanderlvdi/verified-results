# AND-Depth-1 Quadratic 5/6/7/8/9-Bit S-Box Records (All 56 Strictly Pareto-Dominating)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

We construct **fifty-six** exact **AND-depth 1** Boolean straight-line circuits over `{AND, XOR, NOT}` that **all strictly Pareto-dominate** Tables VII, IX, X, XI, and XII of Bolzer, Duval, and Minier (*arXiv:2601.08368v1* / IACR ePrint 2025/1505 / *IEEE TCAS-I* 73(1)), plus the authors' corrected 8-AND `BL_ECCZ_1` point (Busnello audit v3):
- **13 circuits strictly improve both `#AND` and `(XOR + NOT)`** (across 8-bit and 9-bit, including 9-bit $`x^9`$ at **`16 / 79 / 0`** vs `18 / 100` and $`x^5`$ at **`18 / 90 / 0`** vs `20 / 109`),
- **1 circuit strictly improves `#AND` while tying `#XOR`** ($`S_{81}`$: `13 / 70`),
- **42 circuits strictly improve `(XOR + NOT)` at published optimal `#AND`** (`8` at 5-bit Table VII, `16` at 6-bit Table IX + `BL_ECCZ_1`, `13` at 7-bit Table X — covering every Table X entry except $`\chi_7`$ — and `5` at 8-bit Table XI, using the paper's footnote-4 convention that `NOT` counts as `1` `XOR`).

> **Field Polynomials:** 5-bit power maps use $`\mathbb{F}_{2^5}`$ with `0x25` ($x^5+x^2+1$); 6-bit power maps use $`\mathbb{F}_{2^6}`$ with **`0x5B`** ($x^6+x^4+x^3+x+1$, matching the `seduval/implem-quad-sbox` erratum); 7-bit power maps use $`\mathbb{F}_{2^7}`$ with `0x83` ($x^7+x+1$); 8-bit power maps use $`\mathbb{F}_{2^8}`$ with `0x11D`; and 9-bit power maps use $`\mathbb{F}_{2^9}`$ with `0x211`.

## Summary & SOTA Comparison

| Dimension | Map / S-Box | Published SOTA (`arXiv:2601.08368v1` AND / XOR) | Ours (AND / XOR / NOT, depth) | Margin (`AND`, `XOR+NOT`) | File |
| :---: | :--- | :---: | :---: | :---: | :--- |
| 5-bit LUT | $`S_{51}`$ | 5 / 20 (Table VII) | **5 / 16** / 0, depth 1 | **0 AND, -4 XOR** | [S51_dom.json](circuits/S51_dom.json) |
| 5-bit LUT | $`S_{52}`$ | 5 / 24 (Table VII) | **5 / 16** / 0, depth 1 | **0 AND, -8 XOR** | [S52_dom.json](circuits/S52_dom.json) |
| 5-bit LUT | $`S_{53}`$ | 5 / 24 (Table VII) | **5 / 18** / 0, depth 1 | **0 AND, -6 XOR** | [S53_dom.json](circuits/S53_dom.json) |
| 5-bit LUT | $`S_{54}`$ | 6 / 20 (Table VII) | **6 / 17** / 0, depth 1 | **0 AND, -3 XOR** | [S54_dom.json](circuits/S54_dom.json) |
| 5-bit ($`\mathbb{F}_{2^5}`$, `0x25`) | $`x^3`$ | 7 / 19 (Table VII) | **7 / 18** / 0, depth 1 | **0 AND, -1 XOR** | [X3_gf32_dom.json](circuits/X3_gf32_dom.json) |
| 5-bit ($`\mathbb{F}_{2^5}`$, `0x25`) | $`x^5`$ | 7 / 21 (Table VII) | **7 / 17** / 0, depth 1 | **0 AND, -4 XOR** | [X5_gf32_dom.json](circuits/X5_gf32_dom.json) |
| 5-bit LUT | `FIDES` | 7 / 20 (Table VII) | **7 / 18** / 1, depth 1 | **0 AND, -1 tot.** (`18+1=19`) | [FIDES_dom.json](circuits/FIDES_dom.json) |
| 5-bit LUT | `ASCON` | 5 / 15 (Table VII) | **5 / 13** / 1, depth 1 | **0 AND, -1 tot.** (`13+1=14`) | [ASCON_dom.json](circuits/ASCON_dom.json) |
| 6-bit LUT | `Q2256` | 8 / 26 (Table IX) | **8 / 24** / 0, depth 1 | **0 AND, -2 XOR** | [Q2256_dom.json](circuits/Q2256_dom.json) |
| 6-bit LUT | `Q2257` | 8 / 27 (Table IX) | **8 / 23** / 0, depth 1 | **0 AND, -4 XOR** | [Q2257_dom.json](circuits/Q2257_dom.json) |
| 6-bit LUT | `Q2258` | 8 / 25 (Table IX) | **8 / 24** / 0, depth 1 | **0 AND, -1 XOR** | [Q2258_dom.json](circuits/Q2258_dom.json) |
| 6-bit LUT | `Q2259` | 8 / 28 (Table IX) | **8 / 26** / 0, depth 1 | **0 AND, -2 XOR** | [Q2259_dom.json](circuits/Q2259_dom.json) |
| 6-bit LUT | `Q2260` | 8 / 29 (Table IX) | **8 / 25** / 0, depth 1 | **0 AND, -4 XOR** | [Q2260_dom.json](circuits/Q2260_dom.json) |
| 6-bit LUT | `Q2261` | 8 / 26 (Table IX) | **8 / 25** / 0, depth 1 | **0 AND, -1 XOR** | [Q2261_dom.json](circuits/Q2261_dom.json) |
| 6-bit LUT | `Q2262` | 8 / 27 (Table IX) | **8 / 24** / 0, depth 1 | **0 AND, -3 XOR** | [Q2262_dom.json](circuits/Q2262_dom.json) |
| 6-bit LUT | `Q2263` | 8 / 30 (Table IX) | **8 / 27** / 0, depth 1 | **0 AND, -3 XOR** | [Q2263_dom.json](circuits/Q2263_dom.json) |
| 6-bit ($`\mathbb{F}_{2^6}`$, `0x5B`) | $`x^3`$ | 8 / 37 (Table IX) | **8 / 28** / 0, depth 1 | **0 AND, -9 XOR** | [X3_gf64_dom.json](circuits/X3_gf64_dom.json) |
| 6-bit ($`\mathbb{F}_{2^6}`$, `0x5B`) | $`x^9`$ | 6 / 28 (Table IX) | **6 / 21** / 0, depth 1 | **0 AND, -7 XOR** | [X9_gf64_dom.json](circuits/X9_gf64_dom.json) |
| 6-bit LUT | $`\text{BL\_ECCZ\_1}`$ (`9`-AND cell) | 9 / 23 (Table IX) | **9 / 22** / 0, depth 1 | **0 AND, -1 XOR** | [BL_ECCZ_1_9AND_dom.json](circuits/BL_ECCZ_1_9AND_dom.json) |
| 6-bit LUT | $`\text{BL\_ECCZ\_1}`$ (`8`-AND erratum) | 8 / 35 (authors/Busnello v3) | **8 / 28** / 0, depth 1 | **0 AND, -7 XOR** | [BL_ECCZ_1_dom.json](circuits/BL_ECCZ_1_dom.json) |
| 6-bit LUT | $`\text{BL\_ECCZ\_8}`$ | 8 / 34 (Table IX) | **8 / 28** / 0, depth 1 | **0 AND, -6 XOR** | [BL_ECCZ_8_dom.json](circuits/BL_ECCZ_8_dom.json) |
| 6-bit LUT | $`\text{BL\_ECCZ\_11}`$ | 8 / 29 (Table IX) | **8 / 27** / 0, depth 1 | **0 AND, -2 XOR** | [BL_ECCZ_11_dom.json](circuits/BL_ECCZ_11_dom.json) |
| 6-bit LUT | $`S_{61}`$ | 6 / 17 (Table IX) | **6 / 16** / 0, depth 1 | **0 AND, -1 XOR** | [S61_dom.json](circuits/S61_dom.json) |
| 6-bit LUT | $`S_{62}`$ | 7 / 24 (Table IX) | **7 / 22** / 0, depth 1 | **0 AND, -2 XOR** | [S62_dom.json](circuits/S62_dom.json) |
| 7-bit LUT | $`S_{71}`$ | 10 / 51 (Table X) | **10 / 45** / 0, depth 1 | **0 AND, -6 XOR** | [S71_dom.json](circuits/S71_dom.json) |
| 7-bit LUT | $`S_{72}`$ | 10 / 48 (Table X) | **10 / 43** / 0, depth 1 | **0 AND, -5 XOR** | [S72_dom.json](circuits/S72_dom.json) |
| 7-bit LUT | $`S_{73}`$ | 11 / 50 (Table X) | **11 / 46** / 3, depth 1 | **0 AND, -1 tot.** (`46+3=49`) | [S73_dom.json](circuits/S73_dom.json) |
| 7-bit LUT | $`S_{74}`$ | 7 / 30 (Table X) | **7 / 29** / 0, depth 1 | **0 AND, -1 XOR** | [S74_dom.json](circuits/S74_dom.json) |
| 7-bit LUT | $`S_{75}`$ | 8 / 31 (Table X) | **8 / 30** / 0, depth 1 | **0 AND, -1 XOR** | [S75_dom.json](circuits/S75_dom.json) |
| 7-bit LUT | $`S_{76}`$ | 10 / 43 (Table X) | **10 / 34** / 0, depth 1 | **0 AND, -9 XOR** | [S76_dom.json](circuits/S76_dom.json) |
| 7-bit ($`\mathbb{F}_{2^7}`$, `0x83`) | $`x^3`$ | 11 / 45 (Table X) | **11 / 43** / 0, depth 1 | **0 AND, -2 XOR** | [x3_gf128_dom.json](circuits/x3_gf128_dom.json) |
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
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^3`$ | 19 / 94 (Table XII) | **18 / 81** / 1 (`82`), depth 1 | **-1 AND, -12 tot.** | [x3_gf512_dom.json](circuits/x3_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^5`$ | 20 / 109 (Table XII) | **18 / 90** / 0, depth 1 | **-2 AND, -19 XOR** | [x5_gf512_dom.json](circuits/x5_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^9`$ | 18 / 100 (Table XII) | **16 / 79** / 0, depth 1 | **-2 AND, -21 XOR** | [x9_gf512_dom.json](circuits/x9_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^{65}`$ | 18 / 97 (Table XII) | **16 / 81** / 1 (`82`), depth 1 | **-2 AND, -15 tot.** | [x65_gf512_dom.json](circuits/x65_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^3 \oplus x^5`$ | 18 / 100 (Table XII) | **17 / 82** / 0, depth 1 | **-1 AND, -18 XOR** | [x3p5_gf512_dom.json](circuits/x3p5_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^3 \oplus x^9`$ | 18 / 93 (Table XII) | **17 / 80** / 1 (`81`), depth 1 | **-1 AND, -12 tot.** | [x3p9_gf512_dom.json](circuits/x3p9_gf512_dom.json) |
| 9-bit ($`\mathbb{F}_{2^9}`$, `0x211`) | $`x^3 \oplus x^5 \oplus x^{17}`$ | 18 / 96 (Table XII) | **16 / 79** / 1 (`80`), depth 1 | **-2 AND, -16 tot.** | [x3p5p17_gf512_dom.json](circuits/x3p5p17_gf512_dom.json) |

## Algebraic Reformulation & Linear XOR Compression
Let $Q$ be the $`\mathbb{F}_2`$-linear subspace of alternating bilinear forms representing the quadratic parts of the coordinate functions of $`F : \mathbb{F}_2^n \to \mathbb{F}_2^n`$. Quotient-space bucket search (`qs2`), Frobenius-orbit enumeration, and linear-layer re-optimization of the published AND-plane bases yield minimal `#AND` decompositions $W = Q + \mathrm{lift}(U)$ spanned by $k$ rank-2 forms $`u_i \wedge v_i`$. Subsequent Boyar–Peralta / Paar-guided linear SLP compression on the input linear forms and quadratic-to-output projection compresses `(XOR + NOT)` to strictly Pareto-dominate all 56 entries across Tables VII, IX, X, XI, and XII simultaneously.

## Paper & Verification
- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Standalone zero-shared-code verifier (`< 1s`):
```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```
Verifies `SHA256SUMS`, differential uniformity sanity checks on [spec_S81_lut.txt](spec_S81_lut.txt) ($`\delta=8`$) and $`X^3\text{ truncated}`$ ($`\delta=4`$), exhaustively evaluates all $`2^5 = 32`$ ($n=5$), $`2^6 = 64`$ ($n=6$), $`2^7 = 128`$ ($n=7$), $`2^8 = 256`$ ($n=8$), and $`2^9 = 512`$ ($n=9$) inputs across all 56 circuits, confirms exact `AND_depth = 1` and strict `(AND, XOR+NOT)` Pareto dominance, and rejects `13/13` planted negative controls.
