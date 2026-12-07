# IBM-Beating Weight-6 CSS qLDPC Records

This package presents four exactly proved `(3, 6)`-regular weight-6 CSS quantum LDPC codes (check weight $w = 6$, uniform qubit degree $3 + 3 = 6$, $`H_X H_Z^\top \equiv 0 \pmod 2`$) constructed via **Lifted Product (`LP-22`, `LP-33`)** and **Coset-2BGA** algebras. Three of the codes strictly surpass IBM's flagship two-Gross `[[288, 12, 18]]` code ($`kd^2/n = 13.50`$) in both qubit count $n$ and $`kd^2/n`$, and two surpass the best known weight-6 CSS qLDPC codes in `arXiv:2610.13880`, `arXiv:2606.17268`, and `arXiv:2503.03827`.

## Verified Codes Summary

| File | Family & Group | $`[[n, k, d]]`$ | $`d_X, d_Z`$ | $`kd^2/n`$ | Verified $`|\mathrm{Aut}|`$ & Orbits | SOTA Comparison (`w <= 6` CSS qLDPC) |
| :--- | :--- | :---: | :---: | :---: | :---: | :--- |
| `codes/code_252_12_18_lp22.json` | LP-22 over $`C_{63}`$ | **`[[252, 12, 18]]`** | 18, 18 | **15.43** | $`63`$ ($4 \times 63$) | **New global $`w=6`$ record ($`n \le 288`$):** $+14.3\%$ $`kd^2/n`$ and $-36$ qubits vs. IBM `[[288, 12, 18]]` ($13.50$); beats Lee `[[288, 16, 16]]` ($14.22$), Liang `[[254, 14, 16]]` ($14.11$), ATB `[[224, 12, 16]]` ($13.71$) |
| `codes/code_270_12_18_coset.json` | Coset-2BGA over $`(S_4 / H_8) \times C_3 \times C_{15}`$ | **`[[270, 12, 18]]`** | 18, 18 | **14.40** | $`45`$ ($6 \times 45$) | **New $`n=270`$ $`w=6`$ record:** $+6.7\%$ $`kd^2/n`$ and $-18$ qubits vs. IBM `[[288, 12, 18]]` ($13.50$); beats Lee `[[288, 16, 16]]` ($14.22$) and Liang Tables 3 & 7 `[[270, 8, 20]]` ($11.85$) |
| `codes/code_280_12_18_lp22.json` | LP-22 over $`C_{70}`$ | **`[[280, 12, 18]]`** | 18, 18 | **13.89** | $`70`$ ($4 \times 70$) | Beats IBM `[[288, 12, 18]]` ($13.50$, $-8$ qubits) and ATB26 Table 4 `[[280, 12, 16]]` ($10.97$, $+2$ distance) |
| `codes/code_288_16_16_lp33.json` | LP-33 over $`(C_4 \times C_4) \rtimes C_3`$ | `[[288, 16, 16]]` | 16, 16 | 14.22 | $`16`$ ($18 \times 16$) | First non-2BGA LP-33 realization over an order-48 group matching Lee (`arXiv:2610.13880v1`) non-abelian 2BGA `[[288, 16, 16]]` (order-144 groups) |

## Live SOTA & Literature Comparison

1. **Bravyi et al. (*Nature* 627, 778–782 (2024), Table 1):** IBM's flagship weight-6 bivariate bicycle codes are `[[144, 12, 12]]` ($`kd^2/n = 12.00`$) and `[[288, 12, 18]]` ($`kd^2/n = 13.50`$). All three distance-18 codes here achieve the same $d = 18$ and $k = 12$ with strictly fewer physical qubits ($252$, $270$, $280$ vs. $288$).
2. **Lee (*arXiv:2610.13880v1*, `bicycle-race`, Abstract, Sec. 3.3, & Table 4):** Exhaustively searched abelian and non-abelian 2BGA codes with $w = 6$ up to $n \le 300$, discovering `[[288, 16, 16]]` ($14.22$, over two non-abelian groups of order $144$). Table 10 lists the literature anchors (including `[[254, 14, 16]]` from `[LLSC25]`), and `bicycle-race/data/codes.jsonl` also indexes prior literature $w=6$ codes (`[[254, 14, 16]]` $14.11$ and `[[294, 10, 20]]` $13.61$ from Liang et al. `arXiv:2503.03827`, `[[224, 12, 16]]` $13.71$ from Aydin–Tamo–Barg `arXiv:2606.17268` Table 2, and `[[288, 12, 18]]` $13.50$ from Bravyi et al. *Nature* 2024 Table 1). Zero `[[252, 12, 18]]`, `[[270, 12, 18]]`, or `[[280, 12, 18]]` codes appear in `bicycle-race` or `QEC-pages/2BGA-codes`.
3. **Liang, Liu, Song, and Chen (*PRX Quantum* 6, 020357 (2025), *arXiv:2503.03827*):** Reports twisted-torus and induced 1D generalized-bicycle weight-6 codes in the $196 < n \le 292$ range, including `[[288, 12, 18]]` ($13.50$) in **Table 3** and `[[254, 14, 16]]` ($14.11$) and `[[270, 8, 20]]` ($11.85$) in **Tables 6–7** (`v1`, and **Tables 3 & 7** in `v3`; Table 2 only covers $110 < n \le 196$).
4. **Aydin, Tamo, and Barg (*arXiv:2606.17268v1*, Tables 2 & 4):** Reports `[[224, 12, 16]]` ($13.71$) in Table 2 and `[[280, 12, 16]]` ($10.97$) in Table 4 (while `[[252, 16, <=21]]`, `[[252, 20, <=18]]`, and `[[252, 24, <=17]]` in Table 4 have weight $w = 8$ and unproved upper-bound distances).
5. **General Unbounded-Weight Stabilizer Codes (`codetables.de`):** These records hold specifically within **weight-6 ($w = 6$, column weight $3$) CSS qLDPC** codes; general unbounded-weight `[[n, k, d]]` stabilizer codes (`q = 4` on `codetables.de`) do not enforce sparsity and achieve higher distances.

## Paper & Exact Verification Protocol (`verify.py`)

- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Run standalone verification:
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
`verify.py` verifies `SHA256SUMS`, checks all structural invariants ($w=6$, col weight $3$, $`H_X H_Z^\top \equiv 0 \pmod 2`$, Tanner connectedness, $`\mathbb{F}_2`$ ranks, verified `aut_generators` and orbit closure, explicit weight-$d$ logical witnesses), runs the exact connected-cluster orbit partition (`cluster_split.cpp`, DKP17 + LOM+26) down to `stop_rem = 2`, proves **every leaf UNSAT** via `Cadical195` on both $X$ and $Z$ sectors, and rejects **7/7 planted negative controls**.
