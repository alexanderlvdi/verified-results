# New Weight-6 CSS qLDPC Record: `[[280, 12, 20]]` (`kd^2/n = 17.14`)

This package presents an exactly proved `(3, 6)`-regular weight-6 CSS quantum LDPC code **`[[280, 12, 20]]`** ($`kd^2/n = 17.14`$) constructed as a Lifted Product (**`LP-22`**) over the order-70 group `SmallGroup(70, 4)` (`A = [0+37, 0; 0, 32+67]`, `b = [0, 14, 15]`).

Every X and Z stabilizer generator has uniform weight **$w = 6$**, every physical qubit has uniform degree **$3 + 3 = 6$**, $`H_X H_Z^\top \equiv 0 \pmod 2`$, the Tanner graph is connected, and the exact distance $`d_X = d_Z = 20`$ is established by explicit weight-20 logical witnesses together with a complete **`Cadical195` UNSAT proof** across all connected-cluster orbit leaves for weight $`\le 19`$.

## Code Summary

| File | Family & Group | $`[[n, k, d]]`$ | $`d_X, d_Z`$ | $`kd^2/n`$ | Verified $`|\mathrm{Aut}|`$ & Orbits |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `codes/code_280_12_20_lp22.json` | LP-22 over `SmallGroup(70, 4)` | **`[[280, 12, 20]]`** | 20, 20 | **17.14** | $`70`$ ($4 \times 70$) |

## Live SOTA & Literature Comparison (`w <= 6` CSS qLDPC)

1. **Bravyi et al. (*Nature* 627, 778–782 (2024), Table 1):** IBM's flagship weight-6 two-Gross code is **`[[288, 12, 18]]`** ($`kd^2/n = 13.50`$). **`[[280, 12, 20]]`** beats IBM's flagship simultaneously in **all three parameters** ($280 < 288$ qubits, same $k=12$, and $+2$ distance $20 > 18$), yielding **`+27.0%`** higher $`kd^2/n`$ ($17.14$ vs. $13.50$).
2. **Lee (*arXiv:2610.13880v1*, `bicycle-race`, Abstract, Sec. 3.3, & Table 4):** Exhaustively searched abelian and non-abelian 2BGA codes with $w = 6$ up to $n \le 300$, finding `[[288, 16, 16]]` ($14.22$) as its highest $`kd^2/n`$ code at $w=6$, and indexing prior literature codes in `bicycle-race/data/codes.jsonl` (max $`kd^2/n = 14.22`$ for all $`w \le 6, n \le 320`$, and `[[294, 10, 20]]`, $13.61$). **`[[280, 12, 20]]`** surpasses the best $`w \le 6`$ code in `bicycle-race` by **`+20.5%`** in $`kd^2/n`$ and beats `[[294, 10, 20]]` in both qubit count ($-14$) and logical qubits ($+2$) at $d=20$.
3. **Liang, Liu, Song, and Chen (*PRX Quantum* 6, 020357 (2025), *arXiv:2503.03827*):** Reports twisted-torus and induced 1D generalized-bicycle weight-6 codes for $196 < n \le 292$, including `[[288, 12, 18]]` ($13.50$) in **Table 3**, `[[254, 14, 16]]` ($14.11$) and `[[270, 8, 20]]` ($11.85$) in **Tables 6–7 (`v1`) / Tables 3 & 7 (`v3`)** (`+4` logicals at $d=20$), and `[[294, 10, 20]]` ($13.61$). Zero `[[280, 12, 20]]` codes appear.
4. **Aydin, Tamo, and Barg (*arXiv:2606.17268v1*, Tables 2 & 4):** Reports `[[224, 12, 16]]` ($13.71$) in Table 2 and `[[280, 12, 16]]` ($10.97$) in Table 4 (`+4` distance at identical $n=280, k=12$).
5. **Prior `40-qldpc-ibm-beating-weight6` (`LP-22` `[[252, 12, 18]]`, $15.43$):** **`[[280, 12, 20]]`** ($17.14$) extends our global weight-6 $`kd^2/n`$ record by **`+11.1%`** ($+2$ distance at $k=12$).
6. **General Unbounded-Weight Stabilizer Codes (`codetables.de`):** This record holds specifically within **weight-6 ($w = 6$, column weight $3$) CSS qLDPC** codes; general unbounded-weight `[[n, k, d]]` stabilizer codes (`q = 4` on `codetables.de`) do not enforce sparsity and achieve higher distances.

## Paper & Exact Verification Protocol (`verify.py`)

- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Run standalone verification (`< 70s`):
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
`verify.py` verifies `SHA256SUMS`, checks all structural invariants ($w=6$, col weight $3$, $`H_X H_Z^\top \equiv 0 \pmod 2`$, Tanner connectedness, $`\mathbb{F}_2`$ ranks, verified `aut_generators` and orbit closure, explicit weight-20 logical witnesses), runs the exact connected-cluster orbit partition (`cluster_split.cpp`) down to `stop_rem = 2`, proves **every leaf UNSAT** ($Z$: $15{,}801$ leaves, $X$: $17{,}105$ leaves) via `Cadical195` for weight $\le 19$, and rejects **7/7 planted negative controls** (including a fake-distance mutant claiming $d=20$, caught via `Cadical195` SAT counterexample).
