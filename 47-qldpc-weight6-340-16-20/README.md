# New Global Weight-6 CSS qLDPC Record: `[[340, 16, 20]]` (`kd^2/n = 18.82`)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Subsequent Weight-6 Breakthrough (`kd^2/n = 21.51`):** See [`56-qldpc-weight6-372-20-20`](../56-qldpc-weight6-372-20-20/) for our commuting $2 \times 2$ adjugate **`[[372, 20, 20]]`** code (`+4` logicals at $d = 20$ over `[[340, 16, 20]]`, $+6$ logicals over `[[372, 14, 20]]`).

This package presents an exactly proved `(3, 6)`-regular weight-6 CSS quantum LDPC code **`[[340, 16, 20]]`** ($`kd^2/n = 18.82`$) constructed as a cyclic Lifted Product (**`LP-22`**) over $`C_{85}`$ (`SmallGroup(85, 1)`):

$$A(x) = \begin{pmatrix} 1 + x^{59} & 1 \\ 1 & x^{55} + x^{27} \end{pmatrix}, \qquad B(x) = \begin{pmatrix} 1 + x^{73} + x^{63} \end{pmatrix} \quad \text{over } \mathbb{F}_2[x]/(x^{85}-1).$$

Every X and Z stabilizer generator has uniform weight **$w = 6$**, every physical qubit has uniform degree **$3 + 3 = 6$**, $`H_X H_Z^\top \equiv 0 \pmod 2`$, the Tanner graph is connected, and the exact distance $`d_X = d_Z = 20`$ is established by explicit weight-20 logical witnesses together with a complete **`Cadical195` UNSAT proof** across all connected-cluster orbit leaves for weight $`\le 19`$.

## Code Summary

| File | Family & Group | $`[[n, k, d]]`$ | $`d_X, d_Z`$ | $`kd^2/n`$ | Verified $`|\mathrm{Aut}|`$ & Orbits |
| :--- | :--- | :---: | :---: | :---: | :---: |
| `codes/code_340_16_20_lp22.json` | LP-22 over $`C_{85}`$ | **`[[340, 16, 20]]`** | 20, 20 | **18.82** | $`85`$ ($4 \times 85$) |

## Live SOTA & Literature Comparison (`w <= 6` CSS qLDPC)

1. **Liang, Liu, Song, and Chen (*PRX Quantum* 6, 020357 (2025), *arXiv:2503.03827*):** Their leading exact-distance weight-6 code at $n=340$ is **`[[340, 16, 18]]`** ($`kd^2/n = 15.25`$, **Table 4** 2D twisted torus and **Table 7 (`v1`) / Table 8 (`v3`)** induced 1D generalized bicycle). **`[[340, 16, 20]]`** strictly beats `[[340, 16, 18]]` by **`+2` distance** ($20 > 18$, **`+23.4%`** $`kd^2/n`$) at identical $n = 340$ and $k = 16$, and surpasses their larger exact weight-6 code `[[372, 14, 20]]` ($15.05$, **Table 7 (`v1`) / Table 8 (`v3`)**) in both $-32$ qubits and $+2$ logicals at $d = 20$ (while `[[360, 12, <=24]]` and `[[384, 12, <=24]]` in Table 4 carry only unproved distance upper bounds).
2. **Qian and Li (*arXiv:2608.08996v1*, Table 1):** Reports `[[336, 12, 20]]` ($14.29$) as their exact-distance $w=6$ code (explicitly noting `[[340, 16, 18]]` at $15.25$ as the leading exact-distance $w=6$ benchmark) and `[[288, 16, 18]]` ($18.00$) at weight $w=7$. **`[[340, 16, 20]]`** ($18.82$) beats `[[336, 12, 20]]` by `+4` logicals at $d = 20$ and even exceeds their $w=7$ leader `[[288, 16, 18]]` in $`kd^2/n`$ while maintaining strict weight **$w = 6$**.
3. **Bravyi et al. (*Nature* 627, 778–782 (2024), *arXiv:2308.07915*):** The largest exact-distance code in **Table 1** is IBM's weight-6 two-Gross code **`[[288, 12, 18]]`** ($`kd^2/n = 13.50`$), which **`[[340, 16, 20]]`** (`18.82`) beats by `+4` logicals, `+2` distance, and **`+39.4%`** $`kd^2/n`$. Table 1 also lists `[[360, 12, <=24]]` and `[[756, 16, <=34]]`, and **Section 4 / Methods** (below Lemma 4) lists `[[784, 24, <=24]]` ($`kd^2/n \le 17.63`$), all carrying **unproved distance upper bounds (`<= d`)**; **`[[340, 16, 20]]`** has exact proved distance $d = 20$ and exceeds $17.63$ even under the `<= 24` upper bound with `< 44%` as many physical qubits.
4. **Lee (*arXiv:2610.13880v1*, `bicycle-race`, Abstract, Sec. 3.3, & Table 4):** Exhaustive 2BGA census for $n \le 300, w=6$ tops out at `[[288, 16, 16]]` ($14.22$) and `[[294, 10, 20]]` ($13.61$); **`[[340, 16, 20]]`** improves $`kd^2/n`$ by **`+32.4%`**.
5. **Prior `[[280, 12, 20]]` (`LP-22`, $17.14$, [`42-qldpc-weight6-280-12-20`](../42-qldpc-weight6-280-12-20/)):** **`[[340, 16, 20]]`** (`18.82`) extends our global weight-6 $`kd^2/n`$ record by `+9.8%` (`+4` logicals at $d=20$).
6. **General Unbounded-Weight Stabilizer Codes (`codetables.de`):** This record holds specifically within **weight-6 ($w = 6$, column weight $3$) CSS qLDPC** codes; general unbounded-weight `[[n, k, d]]` stabilizer codes (`q = 4` on `codetables.de`) do not enforce sparsity and achieve higher distances.

## Exact Verification Protocol (`verify.py`)

Run standalone verification:
```bash
python3 verify.py
```
`verify.py` verifies `SHA256SUMS`, checks all structural invariants ($w=6$, col weight $3$, $`H_X H_Z^\top \equiv 0 \pmod 2`$, Tanner connectedness, $`\mathbb{F}_2`$ ranks, verified `aut_generators` and orbit closure, explicit weight-20 logical witnesses), runs the exact connected-cluster orbit partition (`cluster_split.cpp`, DKP17 + LOM+26) down to `stop_rem = 2`, proves **every leaf UNSAT** ($Z$: $7{,}866$ leaves, $X$: $9{,}034$ leaves) via `Cadical195` for weight $\le 19$, and rejects **7/7 planted negative controls** (including a fake-distance `[[340, 16, <=14]]` $`C_{85}`$ mutant claiming $d=20$, caught via `Cadical195` SAT counterexample).
