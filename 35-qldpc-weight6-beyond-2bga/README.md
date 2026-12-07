# Exact Weight-6 CSS qLDPC Codes Beyond 2BGA

This package contains five exactly verified `(3, 6)`-regular weight-6 CSS quantum LDPC codes (uniform check weight $w = 6$, uniform qubit degree $3 + 3 = 6$, $`H_X H_Z^\top \equiv 0 \pmod 2`$) constructed via non-2BGA families: **Lifted Product (LP)** and **Coset-2BGA**.

## Verified Codes Summary

| File | Family & Group | $`[[n, k, d]]`$ | $`d_X, d_Z`$ | $`kd^2/n`$ | SOTA / Novelty Status |
| :--- | :--- | :---: | :---: | :---: | :--- |
| `codes/code_124_10_12_lp22.json` | LP-22 over $`C_{31}`$ | **`[[124, 10, 12]]`** | 12, 12 | **11.61** | **Pareto-undominated $`w \le 6`$ CSS LDPC record for $`n \le 143`$** (beats Lee 2026 / Liang et al. 2025 / Aydin–Tamo–Barg 2026 / Bravyi et al. 2024) |
| `codes/code_144_12_12_lp33.json` | LP-33 over $`C_{12} \times C_2`$ | `[[144, 12, 12]]` | 12, 12 | 12.00 | Non-2BGA LP-33 realization tying IBM Gross `[[144, 12, 12]]` |
| `codes/code_144_12_12_coset.json` | Coset-2BGA over $`(A_4 / C_2) \times C_{12}`$ | `[[144, 12, 12]]` | 12, 12 | 12.00 | Non-2BGA Coset-2BGA realization tying IBM Gross `[[144, 12, 12]]` |
| `codes/code_144_12_12_heis.json` | Coset-2BGA over $`(\mathrm{Heis}(3) \times C_2 / C_3) \times C_4`$ | `[[144, 12, 12]]` | 12, 12 | 12.00 | Non-2BGA Heisenberg Coset-2BGA realization tying IBM Gross `[[144, 12, 12]]` |
| `codes/code_96_8_10_lp22.json` | LP-22 over $`C_{12} \times C_2`$ | `[[96, 8, 10]]` | 10, 10 | 8.33 | Abelian LP-22 ($`|G|=24`$) realization vs. non-abelian Coset-2BGA ($`|G|=384`$) in ATB26 Table 2; dominated in $`n`$ by Liang et al. `[[90, 8, 10]]` |

## Live SOTA Comparison (Weight $`w \le 6`$ CSS qLDPC)

1. **`[[124, 10, 12]]` (`LP22_C31_124_10_12`, $`kd^2/n = 11.61`$):**
   - **Lee (*arXiv:2610.13880v1*, Tables 9–10, `bicycle-race` census):** Exhaustively showed that no 2BGA code with $w=6$ and $`n \le 130`$ exceeds `[[120, 8, 12]]` ($`kd^2/n = 9.60`$), and that the IBM Gross code `[[144, 12, 12]]` ($`kd^2/n = 12.00`$) is the unique best abelian $w=6$ 2BGA code for $`n \le 200`$ (followed in Table 9 by `[[200, 16, 12]]` at $11.52$ and `[[180, 8, 16]]` at $11.38$). Our LP-22 code sits outside the 2BGA family, gaining $+2$ logical qubits ($+20.9\%$ in $`kd^2/n`$) over `[[120, 8, 12]]` and saving $20$ physical qubits ($-13.9\%$) at $d=12$ relative to `[[144, 12, 12]]`.
   - **Liang, Liu, Song, and Chen (*PRX Quantum* 6, 020357 (2025), *arXiv:2503.03827v1*, Table 1):** Best twisted-torus weight-6 codes with $`n \le 140`$ include `[[90, 8, 10]]` ($8.89$), `[[98, 6, 12]]` ($8.82$), `[[120, 8, 12]]` ($9.60$), `[[124, 10, 10]]` ($8.06$), and `[[126, 12, 10]]` ($9.52$). Our `[[124, 10, 12]]` strictly improves upon `[[124, 10, 10]]` by $+2$ distance at the same $(n, k)$.
   - **Aydin, Tamo, and Barg (*arXiv:2606.17268v1*, Table 4):** Lists a cover code `[[124, 10, 12]]` over $`C_{62}`$ with generators `[1, 3, 26]` and `[1, 4, 5, 56]`, which has stabilizer weight **$w = 7$** ($3 + 4$), not $w = 6$.
   - **Bravyi et al. (*Nature* 627, 778–782 (2024)):** The weight-6 Gross code is `[[144, 12, 12]]`.
   - **Bounded-weight LDPC vs. unbounded-weight stabilizer codes:** All Pareto-undominated claims apply strictly to $`w \le 6`$ CSS LDPC codes; unconstrained dense stabilizer codes in Grassl's `codetables.de` achieve larger distances at the same $(n, k)$ using high-weight checks.

2. **Beyond-2BGA `[[144, 12, 12]]` (Tying Gross) and `[[96, 8, 10]]`:**
   - While Lee (*arXiv:2610.13880v1*, Sec. 3.3) showed the Gross code is the unique abelian 2BGA reaching `[[144, 12, 12]]` at $w=6$, our three codes (`LP-33` over $`C_{12} \times C_2`$, and `Coset-2BGA` over $`(A_4/C_2)\times C_{12}`$ and $`(\mathrm{Heis}(3)\times C_2/C_3)\times C_4`$) **tie** IBM Gross `[[144, 12, 12]]` outside the 2BGA family.
   - Our `[[96, 8, 10]]` LP-22 code realizes `[[96, 8, 10]]` over the order-24 abelian group $`C_{12}\times C_2`$, complementing the order-384 non-abelian Coset-2BGA `[[96, 8, 10]]` in Aydin–Tamo–Barg (*arXiv:2606.17268v1*, Table 2); in block length $n$, `[[96, 8, 10]]` is dominated by Liang et al.'s `[[90, 8, 10]]`.

## Paper & Verification

- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Standalone zero-shared-code verifier:
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
`verify.py` independently checks:
1. `SHA256SUMS` file integrity.
2. Exact binary $`H_X, H_Z`$, check weight $w=6$, uniform column weight $3$, CSS orthogonality $`H_X H_Z^\top \equiv 0 \pmod 2`$, Tanner graph connectedness, and $`\mathbb{F}_2`$ ranks $`k = n - \mathrm{rk}(H_X) - \mathrm{rk}(H_Z)`$.
3. Explicit verification of every automorphism permutation in `aut_generators` against $`H_X, H_Z`$ row-sets and exact orbit decomposition.
4. Explicit weight-$`d_X`$ and weight-$`d_Z`$ non-trivial logical witnesses ($`\ker(H_X)\setminus\mathrm{row}(H_Z)`$ and $`\ker(H_Z)\setminus\mathrm{row}(H_X)`$).
5. Exact `Cadical195` UNSAT proofs for $`\le d_X - 1`$ and $`\le d_Z - 1`$ across all orbit-branching cases.
6. **7 planted negative controls** (weight-preserving non-commuting, $w>6$, disconnected Tanner, wrong $k$, stabilizer-as-witness, fake distance caught by SAT, and fake automorphism generator).
