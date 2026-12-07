# Exact Integer ($\mathbb{Z}$) Tensor Rank Records for Rectangular Matmul & `SYRK` ($XX^\top$)

We present seven exact integer ($\mathbb{Z}$, zero floating-point or rational denominators) bilinear algorithms improving published $\mathbb{Z}$-ranks for rectangular matrix multiplication (`<4, 11, 16>` and `<4, 11, 13>`) and structured symmetric rank-$k$ updates (`SYRK(n,k)` = lower triangle of $XX^\top$ for $`X \in \mathbb{Z}^{n \times k}`$).

## Verified Results & Live SOTA Comparison

| Problem | Format / Tensor | Prior Best $\mathbb{Z}$-Rank | **Ours $\mathbb{Z}$-Rank** | Max $|coeff|$ | Technique & SOTA Reference |
|---|---|---:|---:|---:|---|
| Matmul `<4,11,16>` | $4 \times 11$ by $11 \times 16$ | `480` (`ZT`/`Z`, Perminov 2026) | **477** (`-3`) | `2` | Exact SNF rank-3 clearing of `4x11x16_m477_Q.json` (`Q=477`); beats `arXiv:2606.02480` & `arXiv:2606.13408` |
| Matmul `<4,11,13>` | $4 \times 11$ by $11 \times 13$ | `401` (`ZT`/`Z`, Perminov 2026) | **400** (`-1`) | `7` | SNF $(10,21,15)$ reduction + $`\mathbb{F}_2`$ flip-walk + `--full` $p=2$ Hensel $\mathbb{Z}$-lift of `4x11x13_m397_Q.json` (`Q=397`); beats `arXiv:2606.02480` & `arXiv:2606.13408` |
| `SYRK(6,2)` | $XX^\top$, $`X \in \mathbb{Z}^{6 \times 2}`$ | `39` pub. DP (`37` tighter DP) | **36** (`-3` / `-1`) | `8` | Gauge-fixed 2-adic `--full` Hensel $\mathbb{Z}$-lift from $`\mathbb{F}_2`$ rank-36 scheme |
| `SYRK(6,3)` | $XX^\top$, $`X \in \mathbb{Z}^{6 \times 3}`$ | `57` ($\mathbb{Z}$ block `17+17+23`) | **54** (`-3`) | `3` | `--full` $p=2$ Hensel $\mathbb{Z}$-lift from $`\mathbb{F}_2`$ rank-54 scheme |
| `SYRK(6,5)` | $XX^\top$, $`X \in \mathbb{Z}^{6 \times 5}`$ | `92` pub. DP (`91` tighter DP) | **90** (`-2` / `-1`) | `8` | $\mathbb{Z}$-composition of `SYRK(6,2)=36` and `SYRK(6,3)=54` |
| `SYRK(6,6)` | $XX^\top$, $`X \in \mathbb{Z}^{6 \times 6}`$ | `110` ($\mathbb{Z}$ block `34+34+42`) | **108** (`-2`) | `3` | Composition (`composeZ`) of two `SYRK(6,3)=54` $\mathbb{Z}$-schemes |
| `SYRK(5,4)` | $XX^\top$, $`X \in \mathbb{Z}^{5 \times 4}`$ | `52` ($\mathbb{Z}$ block `26+26`) | **51** (`-1`) | `4` | Multi-walk `--full` $p=2$ Hensel $\mathbb{Z}$-lift from $`\mathbb{F}_2`$ rank-51 scheme |

### Literature Context & Transparent Scope
- **Rectangular Matmul (`arXiv:2606.02480` Perminov, June 2026; `arXiv:2606.13408` Lacelle, June 2026):** In `FastMatrixMultiplication/docs/ranks.md`, `<4,11,16>` has `ZT=480, Z=480, Q=477` and `<4,11,13>` has `ZT=401, Z=401, Q=397` (sourced from `gsidebottom` rational schemes). Our [4x11x16_m477_Z.json](schemes/4x11x16_m477_Z.json) and [4x11x13_m400_Z.json](schemes/4x11x13_m400_Z.json) strictly drop the exact $\mathbb{Z}$-rank from `480 -> 477` (`-3`) and `401 -> 400` (`-1`), respectively, without using rational denominators (note `max_coeff > 1`, so they improve $\mathbb{Z}$-rank rather than ternary `ZT`-rank).
- **`SYRK` (`arXiv:2511.10786v2` Khoruzhii–Gelß–Pokutta, Tables 1–3):** Pokutta et al. cataloged square structured `gt` ($XX^\top$) decompositions over $`\mathbb{F}_2, \mathbb{F}_3, \mathbb{Z}, \mathbb{Q}`$ for $n \in \{2,3,4,5\}$ (`gt(3,3)=17`, `gt(4,4)=34`, `gt(5,5)=63` over $\mathbb{Z}$) and report no `n=6` or rectangular `SYRK(n,k)` base cases. Combining `arXiv:2511.10786v2` Tables 1–3 with rectangular matmul $\mathbb{Z}$-ranks from `ranks.md` yields the best published DP composition bounds:
  - `SYRK(6,2)` ([Z_gt6_2_r36.txt](schemes/Z_gt6_2_r36.txt)): published DP **`39`** (`gt(4,2)+gt(2,2)+MM(4,2,2)` or `gt(3,2)+gt(3,2)+MM(3,2,3)` from `arXiv:2511.10786v2` + `ranks.md`, or `37` if also assuming an internal DP `SYRK(3,2)=11` + `MM(3,2,3)=15`), vs. our **`36`** (`-3` vs published DP, `-1` vs tighter DP);
  - `SYRK(6,3)` ([Z_gt6_3_r54.txt](schemes/Z_gt6_3_r54.txt)): $`2 \cdot \mathrm{gt}_{\mathbb{Z}}(3,3) + \mathrm{MM}_{\mathbb{Z}}(3,3,3) = 2(17) + 23 = 57`$ (vs. our **`54`**);
  - `SYRK(6,5)` ([Z_gt6_5_r90.txt](schemes/Z_gt6_5_r90.txt)): published DP **`92`** (`row(2+4) = SYRK(2,5)[15] + SYRK(4,1)[10] + gt(4,4)[34, arXiv:2511.10786v2 Table 3] + MM(2,5,4)[33, ranks.md 2x4x5 Z-rank]`, or `91` using `SYRK(6,2)[37] + SYRK(6,3)[54]`), vs. our **`90`** (`-2` vs published DP, `-1` vs tighter DP);
  - `SYRK(6,6)` ([Z_gt6_6_r108.txt](schemes/Z_gt6_6_r108.txt)): $`2 \cdot \mathrm{gt}_{\mathbb{Z}}(3,6) + \mathrm{MM}_{\mathbb{Z}}(3,6,3) = 2(34) + 42 = 110`$ using $`\mathrm{MM}_{\mathbb{Z}}(3,3,6) = 42`$ from `arXiv:2606.02480` (vs. our **`108`**);
  - `SYRK(5,4)` ([Z_gt5_4_r51.txt](schemes/Z_gt5_4_r51.txt)): $`\mathrm{gt}_{\mathbb{Z}}(5,2) + \mathrm{gt}_{\mathbb{Z}}(5,2) = 26 + 26 = 52`$ or $`\mathrm{gt}_{\mathbb{Z}}(5,3) + \mathrm{gt}_{\mathbb{Z}}(5,1) = 38 + 15 = 53`$ (vs. our **`51`**).
  Note that `(3,2)`, `(4,2)`, and `(5,2)` are not shipped here or in `arXiv:2511.10786v2` Table 3 (`43` ships `(6,2)`, `(6,3)`, `(6,5)`, `(6,6)`, `(5,4)`). Prior $`\mathbb{F}_2`$ flip-graph searches hit fractional obstructions over $\mathbb{Z}$; gauge-fixed and unrestricted-pivot $p=2$ Hensel lifting resolves them into exact $\mathbb{Z}$ algorithms with `max_coeff <= 8`.

## Paper & Verification
- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Run `python3 verify.py` (`< 5s`):
  - Verifies `SHA256SUMS` across all files.
  - Parses all 7 decompositions from scratch, strictly asserting exact integer types (`int`, zero floats/fractions).
  - Checks exact 3-tensor equality in `int64` over **all** entries of `<4,11,16>` (`44 x 176 x 64`), `<4,11,13>` (`44 x 143 x 52`), `gt(6,2)` (`12 x 12 x 21`), `gt(6,3)` (`18 x 18 x 21`), `gt(6,5)` (`30 x 30 x 21`), `gt(6,6)` (`36 x 36 x 21`), and `gt(5,4)` (`20 x 20 x 15`), plus random extreme-integer matrix evaluation tests (`entries in [-10^4, 10^4]`).
  - Rejects `7/7` planted negative controls (`NC1`–`NC7`).
