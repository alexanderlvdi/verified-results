# Exact Integer ($\mathbb{Z}$) & Ternary (`ZT`) Tensor Rank Records for Rectangular Matmul & `SYRK` ($XX^\top$)

We present twenty-nine exact integer ($\mathbb{Z}$, zero floating-point or rational denominators) and ternary (`ZT`, entries in `{-1, 0, +1}`) bilinear algorithms improving published $\mathbb{Z}$-ranks, `ZT`-ranks, and DP composition bounds for rectangular matrix multiplication (`<4,11,16>`, `<4,11,14>`, `<4,11,13>`, `<4,13,15>`, `<6,9,16>`, `<8,11,12>`, `<8,12,14>`, `<9,10,11>`, `<9,10,14>`, `<9,11,12>`, `<9,13,14>`, `<9,14,16>`, `<11,14,16>`, `<12,12,15>`, `<12,13,15>`, `<12,16,16>`) and structured symmetric rank-$k$ updates (`SYRK(n,k)` = lower triangle of $XX^\top$ for $`X \in \mathbb{Z}^{n \times k}`$).

## Verified Results & Live SOTA Comparison

| Problem | Format / Tensor | Prior Best Rank / DP Bound | **Ours Rank** | Max $|coeff|$ | Technique & SOTA Reference |
|---|---|---:|---:|---:|---|
| Matmul `<4,11,16>` ($\mathbb{Z}$) | $4 \times 11$ by $11 \times 16$ | `480` (`ZT`/`Z`, Perminov 2026) | **477** (`-3`, $\mathbb{Z}$) | `2` | Exact SNF rank-3 clearing of `4x11x16_m477_Q.json` (`Q=477`); beats `arXiv:2606.02480` & `arXiv:2606.13408` |
| Matmul `<4,11,16>` (`ZT`) | $4 \times 11$ by $11 \times 16$ | `480` (`ZT`, `ranks.md`) | **478** (`-2`, `ZT`) | `1` | Subset split + ternary-capped flip walk (`4x11x16_m478_ZT.brent.txt`) |
| Matmul `<4,11,14>` (`ZT`) | $4 \times 11$ by $11 \times 14$ | `429` (`ZT`, `ranks.md`; `Z=426`) | **428** (`-1`, `ZT`) | `1` | Split + ternary-capped flip walk (`4x11x14_m428_ZT.brent.txt`) |
| Matmul `<4,11,13>` ($\mathbb{Z}$) | $4 \times 11$ by $11 \times 13$ | `401` (`ZT`/`Z`, Perminov 2026; `400` prior) | **399** (`-2` vs pub.) | `4` | Concise $(5,12,9)$ $`\mathbb{F}_2`$ flip-walk + 2-adic Hensel $\mathbb{Z}$-lift (`4x11x13_m399_Z.json`) |
| Matmul `<4,13,15>` (`ZT`) | $4 \times 13$ by $13 \times 15$ | `536` (`ZT`, `ranks.md`; `Z=532`) | **533** (`-3`, `ZT`) | `1` | Unimodular $`\mathrm{GL}_{\mathbb{Z}}$` sandwich + ternary split (`4x13x15_m533_ZT.brent.txt`) |
| Matmul `<6,9,16>` (`ZT`) | $6 \times 9$ by $9 \times 16$ | `572` (`ZT`, `ranks.md`; `Z=568`) | **571** (`-1`, `ZT`) | `1` | Unimodular sandwich + split + walk (`6x9x16_m571_ZT.brent.txt`) |
| Matmul `<8,11,12>` (`ZT`) | $8 \times 11$ by $11 \times 12$ | `690` (`ZT`, `ranks.md`; `Z=684`) | **688** (`-2`, `ZT`) | `1` | Unimodular sandwich + ternary split (`8x11x12_m688_ZT.brent.txt`) |
| Matmul `<8,12,14>` (`ZT`) | $8 \times 12$ by $12 \times 14$ | `861` (`ZT`, `ranks.md`; `Z=856`) | **857** (`-4`, `ZT`) | `1` | Ternary split (`859`) + ternary flip walk (`8x12x14_m857_ZT.brent.txt`) |
| Matmul `<9,10,11>` (`ZT`) | $9 \times 10$ by $10 \times 11$ | `661` (`ZT`, `ranks.md`; `Z=653`) | **657** (`-4`, `ZT`) | `1` | Unimodular sandwich + split + walk (`9x10x11_m657_ZT.brent.txt`) |
| Matmul `<9,10,14>` (`ZT`) | $9 \times 10$ by $10 \times 14$ | `820` (`ZT`, `ranks.md`; `Z=814`) | **814** (`-6`, **`= Z`**) | `1` | Unimodular sandwich + ternary split (`9x10x14_m814_ZT.brent.txt`) |
| Matmul `<9,11,12>` (`ZT`) | $9 \times 11$ by $11 \times 12$ | `762` (`ZT`, `ranks.md`; `Z=756`) | **756** (`-6`, **`= Z`**) | `1` | Unimodular sandwich + ternary split (`9x11x12_m756_ZT.brent.txt`) |
| Matmul `<9,13,14>` (`ZT`) | $9 \times 13$ by $13 \times 14$ | `1050` (`ZT`, `ranks.md`; `Z=1039`) | **1040** (`-10`, `ZT`) | `1` | Unimodular sandwich + ternary split (`9x13x14_m1040_ZT.brent.txt`) |
| Matmul `<9,14,16>` (`ZT`) | $9 \times 14$ by $14 \times 16$ | `1260` (`ZT`, `ranks.md`; `Z=1256`) | **1257** (`-3`, `ZT`) | `1` | Exact ternary split from published `Z=1256` (`9x14x16_m1257_ZT.brent.txt`) |
| Matmul `<11,14,16>` (`ZT`) | $11 \times 14$ by $14 \times 16$ | `1550` (`ZT`, `ranks.md`; `Z=1540`) | **1540** (`-10`, **`= Z`**) | `1` | Unimodular sandwich + ternary split (`11x14x16_m1540_ZT.brent.txt`) |
| Matmul `<12,12,15>` (`ZT`) | $12 \times 12$ by $12 \times 15$ | `1326` (`ZT`, `ranks.md`; `Z=1320`) | **1320** (`-6`, **`= Z`**) | `1` | Unimodular sandwich + ternary split (`12x12x15_m1320_ZT.brent.txt`) |
| Matmul `<12,13,15>` (`ZT`) | $12 \times 13$ by $13 \times 15$ | `1464` (`ZT`, `ranks.md`; `Z=1443`) | **1449** (`-15`, `ZT`) | `1` | Unimodular sandwich + ternary split (`12x13x15_m1449_ZT.brent.txt`) |
| Matmul `<12,16,16>` (`ZT`) | $12 \times 16$ by $16 \times 16$ | `1862` (`ZT`, `ranks.md`; `Z=1830`) | **1839** (`-23`, `ZT`) | `1` | Ternary split (`1848`) + ternary flip walk (`12x16x16_m1839_ZT.brent.txt`) |
| `SYRK(5,4)` | $XX^\top$, $`X \in \mathbb{Z}^{5 \times 4}`$ | `52` ($\mathbb{Z}$ block `26+26`) | **51** (`-1`) | `4` | Multi-walk `--full` $p=2$ Hensel $\mathbb{Z}$-lift from $`\mathbb{F}_2`$ rank-51 scheme |
| `SYRK(6,2)` | $XX^\top$, $`X \in \mathbb{Z}^{6 \times 2}`$ | `39` pub. DP (`37` tighter DP) | **36** (`-3` / `-1`) | `8` | Gauge-fixed 2-adic `--full` Hensel $\mathbb{Z}$-lift from $`\mathbb{F}_2`$ rank-36 scheme |
| `SYRK(6,3)` | $XX^\top$, $`X \in \mathbb{Z}^{6 \times 3}`$ | `57` ($\mathbb{Z}$ block `17+17+23`) | **54** (`-3`) | `3` | `--full` $p=2$ Hensel $\mathbb{Z}$-lift from $`\mathbb{F}_2`$ rank-54 scheme |
| `SYRK(6,4)` | $XX^\top$, $`X \in \mathbb{Z}^{6 \times 4}`$ | `72` pub. & tighter DP (`36+36`; `71` prior) | **70** (`-2` / `-1`) | `3` | Gauge-fixed 2-adic `--full` Hensel $\mathbb{Z}$-lift from $`\mathbb{F}_2`$ rank-70 scheme |
| `SYRK(6,5)` | $XX^\top$, $`X \in \mathbb{Z}^{6 \times 5}`$ | `92` pub. DP (`91` tighter DP) | **90** (`-2` / `-1`) | `8` | $\mathbb{Z}$-composition of `SYRK(6,2)=36` and `SYRK(6,3)=54` |
| `SYRK(6,6)` | $XX^\top$, $`X \in \mathbb{Z}^{6 \times 6}`$ | `110` pub. DP (`107` prior) | **106** (`-4` / `-1`) | `8` | $\mathbb{Z}$-composition of `SYRK(6,4)=70` and `SYRK(6,2)=36` |
| `SYRK(6,7)` | $XX^\top$, $`X \in \mathbb{Z}^{6 \times 7}`$ | `129` pub. DP (`125` prior) | **124** (`-5` / `-1`) | `3` | $\mathbb{Z}$-composition of `SYRK(6,4)=70` and `SYRK(6,3)=54` |
| `SYRK(6,8)` | $XX^\top$, $`X \in \mathbb{Z}^{6 \times 8}`$ | `143` pub. & tighter DP (`142` prior) | **140** (`-3` / `-2`) | `3` | $\mathbb{Z}$-composition of two `SYRK(6,4)=70` $\mathbb{Z}$-schemes |
| `SYRK(6,9)` | $XX^\top$, $`X \in \mathbb{Z}^{6 \times 9}`$ | `163` pub. DP (`161` DP `71+90`) | **160** (`-3` / `-1`) | `8` | $\mathbb{Z}$-composition of `SYRK(6,4)=70` and `SYRK(6,5)=90` |
| `SYRK(7,2)` | $XX^\top$, $`X \in \mathbb{Z}^{7 \times 2}`$ | `51` pub. DP (`50` / `49` DP) | **48** (`-3` / `-1`) | `4` | Gauge-fixed 2-adic Hensel $\mathbb{Z}$-lift from $`\mathbb{F}_2`$ rank-48 scheme |
| `SYRK(7,3)` | $XX^\top$, $`X \in \mathbb{Z}^{7 \times 3}`$ | `75` pub. DP (`72` tighter DP) | **71** (`-4` / `-1`) | `2` | Gauge-fixed 2-adic `--full` Hensel $\mathbb{Z}$-lift from $`\mathbb{F}_2`$ rank-71 scheme |
| `SYRK(8,3)` | $XX^\top$, $`X \in \mathbb{Z}^{8 \times 3}`$ | `94` pub. DP (`93` shipped DP / `91` int. DP) | **90** (`-4` / `-3` / `-1`) | `1` | Support-structured 2-adic Hensel $\mathbb{Z}$-lift (`{-1,0,+1}`, `nnz=1055`) |

### Literature Context & Transparent Scope
- **Rectangular Matmul (`arXiv:2606.02480` Perminov, June 2026; `arXiv:2606.13408` Lacelle, June 2026):** In `FastMatrixMultiplication/docs/ranks.md`, our [4x11x16_m477_Z.json](schemes/4x11x16_m477_Z.json) and [4x11x13_m399_Z.json](schemes/4x11x13_m399_Z.json) strictly drop exact $\mathbb{Z}$-rank (`480 -> 477` and `401 -> 399`) with `max_coeff > 1` (improving $\mathbb{Z}$-rank without altering `ZT`), while our fifteen ternary (`{-1, 0, +1}`) schemes (`schemes/*_ZT.brent.txt`) strictly improve the **`ZT` column only** across `<4,11,16>` (`480->478`), `<4,11,14>` (`429->428`), `<4,13,15>` (`536->533`), `<6,9,16>` (`572->571`), `<8,11,12>` (`690->688`), `<8,12,14>` (`861->857`), `<9,10,11>` (`661->657`), `<9,10,14>` (`820->814 = Z`), `<9,11,12>` (`762->756 = Z`), `<9,13,14>` (`1050->1040`), `<9,14,16>` (`1260->1257`), `<11,14,16>` (`1550->1540 = Z`), `<12,12,15>` (`1326->1320 = Z`), `<12,13,15>` (`1464->1449`), and `<12,16,16>` (`1862->1839`) — derived via $`\mathrm{GL}_{\mathbb{Z}}$` isotropy sandwiching, ternary splitting, and flip-walk compression from the published non-ternary $\mathbb{Z}$ schemes in `ranks.md` (and `477` for `<4,11,16>`), whose $\mathbb{Z}$ and $\mathbb{Q}$ bounds remain unchanged.
- **`SYRK` (`arXiv:2511.10786v2` Khoruzhii–Gelß–Pokutta, Tables 1–3):** Pokutta et al. cataloged square structured `gt` ($XX^\top$) decompositions over $`\mathbb{F}_2, \mathbb{F}_3, \mathbb{Z}, \mathbb{Q}`$ for $n \in \{2,3,4,5\}$ (`gt(3,3)=17`, `gt(4,4)=34`, `gt(5,5)=63` over $\mathbb{Z}$) and report no `n >= 6` or rectangular `SYRK(n,k)` base cases (`RXTX` `arXiv:2505.09814v2` likewise has no rectangular `SYRK` base cases). Combining `arXiv:2511.10786v2` Tables 1–3 with rectangular matmul $\mathbb{Z}$-ranks from `ranks.md` (`MM_Z(2,4,4)=26`, `MM_Z(3,3,4)=29`, `MM_Z(2,3,5)=25`, `MM_Z(2,5,4)=33`, `MM_Z(3,2,3)=15`, `MM_Z(4,2,2)=14`, `MM_Z(3,3,6)=42`, `MM_Z(2,7,4)=45`, `MM_Z(2,8,4)=51`, `MM_Z(3,2,4)=20`, `MM_Z(1,2,6)=12`) yields the published DP composition bounds:
  - `SYRK(5,4)` ([Z_gt5_4_r51.txt](schemes/Z_gt5_4_r51.txt)): `26+26 = 52` vs **`51`**;
  - `SYRK(6,2)` ([Z_gt6_2_r36.txt](schemes/Z_gt6_2_r36.txt)): pub. DP `39` (`37` tighter DP) vs **`36`**;
  - `SYRK(6,3)` ([Z_gt6_3_r54.txt](schemes/Z_gt6_3_r54.txt)): `2(17)+23 = 57` vs **`54`**;
  - `SYRK(6,4)` ([Z_gt6_4_r70.txt](schemes/Z_gt6_4_r70.txt)): pub. DP `72` (`gt(2,4)[12]+gt(4,4)[34]+MM(2,4,4)[26]`) / prior `71` vs **`70`**;
  - `SYRK(6,5)` ([Z_gt6_5_r90.txt](schemes/Z_gt6_5_r90.txt)): pub. DP `92` (`SYRK(2,5)[15]+SYRK(4,1)[10]+gt(4,4)[34]+MM(2,5,4)[33]`, or `91` via `37+54`) vs **`90`**;
  - `SYRK(6,6)` ([Z_gt6_6_r106.txt](schemes/Z_gt6_6_r106.txt)): pub. DP `110` (`2(34)+42`, or `107` prior) vs **`106`** (`70+36`);
  - `SYRK(6,7)` ([Z_gt6_7_r124.txt](schemes/Z_gt6_7_r124.txt)): pub. DP `129` (`gt(2,7)[21]+gt(4,7)[63]+MM(2,7,4)[45]`, or `125` prior) vs **`124`** (`70+54`);
  - `SYRK(6,8)` ([Z_gt6_8_r140.txt](schemes/Z_gt6_8_r140.txt)): pub. & tighter DP `143` (`gt(2,8)[24]+gt(4,8)[68]+MM(2,8,4)[51]`, or `142` prior) vs **`140`** (`70+70`);
  - `SYRK(6,9)` ([Z_gt6_9_r160.txt](schemes/Z_gt6_9_r160.txt)): pub. DP `163` (`gt(2,9)[27]+gt(4,9)[77]+MM(2,9,4)[59]`, or `161` via `71+90`) vs **`160`** (`70+90`);
  - `SYRK(7,2)` ([Z_gt7_2_r48.txt](schemes/Z_gt7_2_r48.txt)): pub. DP `51` (`SYRK(3,2)[12]+SYRK(4,2)[19]+MM(3,2,4)[20]`), `50` (`SYRK(1,2)[2]+SYRK(6,2)[36]+MM(1,2,6)[12]`), and tighter DP `49` (`18+11+20`) vs **`48`**;
  - `SYRK(7,3)` ([Z_gt7_3_r71.txt](schemes/Z_gt7_3_r71.txt)): pub. DP `75` (`gt(4,3)[29]+gt(3,3)[17]+MM(4,3,3)[29]`, or internal DP `72` using `SYRK(5,3)=38`) vs **`71`**;
  - `SYRK(8,3)` ([Z_gt8_3_r90.txt](schemes/Z_gt8_3_r90.txt)): pub. DP `94` (`SYRK(5,3)[41]+SYRK(3,3)[17]+MM(3,3,5)[36]`), shipped-`43` DP `93` (`SYRK(2,3)[9]+SYRK(6,3)[54]+MM(2,3,6)[30]`), and internal DP `91` (`38+17+36`, where `SYRK(5,3)=38` is an internal DP bound) vs **`90`** (pure ternary `{-1,0,+1}`, `max_coeff=1`).

## Paper & Verification
- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Run `python3 verify.py` (`< 10s`):
  - Verifies `SHA256SUMS` across all files.
  - Parses all 29 decompositions from scratch, strictly asserting exact integer types (`int`, zero floats/fractions) and `{-1, 0, +1}` for all 15 ternary `ZT` schemes.
  - Checks exact 3-tensor equality in `int64` over **all** entries across all 17 rectangular matmul tensors (`2` $\mathbb{Z}$ + `15` `ZT`) and 12 `SYRK` tensors, plus 10 random extreme-integer `[-10^4, 10^4]` matrix evaluations per scheme.
  - Rejects `8/8` planted negative controls (`NC1`–`NC8`).
