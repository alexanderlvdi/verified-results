# Exact Minimum AND-Depth (Depth 3) Boolean Circuits for SKINNY-128 S-Box and Inverse S-Box

## Summary of Verified Records

Using SAT-based layered multiplicative-complexity synthesis (`CaDiCaL 1.5.3`) followed by multi-start Paar XOR/depth minimization, we construct the first **AND-depth 3** Boolean straight-line circuits for **both** the 8-bit **SKINNY-128** forward S-box ($`S_8`$) and inverse S-box ($`S_8^{-1}`$).

| Target | Circuit | AND-Depth | AND Gates | XOR Gates | NOT Gates | Gate Depth | Notes / Reference |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| SKINNY-128 $`S_8`$ | Native (Beierle et al., CRYPTO 2016) | 4 | 8 | 8 | 2 | 10 | 8 NOR + 8 XOR (`rweather/lightweight-crypto`) |
| SKINNY-128 $`S_8`$ | Arithmetic MPC (ePrint 2023/1426) | 5 | — | — | — | — | Polynomial decomposition (down from depth 9) |
| **SKINNY-128 $`S_8`$** | **`skinny128_sbox_d3_a10.slp`** | **3 (optimal)** | **10** | **31** | **4** | **15** | **Strict `-25%` AND-depth reduction vs native (`4 -> 3`)** |
| SKINNY-128 $`S_8^{-1}`$ | Native (Beierle et al., CRYPTO 2016) | 4 | 8 | 8 | 2 | 10 | Inverse of native 4-round NOR/XOR construction |
| **SKINNY-128 $`S_8^{-1}`$** | **`skinny128_invsbox_d3_a10.slp`** | **3 (optimal)** | **10** | **31** | **4** | **10** | **Strict `-25%` AND-depth reduction vs native (`4 -> 3`)** |

## Mathematical Optimality of AND-Depth 3

Exact Möbius Algebraic Normal Form (ANF) transform over $`\mathbb{F}_2^8`$ establishes:
- $`\deg(S_8) = [6, 5, 2, 2, 4, 2, 2, 4]`$, maximum degree $= 6$.
- $`\deg(S_8^{-1}) = [4, 3, 2, 2, 6, 2, 5, 2]`$, maximum degree $= 6$.

Any Boolean circuit over $\{\mathrm{AND}, \mathrm{XOR}, \mathrm{NOT}\}$ of multiplicative depth $D$ computes Boolean functions of algebraic degree at most $2^D$. Since $2^2 = 4 < 6$, **AND-depth $\le 2$ is mathematically impossible** for both $`S_8`$ and $`S_8^{-1}`$. Hence **AND-depth 3 is exact and globally optimal**.

## Full-Cipher Impact

Replacing the S-box layer in masked hardware, FHE, or MPC evaluations reduces total cipher AND-depth by **25%** vs native (and **40%** vs ePrint 2023/1426 depth 5):
- **SKINNY-128-128 (40 rounds):** `160 -> 120` AND-depth (`200 -> 120` vs ePrint 2023/1426)
- **SKINNY-128-256 (48 rounds):** `192 -> 144` AND-depth (`240 -> 144` vs ePrint 2023/1426)
- **SKINNY-128-384 (56 rounds):** `224 -> 168` AND-depth (`280 -> 168` vs ePrint 2023/1426)

## Literature / Novelty Verification

- **Beierle et al. (CRYPTO 2016, Section 2.2)** & `rweather/lightweight-crypto` (`internal-skinny128.c`): native Boolean S-box has AND-depth 4 (8 NORs, 8 XORs).
- **IACR ePrint 2023/1426** (*"Arithmetic Circuit Implementations of S-boxes for SKINNY and PHOTON in MPC"*): reduces SKINNY-128 S-box multiplicative depth from 9 to 5.
- **IACR ePrint 2025/961** (*"Addendum to How Small Can S-boxes Be?"*) & **2026/2488** (*"Yoshan"*): optimize SKINNY-64 (4-bit) / AES / alternative S-boxes; neither reports an AND-depth 3 circuit for SKINNY-128 $`S_8`$ or $`S_8^{-1}`$.
- **arXiv** (`novelty_check.py --arxiv "SKINNY S-box" --arxiv "SKINNY-128 AND depth"`): `0` hits; **GitHub** (`SKINNY+S-box`, `SKINNY-128+S-box`): `0` repos.

## Standalone Verification

Run `python3 verify.py` and `sha256sum -c SHA256SUMS`. `verify.py` independently verifies:
1. Reference `skinny128_ref` matches `OFFICIAL_SKINNY128_SBOX` on all 256 inputs and forms a bijection.
2. Exact Möbius ANF degrees (`max = 6`) proving `AND-depth <= 2` is impossible.
3. Exhaustive 256/256 truth-table match, AND-count (`10`), AND-depth (`3`), and `0` dead gates for both `skinny128_sbox_d3_a10.slp` and `skinny128_invsbox_d3_a10.slp`.
4. All 7 planted negative controls (output polarity flip, corrupted AND wire, AND->XOR replacement, depth-4 violation, hidden extra AND gate, fwd-vs-inv mismatch, dead-gate injection) reject cleanly.

## Negative Results Log (Campaign A)

- Matrix Multiplication (`<4,4,4> r=48`, `<3,3,6> r=41` from `Q` basin): all 100+ `F_3` candidates lifted back to `Q` (`max_den` 8–16) with `0` integer `Z` lifts; `<3,12,16> r=431` `F_2` flip-graph yielded `0` rank drops.
- `SYRK` ($X^\top X$): $\mathbb{Z}$ schemes verified for `<2,2> r=5` and `<3,2> r=8` (tying Dumas et al. / block-sum); `<4,2> r=9` yielded $`\mathbb{F}_3`$ isotropic artifacts and continuous $\mathbb{R}$ residual `6.66e-16` that did not snap to integer/half-integer rationals.
