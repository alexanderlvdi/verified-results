# Exact `Cadical195` SAT Refutation of `PrefixGPT` (AAAI 2026) Table 1 (`48`-Bit, Depth `7`) & Unconditional Overlapping-DAG Optimality Certificates

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

We establish two exact SAT-certified theoretical results for parallel prefix adder circuits:

1. **Exact SAT Refutation of `PrefixGPT` (`arXiv:2511.19472v2`, AAAI 2026) Table 1 `(48-bit, d=7)` entries `94` (`Ko.`) and `98` (`Br.`):**
   Under `PrefixGPT`'s own exact `cell_map` legality and 1-indexed level definitions (`Mightlaus/PrefixGPT-AAAI26/src/utils/validation.py` and `level_utils.py`), `Cadical195` proves `cell_map(48, d <= 7, size <= 101)` is **UNSAT**, and exhibits the exact minimum-size `size = 102` circuit (`adders/sol_48_7_102.json`, matching `PrefixGPT`'s `Sk.`/`Ra.` `102` and refuting `94`/`98`).
2. **Unconditional Optimality Across Arbitrary Overlapping Idempotent Prefix DAGs (`overlap_dag`):**
   Prior exact SAT studies and ML/RL benchmarks (`PrefixGPT`, `ArithTree`, `PrefixRL`) optimize over the restricted `cell_map` grammar (at most one active interval per `(x, y)` with non-overlapping decomposition `(x, k) o (k-1, y)`). We extend the SAT model to **arbitrary overlapping idempotent associative DAGs** (`(x, k) o (m, y)` with `y < k <= m + 1 <= x`) and prove `overlap_dag(16, d <= 5, size <= 30)` and `overlap_dag(24, d <= 6, size <= 44)` are **UNSAT**, certifying `31` and `45` as unconditional global minima across all overlapping idempotent prefix topologies.

## Exact SAT Bounds & Refutations

| Bit-Width | Depth ($`d`$) | Model Class | Minimum Size | Literature Claim / Prior Status | Certificate |
|---:|---:|---|---:|---|---|
| 16 | 5 | Arbitrary Overlapping DAG | **31** | `PrefixGPT` / `ArithTree` (`31` in `cell_map`) | **UNSAT $`\le 30`$** (`overlap_dag`, `0.32s`) |
| 24 | 6 | Arbitrary Overlapping DAG | **45** | `PrefixGPT` / `ArithTree` (`45` in `cell_map`) | **UNSAT $`\le 44`$** (`overlap_dag`, `4.21s`) |
| 48 | 7 | `cell_map` (`PrefixGPT` spec) | **102** | **`PrefixGPT` Table 1 claims `94` (`Ko.`) & `98` (`Br.`)** | **UNSAT $`\le 101`$** (`cell_map`, `26.23s`), **refuting `94`/`98`** |

### Literature Context
- **`PrefixGPT` (`arXiv:2511.19472v2`, AAAI 2026, Table 1):** Reports `48-bit, Depth 7` sizes `102` (`Sk.`), `94` (`Ko.`), `98` (`Br.`), `102` (`Ra.`). Direct inspection of `Mightlaus/PrefixGPT-AAAI26` (`src/utils/validation.py` `check_legal` and `src/utils/level_utils.py` `count_level`, cross-checked against `best_designs/*.cell`) confirms identical 1-indexed depth (`max_level = 7`) and off-diagonal node count `size = sum(cell_map[x,y] for y < x)`. Exact UNSAT proofs (`size <= 101` UNSAT; `size <= 98` and `size <= 94` UNSAT) establish `102` as the true exact minimum and show that no legal `48-bit, d=7` `cell_map` of size `94` or `98` exists.
- **`ArithTree` (`arXiv:2405.06758v1`, NeurIPS 2024, Table 1) & `Zhu-Cheng-Graham` (`ACM TODAES 2006`):** `N_Z(4)=12<16`, `N_Z(5)=20<24`, and `N_Z(6)=33<48`, so none of `(16,5)`, `(24,6)`, or `(48,7)` permit zero-deficiency (`2n - 2 - (d-1)`).

## Verification
Run `python3 verify.py` (`~32s`):
- Verifies `SHA256SUMS` across all 8 package files (`README.md`, `paper.tex`, `paper.pdf`, `verify.py`, `adders/*.json`).
- Checks exact `cell_map` legality and depth `(sz, d)` for `sol_16_5_31.json`, `sol_24_6_45.json`, and `sol_48_7_102.json`, plus `Cadical195` bit-blasted SAT equivalence miters proving exact binary addition $`S = A + B \pmod{2^n}`$ with `cout` across all $`2^{2n}`$ inputs.
- Re-runs exact `Kissat404` UNSAT proofs: `overlap_dag(16, d<=5, s<=30)`, `overlap_dag(24, d<=6, s<=44)`, and `cell_map(48, d<=7, s<=101)`.
- Rejects `6/6` planted negative controls (`NC1`–`NC6`).
