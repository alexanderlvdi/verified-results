# Pareto-Optimal SHA-256 Boolean Circuits (`{AND, XOR, XNOR, NOT}`)

We present five verified Straight-Line Program (SLP) Boolean circuits for the full 64-round **SHA-256** compression function, pushing both the **minimum AND-count (multiplicative complexity)** and **minimum AND-depth** Pareto frontiers for both fixed-IV (`512`-bit input) and arbitrary-IV (`768`-bit input) specifications, alongside two SAT-synthesized 32-bit parallel prefix adders (`sol_32_7_56.json` and `sol_32_6_74.json`).

## Live-Verified SOTA Comparison

| Circuit / Reference | Inputs | #AND | #XOR + #XNOR | #NOT / #INV | Total Gates | AND-depth | Status vs SOTA |
|---|---:|---:|---:|---:|---:|---:|---|
| NIST `sha256-input512.slp` (2020) | 512 | 22,385 | 93,142 | 355 | 115,882 | 1,604 | Baseline |
| Goldfeder `sha256Final.txt` | 512 | 22,272 | 91,780 | 2,194 | 116,246 | — | Baseline |
| **Ours `sha256_input512_min_and`** | 512 | **22,226** | 104,644 | 17,217 | 144,087 | 1,605 | **`-46` AND vs Goldfeder (`-159` vs NIST)** |
| **Ours `sha256_input512_balanced_551`** | 512 | **37,894** | 127,066 | 24,450 | 189,410 | **551** | **`2.91x` shallower AND-depth vs NIST** |
| **Ours `sha256_input512_low_depth_490`** | 512 | **47,128** | 126,917 | 25,687 | 199,732 | **490** | **`3.27x` shallower AND-depth vs NIST** |
| NIST `sha256-iv256+input512.slp` (2020) | 768 | 22,632 | 95,642 | 13 | 118,287 | 1,607 | Baseline |
| Bristol Fashion `sha256.txt` (file / table) | 768 | 22,572 / 22,573 | 110,644 | 1,856 | 135,072 / 135,073 | 1,607 | Baseline |
| Häner & Soeken (`arXiv:2006.03845`, Table 1) | 768 | 450,447 | — | — | — | 1,519 | Prior depth SOTA |
| **Ours `sha256_iv256_input512_min_and`** | 768 | **22,520** | 107,576 | 17,282 | 147,378 | **1,607** | **Strictly dominates Bristol (`-52` file / `-53` table AND) & NIST (`-112` AND)** |
| **Ours `sha256_iv256_input512_low_depth_490`** | 768 | **47,896** | 129,936 | 26,000 | 203,832 | **490** | **Beats Häner & Soeken (`3.10x` shallower, `9.40x` fewer ANDs) & NIST/Bristol (`3.28x` shallower)** |

### Linear-Gate Tradeoff & Prefix Adder SOTA
- **XOR/NOT tradeoff (transparently reported):** Our circuits target MPC / FHE / ZK multiplicative complexity (`#AND`) and multiplicative depth (`AND-depth`), where XOR/NOT gates are free or inexpensive. As seen in the table above, our minimum-AND circuits emit more linear/NOT gates (`104,644` XOR+XNOR + `17,217` NOT on 512b vs `93,142` + `355` in NIST and `91,780` + `2,194` in Goldfeder; `107,576` + `17,282` on 768b vs `110,644` + `1,856` in Bristol Fashion and `95,642` + `13` in NIST) because no post-synthesis XAG/NOT-bubble resubstitution pass was applied to collapse uncancelled NOTs.
- **32-bit parallel prefix adders:** `adders/sol_32_7_56.json` achieves **size `56` at depth `7`** (`0` deficiency), beating **PrefixGPT (`arXiv:2511.19472v2` Table 1: `57`)** and **PrefixRL (`57`)**; `adders/sol_32_6_74.json` achieves **size `74` at depth `6`**. Both are proved exact across all $`2^{64}`$ inputs via `CaDiCaL` SAT miters.

### Literature Context
- **NIST Circuit Complexity Project** (`usnistgov/Circuits`, `data/slp/sha/`): `sha256-input512.slp` (`22,385` AND, `AND_depth = 1,604`) and `sha256-iv256+input512.slp` (`22,632` AND, `AND_depth = 1,607`).
- **Bristol Fashion MPC Circuits** (`nigelsmart.github.io/MPC-Circuits/`, `sha256.txt`): `22,572` AND, `110,644` XOR, `1,856` INV, `135,072` total gates (`AND_depth = 1,607`) in the circuit file; `22,573` AND / `135,073` total gates in Smart's HTML summary table. Our `sha256_iv256_input512_min_and` saves `-52` AND (vs file) / `-53` AND (vs table) at the same `AND_depth = 1,607`.
- **Häner & Soeken (`arXiv:2006.03845`, 2020, Table 1)**: prior SHA-256 multiplicative-depth optimization reduced `AND_depth` from `1,607` (`22,573` AND) to `1,519` at the cost of `450,447` AND gates. Our `sha256_iv256_input512_low_depth_490` cuts `AND_depth` to `490` (`3.10x` shallower) using `47,896` ANDs (`9.40x` fewer ANDs).
- **Goldfeder** (`stevengoldfeder.com`, `sha256Final.txt`): `22,272` AND, `91,780` XOR, `2,194` INV, `116,246` total gates (AND-depth not reported/verified directly here, listed as `—`).
- **Ido Rosenbaum (IACR ePrint 2026/3158)**: establishes exact multiplicative complexity for isolated $`k`$-word + constant $`K`$ modular additions, without improving full-circuit AND-depth (`1,604`–`1,607`).

## Key Algebraic & Structural Techniques
1. **Round-0 $`T_1`$ Elimination & Shared Carry-Save (`min_and`):** In Round 0 with fixed IV, $`\Sigma_1(e_0)`$, $`\text{Ch}(e_0,f_0,g_0)`$, $`\Sigma_0(a_0)`$, $`\text{Maj}(a_0,b_0,c_0)`$, $`h_0`$, and $`d_0`$ are all constants, eliminating the explicit $`T_1`$ ripple adder (`-30` ANDs). In rounds $`t \ge 1`$, replacing separate $`T_2 = \Sigma_0(a) + \text{Maj}`$ and $`a_{\text{new}} = T_1 + T_2`$ (`31 + 31 = 62` ANDs) with $`\text{CSA}(T_1, \Sigma_0(a), \text{Maj})`$ + ripple addition (`31 + 30 = 61` ANDs) saves `1` AND per round (`-63` ANDs), combined with inverter-bubble XAG canonicalization and 1-AND `Maj`/`Ch` templates.
2. **Critical-Path Carry-Save Scheduling + SAT-Optimal 32-bit Prefix Adders (`low_depth_490` / `balanced_551`):** Since the register $`e_t`$ lags $`a_t`$ by ~14 AND-levels and $`h_t + K_t + W_t`$ is independent of $`(a_t, e_t)`$, pre-reducing $`(d_t, h_t, K_t, W_t)`$ via carry-save adders and evaluating the critical $`e_{\text{new}}, a_{\text{new}}`$ additions with SAT-optimal 32-bit parallel prefix trees (depth-6 `74`-node prefix tree for `AND_depth = 490`, and zero-deficiency depth-7 `56`-node prefix tree for `AND_depth = 551`) cuts multiplicative depth from `1,604`–`1,607` down to `490` (`-69.5%`), while keeping off-critical message schedule additions $`W_t`$ ripple-carry (`30` ANDs).

## Paper & Verification
- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Standalone zero-shared-code verifier (`< 25s`):
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
- Checks `SHA256SUMS` integrity, parses all 5 `.slp.gz` circuits from scratch, checks acyclic DAG validity, gate counts, and exact `AND_depth`.
- Evaluates 60 test vectors (NIST CAVP `""`, `"abc"`, 55-byte block, all-zeros, all-ones, and 55 deterministic random 512/768-bit inputs) against an independent pure-Python FIPS 180-4 reference (`hashlib.sha256` & `sha256_compress_ref`).
- Runs `CaDiCaL` SAT miter checks proving exact equivalence across all $`2^{64}`$ inputs for the embedded 32-bit prefix adders and 1-AND `Ch`/`Maj`/CSA primitives.
- Rejects `7/7` planted negative controls (`NC1`–`NC7`).
