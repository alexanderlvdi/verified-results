# Exact Multiplicative Complexity of the Inverse PRIMATEs S-Box: $`\mathrm{MC}(\mathrm{PRIMATEs}^{-1}) = 8`$

Closes the open multiplicative-complexity gap $`\mathrm{MC}(\mathrm{PRIMATEs}^{-1}) \in [7, 8]`$ from Zhang and Huang (IACR ePrint 2023/1721, Table 9), which previously narrowed Stoffelen's range $`[6, 10]`$ (FSE 2016 / IACR ePrint 2016/198), establishing the exact value:

$$`\mathrm{MC}(\mathrm{PRIMATEs}^{-1}) = 8`$$

for the inverse of the 5-bit PRIMATEs S-box (PRIMATEs v1.02 specification, Table 3).

## Scope & SOTA Comparison (Transparent Attribution)

| Metric | Stoffelen (FSE 2016 / `2016/198`) | Zhang & Huang (`2023/1721` Table 9) | This Work | Notes |
| :--- | :---: | :---: | :---: | :--- |
| Lower bound | $`6`$ | $`7`$ | **`8`** | **New exact lower bound** via exhaustive linear-span BFS (`66,341` spans across levels `0..6` proving `K=7` infeasible) |
| Upper bound | $`10`$ | $`8`$ | **`8`** | Independently verified `8`-AND circuits ([primateinv_8AND.json](primateinv_8AND.json): `8 AND, 79 XOR, 7 NOT`; Paar-compressed [primateinv_8AND_paar.json](primateinv_8AND_paar.json): `8 AND, 40 XOR, 7 NOT`) |
| Exact MC | $`[6, 10]`$ | $`[7, 8]`$ | **`8`** | Gap closed (`8 = 8`) |

- **What is new:** Only the **lower bound** ($`\mathrm{MC}(\mathrm{PRIMATEs}^{-1}) \ge 8`$) is new; Zhang & Huang (`ePrint 2023/1721`, Table 9) already gave an `8`-AND upper bound implementation.
- **Forward S-box sanity control:** `primate_7AND_ctl.json` (`7 AND, 43 XOR, 10 NOT`) verifies the forward PRIMATEs S-box at `7` ANDs, alongside a Keccak-$\chi$ `K=5` feasibility sanity check in the span-BFS engine.

## Paper & Verification
- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Standalone zero-shared-code verifier (`< 40s`):
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
Verifies `SHA256SUMS`, exhaustively checks all 32 inputs for `primateinv_8AND.json`, `primateinv_8AND_paar.json`, and `primate_7AND_ctl.json`, runs the embedded C++17 `K=7` linear-span BFS lower-bound proof (`66,341` spans, `INFEASIBLE`), and rejects `10/10` planted negative controls (including Keccak-$\chi$ `K=5` feasibility sanity and `K=6` sub-SOTA rejection).
