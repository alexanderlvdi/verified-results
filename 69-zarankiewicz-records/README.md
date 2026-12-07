# Zarankiewicz Lower-Bound Records: $`z(23,23;3,4) \ge 265`$, $`z(n,n;3,4)`$ ($`24 \le n \le 32`$), and Seven $`z(m,n;3,3)`$ Cells

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

We construct `17` explicit $`K_{s,t}`$-free binary matrices establishing new Zarankiewicz lower bounds (following the OEIS `A006615` / Fan Ye row-by-column convention, where $`z(m, n; s, t)`$ is the maximum number of `1`s in an $`m \times n`$ binary matrix with no $`s \times t`$ all-ones submatrix):

1. **Strict `z(23, 23; 3, 4)` record (`+12`):** **`z(23, 23; 3, 4) >= 265`** (OEIS `A006615` $`a(23) \ge 266`$), strictly beating Fan Ye's Nov 30, 2026 record of `253` (Zenodo `10.5281/zenodo.24671075`).
2. **Seven strict rectangular `z(m, n; 3, 3)` records:** strictly beating `iscottyd/zarankiewicz` `MASTER_TABLE_R23.csv` (Dec 6, 2026) across all seven cells (`13×25..14×28`):
   - $`z(13, 25; 3, 3) \ge 150`$ (`+2` vs `148`), $`z(13, 26; 3, 3) \ge 156`$ (`+4` vs `152`), $`z(13, 27; 3, 3) \ge 159`$ (`+3` vs `156`), $`z(13, 28; 3, 3) \ge 162`$ (`+2` vs `160`), $`z(14, 26; 3, 3) \ge 162`$ (`+3` vs `159`), $`z(14, 27; 3, 3) \ge 166`$ (`+2` vs `164`), $`z(14, 28; 3, 3) \ge 170`$ (`+1` vs `169`).
3. **First explicit open-cell witnesses for `z(n, n; 3, 4)`, $`n = 24 \dots 32`$:** `288` (`n=24`), `294` (`25`), `316` (`26`), `339` (`27`), `364` (`28`), `370` (`29`), `390` (`30`), `403` (`31`), `416` (`32`), via diagonal $`\mathbb{Z}_{12}`$, $`\mathbb{Z}_{13} \rtimes \mathbb{Z}_3`$, circulant, and CP-SAT + penalty-SA constructions.

## Verification

Run the standalone pure-Python verifier:

```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` validates `SHA256SUMS`, checks exact dimensions and `1`-counts for all `17` matrices, exhaustively verifies $`K_{s,t}`$-freeness from **both** the row side and the column side, checks strict improvement over live baselines, and rejects `6/6` planted negative controls.
