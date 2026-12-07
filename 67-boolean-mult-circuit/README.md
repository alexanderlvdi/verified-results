# Smaller Exact Boolean Circuits for $n$-Bit Multiplication ($`\mathrm{MULT}_3`$–$`\mathrm{MULT}_8`$) over $`B_2`$

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

We construct explicit combinational Boolean circuits over the full 2-input binary basis $`B_2`$ (exclusively non-degenerate binary gates, truth tables $`\mathrm{tt} \notin \{0, 3, 5, 10, 12, 15\}`$) computing exact $n \times n \to 2n$-bit unsigned integer multiplication ($`\mathrm{MULT}_n`$) for all $`n \in \{3, 4, 5, 6, 7, 8\}`$. Starting from Sergeev's Dadda / MDFA multipliers (`arXiv:1602.02362v1` Table 1 $L(m)$, confirmed as the current small-$n$ bar by Goncharov–Kulikov–Levtsov STACS 2026 `arXiv:2509.13966v2` and Averkov et al. `arXiv:2412.14933v1`), SAT-based Kojevnikov–Kulikov–Yaroslavtsev local window, reconvergence-driven cut/closure, and Boolean-relation observability don't-care (ODC) resynthesis (`Cadical195`, up to 18-gate / 10-input windows) strictly reduces the gate count for every $`n \in \{3, \dots, 8\}`$:

| Problem | Inputs / Outputs | Published SOTA (`arXiv:1602.02362v1` Table 1 $L(n)$) | **Ours ($`B_2`$ gates)** | Reduction | Certificate |
|---|---:|---:|---:|---:|---|
| $`\mathrm{MULT}_3`$ | `6 -> 6` (`64` states) | `30` | **26** | **`-4`** (`-13.3%`) | [mult3_B2.json](certs/mult3_B2.json) |
| $`\mathrm{MULT}_4`$ | `8 -> 8` (`256` states) | `61` | **55** | **`-6`** (`-9.8%`) | [mult4_B2.json](certs/mult4_B2.json) |
| $`\mathrm{MULT}_5`$ | `10 -> 10` (`1,024` states) | `105` | **102** | **`-3`** (`-2.9%`) | [mult5_B2.json](certs/mult5_B2.json) |
| $`\mathrm{MULT}_6`$ | `12 -> 12` (`4,096` states) | `158` | **155** | **`-3`** (`-1.9%`) | [mult6_B2.json](certs/mult6_B2.json) |
| $`\mathrm{MULT}_7`$ | `14 -> 14` (`16,384` states) | `224` | **221** | **`-3`** (`-1.3%`) | [mult7_B2.json](certs/mult7_B2.json) |
| $`\mathrm{MULT}_8`$ | `16 -> 16` (`65,536` states) | `299` | **297** | **`-2`** (`-0.7%`) | [mult8_B2.json](certs/mult8_B2.json) |

### Scope & Basis Notes
- **Basis convention:** Circuits use the full 2-input binary basis $`B_2`$, including `AND-NOT` / implication truth tables $`\mathrm{tt} \in \{2, 4, 11, 13\}`$ alongside `{AND, OR, XOR, NAND, NOR, XNOR, XNOR-like}`. Sergeev's `{AND, OR, XOR, NAND, NOR, XNOR}` with inverted inputs is a subset of $`B_2`$; over a basis forbidding $`\mathrm{tt} \in \{2, 4, 11, 13\}`$ without free inverters, gate counts differ. Zero degenerate constant or unary gates ($`\mathrm{tt} \in \{0, 3, 5, 10, 12, 15\}`$) appear in any circuit.
- **SOTA provenance:** Beats Sergeev `arXiv:1602.02362v1` Table 1 (`L(3..8) = 30, 61, 105, 158, 224, 299`); Goncharov–Kulikov–Levtsov (`arXiv:2509.13966v2` Table 2) covers $n \ge 40$ using the same MDFA formula. Unpublished software outputs or Knuth *TAOCP* 7.1.2 cannot be exhaustively enumerated.

## Verification

Run the standalone pure-Python verifier (zero external dependencies):

```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` verifies `SHA256SUMS`, validates strict DAG topological ordering and non-degenerate $`B_2`$ gate truth tables, exhaustively simulates every circuit over all $`2^{2n}`$ inputs ($64 \dots 65{,}536$) against exact integer multiplication $A \cdot B$, confirms strict gate-count beats over Sergeev's Table 1, and rejects `54/54` planted negative controls (`9` per certificate: corrupted gate, off-by-one claimed size, swapped outputs, wrong $n$, baseline tie, malformed JSON, non-topological wire, wrong basis label, and degenerate unary gate).
