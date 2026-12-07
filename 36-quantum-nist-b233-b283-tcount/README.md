# Ancilla-Free Clifford+T Multipliers for NIST Binary Curves `GF(2^233)` & `GF(2^283)`

Exact ancilla-free ($`3m`$-qubit, `0` ancilla, `0` measurement) unitary Clifford+T OpenQASM 2.0 multipliers mapping $`|a, b, c\rangle \mapsto |a, b, c \oplus (ab \bmod p)\rangle`$ with `+1` global phase for NIST B-233 and NIST B-283.

## Summary & Comparison Against Published SOTA

| Field | NIST Polynomial | Published Best SOTA | Our Result | Margin | Files |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **$`\mathrm{GF}(2^{233})`$ (NIST B-233)** | $`x^{233}+x^{74}+1`$ | **6,323** Toffoli (`>= 25,292` T at 4T/Tof, `44,261` T at 7T/CCX, Jang et al. ePrint 2025/017; `6,204` Toffoli = `>= 24,816` T on $`x^{233}+x^{10}+x^5+x+1`$, Yosri–Gavinsky–Maslov [`arXiv:2511.20618v3`](https://arxiv.org/abs/2511.20618) Table 1) | **`T = 6,342`** (`699` qubits, `1,031,826` CX, `122,036` CZ, `367` S/Sdg, `161` Z, `466` H) | **-74.9%** vs `25,292` T; **-85.7%** vs `44,261` T | [WIN_gf2_233.txt.gz](certs/WIN_gf2_233.txt.gz), [WIN_gf2_233.qasm.gz](circuits/WIN_gf2_233.qasm.gz) |
| **$`\mathrm{GF}(2^{283})`$ (NIST B-283)** | $`x^{283}+x^{12}+x^7+x^5+1`$ | **8,712** Toffoli (`>= 34,848` T at 4T/Tof, `60,984` T at 7T/CCX, Yosri–Gavinsky–Maslov [`arXiv:2511.20618v3`](https://arxiv.org/abs/2511.20618) Table 1; `10,273` Toffoli in Jang et al. ePrint 2025/017) | **`T = 7,956`** (`849` qubits, `1,575,014` CX, `180,110` CZ, `412` S/Sdg, `207` Z, `566` H) | **-77.2%** vs `34,848` T; **-87.0%** vs `60,984` T *(fewer T-gates than SOTA Toffoli count)* | [WIN_gf2_283.txt.gz](certs/WIN_gf2_283.txt.gz), [WIN_gf2_283.qasm.gz](circuits/WIN_gf2_283.qasm.gz) |

## Clifford Gate Tradeoff

As with global phase-polynomial / TODD Clifford+T synthesis in general, reducing $T$-count trades off against two-qubit Clifford count: our ancilla-free circuits use `1,031,826` CX + `122,036` CZ on NIST B-233 (`699` qubits) and `1,575,014` CX + `180,110` CZ on NIST B-283 (`849` qubits), compared to `~130k` and `~200k` CNOTs in the Toffoli-based constructions of Yosri–Gavinsky–Maslov (`arXiv:2511.20618v3` Table 1). In fault-tolerant surface-code compilation where Clifford gates are cheaper than magic-state distillation, the `-74.9%` to `-87.0%` non-Clifford $T$-count reduction dominates.

## Paper & Verification

- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Standalone zero-shared-code verifier (`< 100s`):
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` verifies `SHA256SUMS`, Rabin irreducibility, full $`\binom{3m}{3}`$ cubic tensors, exact $`\mathbb{Z}_8`$ Clifford remainders across 200 random inputs, exact OpenQASM 2.0 `{h, cx, cz, s, sdg, z, t}` frame restoration & $`\mathbb{Z}_8`$ polynomial equivalence, and rejects 8 planted negative controls (`NC1`–`NC8`).
