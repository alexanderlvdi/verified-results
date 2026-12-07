# Ancilla-Free Clifford+T Multipliers for NIST Binary Curves `GF(2^409)` & `GF(2^571)`

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

Exact ancilla-free ($3m$-qubit, `0` ancilla, `0` measurement) unitary Clifford+T OpenQASM 2.0 multipliers mapping $|a, b, c\rangle \mapsto |a, b, c \oplus (ab \bmod p)\rangle$ with `+1` global phase for NIST B-409 (`1,227` qubits) and NIST B-571 (`1,713` qubits).

## Summary & Comparison Against Published SOTA

| Field | NIST Polynomial | Published Best SOTA | Our Result | Margin | Files |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **$\mathrm{GF}(2^{409})$ (NIST B-409)** | $x^{409}+x^{87}+1$ | **17,101** Toffoli on $x^{409}+x^{87}+1$ (`>= 68,404` T at 4T/Tof, `119,707` T at 7T/CCX; **15,093** Toffoli = `>= 60,372` T on custom $x^{409}+x^{203}+x^{202}+x^{201}+x^{200}+x^{199}+1$, Yosri–Gavinsky–Maslov [`arXiv:2511.20618v3`](https://arxiv.org/abs/2511.20618) Table 1) | **`T = 11,649`** (`1,227` qubits, `3,601,022` CX, `375,713` CZ, `627` S/Sdg, `301` Z, `818` H) | **-80.7%** vs `60,372` T (**-83.0%** vs `68,404` T on NIST B-409; fewer T-gates than SOTA Toffoli count!) | [WIN_gf2_409.txt.gz](certs/WIN_gf2_409.txt.gz), [WIN_gf2_409.qasm.xz](circuits/WIN_gf2_409.qasm.xz) |
| **$\mathrm{GF}(2^{571})$ (NIST B-571)** | $x^{571}+x^{10}+x^5+x^2+1$ | **26,208** Toffoli (`>= 104,832` T at 4T/Tof, `183,456` T at 7T/CCX, Yosri–Gavinsky–Maslov [`arXiv:2511.20618v3`](https://arxiv.org/abs/2511.20618) Table 1; **31,171** Toffoli in Jang et al. [ePrint 2025/017](https://eprint.iacr.org/2025/017)) | **`T = 16,617`** (`1,713` qubits, `7,362,318` CX, `733,143` CZ, `831` S/Sdg, `443` Z, `1,142` H) | **-84.1%** vs `104,832` T (**-90.9%** vs `183,456` T; fewer T-gates than SOTA Toffoli count!) | [WIN_gf2_571.txt.gz](certs/WIN_gf2_571.txt.gz), [part00](circuits/WIN_gf2_571.qasm.xz.part00), [part01](circuits/WIN_gf2_571.qasm.xz.part01) |

*(Note: `circuits/WIN_gf2_571.qasm.xz` (`5.6 MB`) is split cleanly into two `< 3.5 MB` parts `part00` and `part01` for repository size compliance; `cat circuits/WIN_gf2_571.qasm.xz.part* > WIN_gf2_571.qasm.xz` reconstructs the single `.qasm.xz` archive.)*

## Method
Mixed-$`\mathbb{F}_2[x]`$-CRT + $\infty$-place reduction using our exact TODD-optimized small-field/local-ring multipliers (`r_2=7`, `r_4=15`, `ring_x3=25`, `ring_x4=37`, `ring_x5=51`, `r_7=17`, `ring_gf4sq=35`, `GF(2^3..2^{12})` = `29..195` including `GF(2^6)=71`, `GF(2^7)=103`, `GF(2^8)=113`, `GF(2^9)=141`, `GF(2^{10})=153`, `GF(2^{11})=183`, `GF(2^{12})=195`) followed by `0/1` global parity cancellation and nearest-neighbor pivot OpenQASM 2.0 Clifford+T synthesis (`{h, cx, cz, s, sdg, z, t}`).

## Verification
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
`verify.py` verifies `SHA256SUMS`, Rabin irreducibility, full $n^3$ exact bilinear multiplication tensors via a standalone C Four-Russians verifier, exact $`\mathbb{Z}_8`$ Clifford remainders across 200 random inputs, exact OpenQASM 2.0 `{h, cx, cz, s, sdg, z, t}` frame restoration & $`\mathbb{Z}_8`$ polynomial equivalence, and rejects 8 planted negative controls (`NC1`–`NC8`).
