# Quantum Cryptography T-Count Records (`GF(2^128)`, `GF(2^163)`, AES S-box)

Standalone verified deliverables in `31-quantum-aes-and-nist-crypto/`:

## Summary Table

| Target | Specification | Best Published SOTA | Our Result | Margin | Files |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`GF(2^128)` Multiplier** | AES-GCM GHASH ($x^{128}+x^7+x^2+x+1$), 384 qubits, ancilla-free unitary Clifford+T (`0` measurements) | **11,545** phase-poly T ([arXiv:2407.08695v2](https://arxiv.org/abs/2407.08695) Section 4.2, Table 3, `Ref. [61] & FastTODD`); **672** Toffoli (`= 4,704` unitary 7T/CCX, [arXiv:2602.15285v2](https://arxiv.org/abs/2602.15285) Table 3) | **`T = 3,223`** (`349,951` total gates: `309,444` CX, `36,739` CZ, `256` H, `197` S/Sdg, `92` Z) | **-8,322 T (-72.1%)** vs `11,545`; **-1,481 T (-31.5%)** vs `4,704` | [WIN_gf2_128.txt](WIN_gf2_128.txt), [circuits/WIN_gf2_128.qasm.gz](circuits/WIN_gf2_128.qasm.gz) |
| **`GF(2^163)` Multiplier** | NIST B-163 ($x^{163}+x^7+x^6+x^3+1$), 489 qubits, ancilla-free unitary Clifford+T (`0` measurements) | **3,605** ancilla-free Toffoli (`>= 14,420` T at 4T/Tof, `25,235` T at 7T/CCX, [arXiv:2511.20618v3](https://arxiv.org/abs/2511.20618) Section IX, Table 1) | **`T = 4,252`** (`582,786` total gates: `518,316` CX, `59,531` CZ, `326` H, `244` S/Sdg, `117` Z) | **-10,168 T (-70.5%)** vs `14,420`; **-20,983 T (-83.2%)** vs `25,235` | [WIN_gf2_163.txt](WIN_gf2_163.txt), [circuits/WIN_gf2_163.qasm.gz](circuits/WIN_gf2_163.qasm.gz) |
| **AES S-box (Unitary, 30q)** | FIPS-197 $\mathrm{GF}(2^8)$ inv + affine (`0x11B`), $\|x, y, 0^{14}\rangle \mapsto \|x, y \oplus S(x), 0^{14}\rangle$, **0-measurement unitary** | **256** T (unitary 32 Boyar-Peralta ANDs via 4T+4T Margolus compute/uncompute); **364** T (`20q` `52` Toffoli at 7T/CCX, [arXiv:2602.15285v2](https://arxiv.org/abs/2602.15285) Table 4) | **`T = 187`** (`131` T + `56` Tdg, `3,319` total gates) | **-69 T (-27.0%)** vs `256`; **-177 T (-48.6%)** vs `364` | [circuits/aes_sbox_30q_T187_opt.qasm](circuits/aes_sbox_30q_T187_opt.qasm) |
| **AES S-box (Unitary, 25q)** | Compact 25-qubit FIPS-197 **0-measurement unitary** S-box, $\|x, y, 0^9\rangle \mapsto \|x, y \oplus S(x), 0^9\rangle$ | **256** T (unitary Boyar-Peralta); **364** T (`arXiv:2602.15285v2` Table 4) | **`T = 193`** (`134` T + `59` Tdg, `2,711` total gates) | **-63 T (-24.6%)** vs `256`; **-171 T (-47.0%)** vs `364` | [circuits/aes_sbox_25q_T193_opt.qasm](circuits/aes_sbox_25q_T193_opt.qasm) |

## Unitary vs. Measurement-Assisted AES S-box Distinction

- **0-measurement purely unitary circuits (this work):** `aes_sbox_30q_T187_opt.qasm` (**187 T**, `30` qubits) and `aes_sbox_25q_T193_opt.qasm` (**193 T**, `25` qubits) strictly use `{h, cx, cz, s, sdg, z, x, t, tdg}` with zero mid-circuit measurements, reset, or classical feed-forward, reversibly mapping $|x, y, 0^{\text{anc}}\rangle \mapsto |x, y \oplus S(x), 0^{\text{anc}}\rangle$.
- **Comparison to unitary & measurement-assisted SOTA:** Our `30q` circuit (`187` T) beats unitary 32-AND Boyar-Peralta (`256` T), `arXiv:2602.15285v2` Table 4 (`20q`, `52` Toffolis = `364` T at 7T/CCX), and even `arXiv:2503.06097v2` Table IX (`c_2^1`, `45q`, `192` T measurement-assisted `QAND`). By contrast, non-unitary measurement-assisted out-of-place designs that replace uncomputation ANDs with mid-circuit X-basis measurement + classical CZ feed-forward achieve lower T-counts at higher qubit cost (e.g., Jaques et al. EUROCRYPT 2020 achieves `136` T using `34` mid-circuit measurements on `137` qubits).

## Paper & Verification

- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Standalone zero-shared-code verifier (`< 60s`): `python3 verify.py`
- Integrity manifest: `sha256sum -c SHA256SUMS --quiet`
