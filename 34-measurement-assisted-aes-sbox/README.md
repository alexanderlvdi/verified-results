# Measurement-Assisted Quantum AES S-Box Records (`26q/128T` & `30q/131T`)

Exact OpenQASM 2.0 Clifford+T + projective X-measurement circuits implementing the out-of-place FIPS-197 AES S-box $`|x, y, 0^{\mathrm{anc}}\rangle \mapsto |x, y \oplus S(x), 0^{\mathrm{anc}}\rangle`$ with `+1` global phase and `0` ancilla leakage.

## Summary & Comparison Against 2020–2026 SOTA

| Design | Qubits | T-count | T-depth | Measurements | Type / Notes |
| :--- | ---: | ---: | ---: | ---: | :--- |
| Jaques et al. (EUROCRYPT 2020, ePrint 2019/1146, `BoyarPeralta11.SBox`) | 137 | 136 | 6 | 34 | Measurement-assisted out-of-place (34 Boyar–Peralta ANDs) |
| Jaques et al. (EUROCRYPT 2020, ePrint 2019/1146, `LPS19.SBox`) | 41 | 164 | 35 | 41 | Low-width measurement-assisted out-of-place |
| Huang & Sun (ASIACRYPT 2022, ePrint 2022/620) | >=137 | >=136 | 3–4+ | >=34 | Low T-depth / Toffoli-based out-of-place |
| Liu et al. (ASIACRYPT 2023, ePrint 2023/1417) | 76–90 | >=136 | 1–4+ | >=34 | `m-XOR` ancilla reuse (60–74 ancillas, 34 ANDs) |
| Chen et al. (`arXiv:2503.06097v2`, QIP 2026) Table IX $`c_2^1`$ | 45 | 192 | 16 | QAND | Measurement-assisted QAND |
| Karagiannis (`arXiv:2611.41529v1`, Nov 2026) Table 4 & Sec. 8 | 123 | 128 | — | 0 | Forward-only 32-AND Boyar–Peralta embedding (`8+115` uncleaned ancillas, no ancilla uncomputation) |
| **`aes_sbox_26q_meas_T128.qasm` (Ours)** | **26** | **128** | 119 | 36 | Achieves `128 T` on **26 qubits** (**-97 qubits / -78.9%** vs `2611.41529v1`, **-111 qubits & -8 T** vs Jaques `BoyarPeralta11`) *with full measurement-based ancilla cleaning and 0 ancilla leakage* |
| **`aes_sbox_30q_meas_T131.qasm` (Ours)** | **30** | **131** | 106 | **14** | **-58.8% fewer measurements** vs Jaques `BoyarPeralta11` (34) and **-65.9%** vs `LPS19.SBox` (41), with `T=131 < 136` on 30 qubits |

Note on full AES-128: `verify.py` verifies the standalone S-box OpenQASM 2.0 circuits and checks the derived FIPS-197 forward S-box call count (`200` forward S-boxes on FIPS-197 App. B / C.1 -> `25,600` forward T / `7,200` forward measurements on `1,546` sequential qubits for `26q/128T`, or `26,200` T / `2,800` measurements on `1,550` qubits for `30q/131T`); no assembled full-cipher AES-128 OpenQASM file is claimed here. These measurement-assisted designs are also distinct from our 0-measurement purely unitary `30q T=187` and `25q T=193` circuits in `31-quantum-aes-and-nist-crypto/`.

## Paper & Verification

- Writeup: [paper.tex](paper.tex), [paper.pdf](paper.pdf)
- Standalone zero-shared-code verifier (`< 30s`):
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```

- `aes_sbox_30q_meas_T131.qasm`: exact exhaustive branching over all `4,325,376` projective X-measurement trajectories across all 256 `x` inputs + nonzero `y` masks (`0xA5`, `0xFF`).
- `aes_sbox_26q_meas_T128.qasm`: exact inductive $`2^{36}`$-branch proof across all 36 localized measurement-feedforward blocks (`768` `(x, y)` pairs, proving `c[k]=0` and `c[k]=1` post-feedforward states are identical pure states) + `13,952`-trajectory cross-check.
- 8 planted negative controls (`NC1`–`NC8`) all rejected.
