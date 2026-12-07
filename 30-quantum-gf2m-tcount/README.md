# 30 — Record Ancilla-Free Clifford+T Counts and Executable Circuits for $\mathrm{GF}(2^m)$ Multipliers

> **Update:** Records below have since been superseded for $`\mathrm{GF}(2^8)`$ (**`T = 107`** in [`51-quantum-gf28-t107`](../51-quantum-gf28-t107/)), $`\mathrm{GF}(2^{10})`$ (**`T = 143`** in [`55-quantum-gf210-t143`](../55-quantum-gf210-t143/)), $`\mathrm{GF}(2^{12})`$ (**`T = 189`** in [`62-quantum-gf212-t189`](../62-quantum-gf212-t189/)), and $`\mathrm{GF}(2^{11}, 2^{13}, 2^{16}, 2^{32}, 2^{64})`$ (**`T = 181, 219, 267, 571, 1396`**, plus $`\mathrm{GF}(2^{128}) = 3102`$ and $`\mathrm{GF}(2^{163}) = 4108`$) in [`64-quantum-gf216-gf232-t267-t571`](../64-quantum-gf216-gf232-t267-t571/) (keep `30` intact for all nine benchmark polynomials and executable circuits).

## Results

We establish new strict upper bounds on the ancilla-free ($3m$-qubit) Clifford+T $T$-count of finite-field multiplication $|a,b,c\rangle \mapsto |a,b,c \oplus (ab \bmod p)\rangle$ across nine benchmark fields, beating the best published results in [arXiv:2603.29894v2](https://arxiv.org/abs/2603.29894) (Table 1), [arXiv:2602.15285v2](https://arxiv.org/abs/2602.15285), [arXiv:2407.08695v2](https://arxiv.org/abs/2407.08695), and [arXiv:2612.03497v1](https://arxiv.org/abs/2612.03497).

| Field | Benchmark Polynomial | Published Best $T$ | New $T$ | Margin | Explicit Circuit |
|---|---|---|---|---|---|
| $\mathrm{GF}(2^8)$ | $x^8+x^4+x^3+x^2+1$ | 123 | **113** | $-10$ | `circuits/gf2_8_T113.qasm` |
| $\mathrm{GF}(2^{11})$ | $x^{11}+x^2+1$ | 215 | **183** | $-32$ | `circuits/gf2_11_T183.qasm` |
| $\mathrm{GF}(2^{12})$ | $x^{12}+x^6+x^4+x+1$ | 243 | **195** | $-48$ | `circuits/gf2_12_T195.qasm` |
| $\mathrm{GF}(2^{13})$ | $x^{13}+x^4+x^3+x+1$ | 293 | **221** | $-72$ | `circuits/gf2_13_T221.qasm` |
| $\mathrm{GF}(2^{14})$ | $x^{14}+x^8+x^6+x+1$ | 319 | **239** | $-80$ | `circuits/gf2_14_T239.qasm` |
| $\mathrm{GF}(2^{15})$ | $x^{15}+x+1$ | 363 | **253** | $-110$ | `circuits/gf2_15_T253.qasm` |
| $\mathrm{GF}(2^{16})$ | $x^{16}+x^{12}+x^3+x+1$ | 383 | **273** | $-110$ | `circuits/gf2_16_T273.qasm` |
| $\mathrm{GF}(2^{32})$ | $x^{32}+x^{28}+x^3+x^2+1$ | 1,177 | **585** | $-592$ | phase-poly $`\mathbb{Z}_8`$ verified |
| $\mathrm{GF}(2^{64})$ | $x^{64}+x^4+x^3+x+1$ | 3,729 | **1,454** | $-2,275$ | phase-poly $`\mathbb{Z}_8`$ verified |

Additionally, `certs/ring_x2_opt15.txt` certifies the exact optimal minimum $T$-count **$15$** for multiplication in the local ring $`\mathbb{F}_2[x]/(x^2)`$ (strictly below $\mathrm{GF}(4)$ at $17$), proven exhaustively over all $2^{21}$ elements of the corresponding $\mathrm{RM}(2,6)$ coset.

## Methods & Circuit Synthesis

1. **Toom–Cook Subfield Towers:** Pulling back $`\mathbb{F}_{2^k}`$ decompositions through evaluation and interpolation at $2d-1$ points of $`\mathbb{F}_{2^k} \cup \{\infty\}`$ yields $`T(\mathbb{F}_{2^{kd}}) \le (2d-1) T(\mathbb{F}_{2^k})`$ whenever $2^k+1 \ge 2d-1$, giving $117$ (walked to $113$) at $m=8$, $195$ at $m=12$, $273$ at $m=16$, and $585$ at $m=32$ from $`T(\mathbb{F}_{16}) = 39`$.
2. **Mixed-CRT over Rings & Quadratic Places:** Decomposing polynomial multiplication via pairwise coprime moduli including local rings $`\mathbb{F}_2[x]/(x^2)`$ ($15$), $`\mathbb{F}_2[x]/(x^3)`$ ($25$), $\infty^k$, and quadratic places $`\mathbb{F}_{256}/\mathbb{F}_{16}`$ ($113$) yields $183$ ($m=11$), $221$ ($m=13$), $239$ ($m=14$), $253$ ($m=15$), and $1{,}454$ ($m=64$, $17\cdot 39 + 7\cdot 113$).
3. **Executable Clifford+T Lift:** Every phase-polynomial matrix is synthesized into `{h, cx, t, s, sdg, z, cz}` OpenQASM 2.0 circuits (`circuits/*.qasm`, zero ancillas, zero $T^\dagger$) with exact $`\mathbb{Z}_8`$ diagonal $S/S^\dagger/Z/\mathrm{CZ}$ corrections so that $U|a,b,c\rangle = |a,b,c \oplus (ab \bmod p)\rangle$ with zero phase error.

## Verification

```bash
python3 verify.py
```

`verify.py` uses **Python 3 standard library only** and completes in **~1.3 seconds**:
- Checks Rabin irreducibility of all 9 benchmark polynomials.
- Checks exact full symmetric $`\mathbb{F}_2`$ signature tensors and $`\mathbb{Z}_8`$ Clifford-remainder evaluation (300 random inputs each) for all 9 certificates (`WIN_gf2_8.txt` through `WIN_gf2_64.txt`).
- Parses all 7 OpenQASM 2.0 circuits (`circuits/gf2_{8..16}_T*.qasm`), verifies symbolic CNOT frame uncomputation and $`\mathbb{Z}_8`$ gate extraction, and executes bit-sliced gate-by-gate quantum simulation over all $2^m$ Walsh branches on random $|a,b,c\rangle$ states.
- Exhaustively verifies $`\mathbb{F}_2[x]/(x^2) = 15`$ optimality across $2^{21}$ $\mathrm{RM}(2,6)$ coset elements and verifies all 5 base component certificates.
- Confirms rejection of **13 planted negative controls** (bitflips, dropped/duplicated rows, wrong/reducible polynomials, swapped/bit-reversed registers, tie-threshold check, and corrupted OpenQASM gates).

## Files

- `paper.tex`, `paper.pdf`: 4–5 page paper (`Alexander LaVerdi`).
- `verify.py`, `verify_transcript.txt`: standalone pure-Python verifier and output log.
- `certs/`: parity-matrix certificates (`WIN_gf2_*.txt`, `ring_x2_opt15.txt`, `base_*.txt`).
- `circuits/`: explicit OpenQASM 2.0 Clifford+T circuits (`gf2_{8,11,12,13,14,15,16}_T*.qasm`).
- `VARTODD_ISSUE_DRAFT.md`: draft issue/PR note for `DanilkaFish/VarTodd`.
- `SHA256SUMS`: file checksums.

*Prepared with AI assistance and independently verified.*
