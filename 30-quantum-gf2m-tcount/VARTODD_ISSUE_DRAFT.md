# Draft GitHub Issue / Contribution for `DanilkaFish/VarTodd`

**Suggested Title:**
`New GF(2^m) T-count upper bounds (113 for GF(2^8) through 1454 for GF(2^64)) + indexing bug note in gf2_decomposition.py`

---

**Body (ready to copy-paste):**

Hi! Thanks for open-sourcing `VarTodd` and the `GF(2^m)` benchmark suite from arXiv:2603.29894v2.

We would like to share two items: (1) new ancilla-free ($3m$-qubit) phase-polynomial $T$-count upper bounds and explicit OpenQASM 2.0 Clifford+T circuits for nine `GF(2^m)` multipliers from `Table 1`, and (2) a small bug report on `scripts/gf_vandaele_wo_anc_generation/gf2_decomposition.py`.

### 1. New `GF(2^m)` T-count upper bounds (exact standard-basis multiplication)

Using subfield Toom--Cook evaluation/interpolation pullbacks, mixed-CRT decompositions over $\mathbb{F}_2[x]$ (including the optimal $15$-T local ring $\mathbb{F}_2[x]/(x^2)$) and $\mathbb{F}_{2^k}[t]$ quadratic places, followed by signature-preserving TODD nullspace walks, we obtain the following verified $3m$-qubit $T$-counts (matching the standard polynomial multiplication tensor and `gf_mult_Khoruzhii_best`):

| Field | Benchmark Polynomial | Table 1 Best (`arXiv:2603.29894v2`) | New $T$-count | Gain |
|---|---|---|---|---|
| `GF(2^8)`  | `x^8 + x^4 + x^3 + x^2 + 1` | 123 | **113** | -10 |
| `GF(2^11)` | `x^11 + x^2 + 1`            | 215 | **183** | -32 |
| `GF(2^12)` | `x^12 + x^6 + x^4 + x + 1`  | 243 | **195** | -48 |
| `GF(2^13)` | `x^13 + x^4 + x^3 + x + 1`  | 293 | **221** | -72 |
| `GF(2^14)` | `x^14 + x^8 + x^6 + x + 1`  | 319 | **239** | -80 |
| `GF(2^15)` | `x^15 + x + 1`              | 363 | **253** | -110 |
| `GF(2^16)` | `x^16 + x^12 + x^3 + x + 1` | 383 | **273** | -110 |
| `GF(2^32)` | `x^32 + x^28 + x^3 + x^2 + 1` | 1,177 | **585** | -592 |
| `GF(2^64)` | `x^64 + x^4 + x^3 + x + 1`  | 3,729 | **1,454** | -2,275 |

Full parity-matrix certificates, executable OpenQASM 2.0 Clifford+T circuits (through `GF(2^16)`), and a standalone zero-dependency Python verifier are available in `alexanderlvdi/verified-results` (`30-quantum-gf2m-tcount/`). Happy to open a PR adding these parity matrices if helpful for future benchmarks!

### 2. Bug note in `scripts/gf_vandaele_wo_anc_generation/gf2_decomposition.py`

While cross-checking basis conventions between `data/init_npy/gf_mult_Vandaele_wo_ancilla/*.npy`, `gf_mult_Vandaele_standart_wo_ancilla/*.npy`, and `gf_mult_Khoruzhii_best/*.npy`:
- `gf_mult_Khoruzhii_best/gf2^m.npy` and `gf_mult_Vandaele_standart_wo_ancilla/gf2^m_mult.qc.matrix.npy` both define valid invertible field multiplication tensors (for every nonzero $a$, the induced map $b \mapsto a \cdot b$ has full $\mathbb{F}_2$-rank $m$).
- However, `gf2_decomposition.py` (used for `gf_mult_Vandaele_wo_ancilla/*.npy`) builds `Q[0] = [poly_coeffs[n-j] % 2 for j in range(n)]` (and similarly in the loop `poly_coeffs[n-j]`), which reads `poly_coeffs[n]` ($=1$) and skips `poly_coeffs[0]` completely. As a result, the generated tensors in `gf_mult_Vandaele_wo_ancilla` have zero divisors / rank-deficient slices (e.g., $\mathbb{F}_2$-ranks $2$--$5$ for `gf2^5_520.npy`, $5$--$8$ for `gf2^8_84320.npy`, $30$--$32$ on basis vectors for `gf2^32_3228320.npy`, and $63$--$64$ for `gf2^64_644310.npy`), and `test_gf2.py` validates against the same `build_q_matrix`.

Sharing in case you'd like to patch `build_q_matrix` or regenerate the `V` branch matrices for future evaluations.
