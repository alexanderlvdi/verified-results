# Strict T-Count Records on the AlphaTensor-Quantum 60-Circuit Suite & $`\mathrm{GF}(2^{10})`$

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Subsequent $`\mathrm{GF}(2^{10})`$ Record:** See [`55-quantum-gf210-t143`](../55-quantum-gf210-t143/) for our **`T = 143`** full-multiplier record (`0x409`, $-10\,T$ below `153` and $-14\,T$ below SOTA `157`, exhaustively verified across all $2^{30}$ basis states; keep `44` intact for all three executable ATQ OpenQASM 2.0 circuits).

We establish three strict new upper bounds on the canonical `AlphaTensor-Quantum` 60-circuit `no_gadgets` phase-polynomial suite (`arXiv:2402.14396`, `google-deepmind/alphatensor_quantum`: `benchmarks_no_gadgets.npz` (48), `multiplication_finite_fields_no_gadgets.npz` (9), `unary_iteration_no_gadgets.npz` (3)), strictly beating all published 2024–2026 post-optimization baselines (`AlphaTensor-Quantum`, `FastTODD`/`TOHPE` in `arXiv:2407.08695v2`, `arXiv:2612.03497v1`, `arXiv:2602.15285v2`, and `arXiv:2603.29894v2` `VarTODD + GigaEvo`) with explicit executable OpenQASM 2.0 Clifford+T circuits (`{cx, cz, s, sdg, z, t}`, zero ancillas, zero $T^\dagger$, exact `+1` global phase).

## Summary of New Strict SOTA Records

| Benchmark Circuit | Qubits ($m$) | Active Rank | `ATQ` (`arXiv:2402.14396`) | `TOHPE` (`2612.03497`) | `FastTODD` (`2612.03497`) | `arXiv:2612.03497v1` | `VarTODD+GigaEvo` (`arXiv:2603.29894v2`) | **New $T$** | Margin vs Best Pub. | OpenQASM 2.0 Circuit (`total gates`) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- | :--- |
| `gf_2pow10_mult_comp1` ($\mathrm{GF}(2^{10})$) | 30 | 30 | 196 | 195 | 193 | 194 | 157 (Table 1, K col.) | **153** | **$-4$ vs 157** ($-40$ vs FastTODD, $-43$ vs ATQ) | `circuits/gf_2pow10_mult_comp1_T153.qasm` (`1,657`) |
| `hamming_15_high_block8` | 58 | 48 | 100 | 100 | 100 | 97 | — (full circuit Table 2) | **95** | **$-2$ vs 97** ($-5$ vs ATQ/FastTODD/TOHPE) | `circuits/hamming_15_high_block8_T95.qasm` (`2,146`) |
| `qcla_mod_7_block2` | 59 | 54 | 104 | 104 | 104 | 102 | — (full circuit Table 2) | **100** | **$-2$ vs 102** ($-4$ vs ATQ/FastTODD/TOHPE) | `circuits/qcla_mod_7_block2_T100.qasm` (`2,333`) |

### Coverage Across All 60 `AlphaTensor-Quantum` (`no_gadgets`) Circuits
- **3 strict improvements over prior SOTA** reported and packaged here (`gf_2pow10_mult_comp1 = 153`, `hamming_15_high_block8 = 95`, `qcla_mod_7_block2 = 100`).
- **Prior separately shipped field records (not re-claimed here):** `gf_2pow6_mult_comp1` (`ATQ = 77`) and `gf_2pow8_mult_comp1` (`ATQ = 123`) are $`\mathbb{F}_2`$-linearly isomorphic to $\mathrm{GF}(2^6) = 71$ (already shipped in [`41-quantum-gf26-t71`](../41-quantum-gf26-t71/)) and $\mathrm{GF}(2^8) = 113$ (already shipped in [`30-quantum-gf2m-tcount`](../30-quantum-gf2m-tcount/)).
- **Ties & zero regressions:** `gf_2pow7_mult_comp1` achieves `103` (beating `ATQ = 104` and `arXiv:2612.03497v1 = 104`, tying `FastTODD`/`TOHPE` `103` in `all59_comparison.json`; `VarTODD+GigaEvo` Table 1 reports `101` on $\mathrm{GF}(2^7)$), and all remaining `54` circuits match published best bounds (`0` regressions, including `unary_iteration_n5` at `m=72, T=127`).

## Literature Comparison Notes
- **`AlphaTensor-Quantum` (`arXiv:2402.14396`):** Baseline parity-matrix decompositions (`refs/*_atq_d0.txt`) extracted directly from `multiplication_finite_fields_no_gadgets.npz` and `benchmarks_no_gadgets.npz`. Note that `.npz` entries contain up to 10 non-equivalent decompositions (`d0..d9`); seeding from `atq_d1` with $`\mathbb{F}_2`$-rank compression (`58 -> 48`) unlocked `hamming_15_high_block8 = 95`.
- **`FastTODD` / `TOHPE` (`arXiv:2407.08695v2`):** Faster TODD and Hadamard-free $T$-count optimization algorithms evaluated on the `AlphaTensor-Quantum` suite (`193` on `gf_2pow10_mult_comp1` via `FastTODD`, `100` on `hamming_15_high_block8`, `104` on `qcla_mod_7_block2`).
- **`arXiv:2612.03497v1` (`haosenwang1018/tcount-rm-lns`):** Reports `ATQ`, `FastTODD`, `TOHPE`, and `tcount-rm-lns` across all 59 tensors with $m \le 64$ in `records/all59_comparison.json` (`194`, `97`, `102`), noting `FastTODD = 193` on `gf_2pow10_mult_comp1` (`FASTTODD_COMPARISON.json`).
- **`arXiv:2602.15285v2`:** Table 1 (`GF(2^{10}) Mult`) reports `Auto = 185` and `+MC = 173`.
- **`arXiv:2603.29894v2` (`VarTODD + GigaEvo`):** Table 1 (`K` branch) reports `GF(2^{10}) = 157` (from `Khoruzhii = 231` initial, `FastTODD = 173`, `ATQ = 196`). Table 2 evaluates unsplit whole benchmarks (`Ham15 (high) = 631`, `QCLA Mod 7 = 153`) rather than individual ATQ sub-blocks.

## Methods
1. **Local-Ring $`\mathbb{F}_4[u]/(u^2)`$ Mixed-CRT for $\mathrm{GF}(2^{10})$:** Viewing $\mathrm{GF}(2^{10})$ as degree-4 polynomial multiplication over $`\mathbb{F}_4`$ (product degree $\le 8$, $9$ $`\mathbb{F}_4`$-coefficients) via CRT at four squared points $(u - c)^2$ ($`c \in \mathbb{F}_4`$, each $`\mathbb{F}_4[u]/(u^2)`$ solved at $T = 35 < 39$) and $\infty$ ($T = 17$) yields an exact $157$-T multiplier before global optimization. Applying exact $\phi$-projected TODD + anchored $\mathrm{RM}(m-4,m)$ 4-cube search reduces this to **`153` T**, which is pulled back through the explicit $`\mathbb{F}_{2^{10}}`$ field isomorphism to match `gf_2pow10_mult_comp1` bit-for-bit.
2. **$`\mathbb{F}_2`$-Rank Compression + Exact $\phi$-Projected TODD + Anchored $\mathrm{RM}(m-4,m)$ LNS:** Compressing each ATQ block to its active $`\mathbb{F}_2`$ subspace (`48/58` on `hamming_15_high_block8`, `54/59` on `qcla_mod_7_block2`), solving every TODD nullspace coset exactly via Gaussian-reduced $`\mathbb{F}_2`$ effect-vector projection (`solve_coset_exact`), and mining overlapping 2-cube $\to$ 3-cube $\to$ 4-cube structures in $\mathrm{RM}(m-4,m)$ reduces `hamming_15_high_block8` to **`95`** and `qcla_mod_7_block2` to **`100`**.
3. **Executable OpenQASM 2.0 Synthesis:** Greedy nearest-parity CNOT synthesis + Gauss-Jordan frame uncomputation + exact $`\mathbb{Z}_8`$ diagonal Clifford corrections (`{cz, s, sdg, z}`) yields standalone Clifford+T circuits matching the reference ATQ tensors with `+1` global phase.

## Standalone Verification
```bash
cd 44-quantum-atq-suite-gf210
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
`verify.py` (Python 3 stdlib only, `< 5s`) checks `SHA256SUMS`, exact $`\mathbb{F}_2`$ full signatures `(S1, S2, S3)` via two independent methods, genuine $\mathrm{GF}(2^{10})$ multiplication algebra on `gf_2pow10_mult_comp1`, exact symbolic $`\mathbb{Z}_8`$ + $2{,}000$ concrete evaluations on all 3 `.qasm` circuits, and rejects `7/7` planted negative controls.
