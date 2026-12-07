# `[[224, 32, 4]]` Triorthogonal Magic-State Distillation Code ($`\gamma = 1.4037`$)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)
>
> **Subsequent $`d_Z = 4`$ Yield Record:** See [`58-magic-distill-249-39-4`](../58-magic-distill-249-39-4/) for our **`[[249, 39, 4]]`** factory ($`\gamma = 1.3373`$, $+2\,k$ over direct-sum closure at $n \le 249$; `46` remains the Pareto-optimal record for $n \le 224$).

We present three new pure-$`T^{\otimes k}`$ triorthogonal magic-state distillation codes of distance $`d_Z = 4`$ constructed by puncturing degree-3 monomial subsets of length-$256$ codes on $8$ Boolean variables, strictly beating the prior best pure-$`T^{\otimes k}`$ $`d=4`$ protocol below $n = 407$ qubits (`[[116, 12, 4]]` / direct sum `[[232, 24, 4]]`, $`\gamma = 1.6365`$, Jain–Wills–Singh `arXiv:2610.06535v1` Table V).

## Summary of Verified Codes & SOTA Comparison

| Code (`[[n, k, d_Z]]`) | Overhead $`\gamma = \log_2(n/k)/\log_2(d)`$ | $`\dim G_0`$ | $`\dim G_1 = k`$ | Prior Best ($`d_Z = 4, n < 407`$, Table V `arXiv:2610.06535v1`) | Improvement vs `[[232, 24, 4]]` ($`2 \times [[116,12,4]]`$) | Artifact |
| :--- | :---: | :---: | :---: | :--- | :--- | :--- |
| **`[[224, 32, 4]]`** | **`1.4037`** | 19 | **32** | `[[116, 12, 4]]` ($`\gamma = 1.6365`$, Table V) | **`-8` qubits, `+8` logicals (`-14.2%` $`\gamma`$)** | [cert_int8_k32_d4.json](cert_int8_k32_d4.json) |
| `[[227, 29, 4]]` | `1.4843` | 22 | 29 | `[[116, 12, 4]]` ($`\gamma = 1.6365`$, Table V) | `-5` qubits, `+5` logicals (`-9.3%` $`\gamma`$) | [cert_int8_k29_d4.json](cert_int8_k29_d4.json) |
| `[[231, 25, 4]]` | `1.6039` | 28 | 25 | `[[116, 12, 4]]` ($`\gamma = 1.6365`$, Table V) | `-1` qubit, `+1` logical (`-2.0%` $`\gamma`$) | [cert_tri8_d4.json](cert_tri8_d4.json) |

### Scope & Literature Notes
- **Pure-$`T^{\otimes k}`$ Factories (`arXiv:2610.06535v1` Table V):** In Jain, Wills, and Singh (`arXiv:2610.06535v1`), Table V covers pure-$`T^{\otimes k}`$ distillation factories (`[[116, 12, 4]]` has $`\gamma = 1.6365`$, with no better pure-$`T^{\otimes k}`$ $d=4$ entry below `[[407, 73, 4]]`, apart from low-rate `[[141, 2, 4]]` and `[[165, 1, 4]]`). Table VI entries such as `[[64, 15, 4]]` and `[[256, 84, 4]]` output entangled non-$`T^{\otimes k}`$ resource states (`CS`/`CCZ` combinations) and are a different output primitive.
- **Distance Convention:** As standard for $T$-state distillation protocols, $`d = d_Z = 4`$ is the exact $Z$-logical minimum weight (certified both exhaustively over all $`\binom{224}{\le 3} = 1{,}872{,}417`$ subsets and via `CaDiCaL` SAT UNSAT at weight $\le 3$, with explicit weight-4 logical $Z$ witness `[0, 3, 32, 39]`); $`d_X`$ is not claimed.

## Algebraic Construction
Starting from length-$256$ Reed–Muller evaluation vectors on $8$ binary variables containing all monomials of degree $\le 2$ together with degree-$3$ monomials whose supports intersect pairwise, the resulting generator matrix $`G = G_0 \oplus G_1`$ is automatically triorthogonal. Puncturing $32$ selected coordinates while enforcing $`\mathrm{wt}(g) \equiv 0 \pmod 2`$ for all $`g \in G_0`$ and $`\mathrm{wt}(g) \equiv 7 \pmod 8`$ for all $`g \in G_1`$ yields `[[224, 32, 4]]` (`19` $`G_0`$ rows, `32` $`G_1`$ rows) whose transversal $T^{\otimes 224}$ gate implements logical $`(T^\dagger)^{\otimes 32}`$ up to diagonal Clifford corrections.

## Standalone Verification
```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```
`verify.py` (Python 3 + `python-sat`) verifies:
- `SHA256SUMS` integrity across all package files;
- Exact triorthogonality across all `51` rows, `1,275` pairs, and `20,825` triples for `[[224, 32, 4]]` (plus `[[227, 29, 4]]` and `[[231, 25, 4]]`), CSS commutation $`H_X H_Z^\top \equiv 0 \pmod 2`$, exact logical dimension $`k = n - \mathrm{rk}(H_X) - \mathrm{rk}(H_Z)`$, and exact mod-8 transversal-$T$ phase identity;
- Exact $`d_Z = 4`$ via both exhaustive $`\binom{n}{\le 3}`$ enumeration and `Cadical153` SAT UNSAT proof at weight $\le 3$, plus explicit weight-4 witness verification;
- SOTA dominance gate (`closure_kmax`) and `11/11` planted negative controls.
