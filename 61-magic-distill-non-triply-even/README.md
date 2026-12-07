# Non-Triply-Even Clifford-Corrected Pure-$T$ Magic-State Distillation Factories ($`d_Z \in \{3, 4, 5\}`$)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

Puncturing **non-triply-even** (triorthogonal-even, Clifford-corrected $S/\mathrm{CZ}$) parent codes over $`d_Z \in \{3, 4, 5\}`$ yields **seven** new pure-$`T^{\otimes k}`$ generalized triorthogonal magic-state distillation codes (`logical_T_powers` in $\{1, 3, 5, 7\} \pmod 8$, Clifford-equivalent to $|T\rangle^{\otimes k}$ under the standard catalogue `pure_t` convention). All seven strictly beat direct-sum knapsack closure and the prior best yield exponent $\gamma = \log(n/k)/\log d_Z$ in their length windows (`arXiv:2610.06535v1` Table V, `arXiv:2609.30860v1`, live Jain–Wills–Singh catalogue, and companion folders `49`–`58`):

| Code $`[[n, k, d_Z]]`$ | Qubits $N = k+r$ | Overhead $`\gamma = \log(n/k)/\log d_Z`$ | Witness Weight | Prior SOTA Baseline ($`n' \le n`$) | Strict Improvement | Certificate |
|---|---:|---:|---|---|---|---:|
| **`[[338, 54, 4]]`** | 74 ($r=20$) | **`1.3230`** | `4` (`[1,2,119,196]`) | `[[249, 39, 4]]` (`58`, $`\gamma=1.3373`$), closure $k \le 50$ | **`+4 k` vs closure, `-0.0143 γ`** | [cert_p392_d4_k54.json](certs/cert_p392_d4_k54.json) |
| **`[[286, 24, 5]]`** | 55 ($r=31$) | **`1.5396`** | `5` (`[0,1,2,10,27]`) | `[[208, 16, 5]]` ($`\gamma=1.5937`$), closure $k \le 21$ | **`+3 k` vs closure, `-0.0541 γ`** | [cert_p310_d5_k24.json](certs/cert_p310_d5_k24.json) |
| **`[[276, 22, 5]]`** | 54 ($r=32$) | **`1.5716`** | `5` (`[0,1,2,10,13]`) | `[[208, 16, 5]]` ($`\gamma=1.5937`$), closure $k \le 20$ | **`+2 k` vs closure, `-0.0221 γ`** | [cert_p298_d5_k22.json](certs/cert_p298_d5_k22.json) |
| **`[[365, 29, 5]]`** | 70 ($r=41$) | **`1.5736`** | `5` (`[0,8,201,272,319]`) | `[[208, 16, 5]]` ($`\gamma=1.5937`$), closure $k \le 25$ | **`+4 k` vs closure, `-0.0201 γ`** | [cert_p394_d5_k29.json](certs/cert_p394_d5_k29.json) |
| **`[[349, 27, 5]]`** | 66 ($r=39$) | **`1.5901`** | `5` (`[0,1,23,64,71]`) | `[[208, 16, 5]]` ($`\gamma=1.5937`$), closure $k \le 24$ | **`+3 k` vs closure, `-0.0036 γ`** | [cert_p376_d5_k27.json](certs/cert_p376_d5_k27.json) |
| **`[[187, 37, 3]]`** | 47 ($r=10$) | **`1.4748`** | `3` (`[0,2,173]`) | `[[188, 36, 3]]` (`#108`, $`\gamma=1.4995`$), closure $k \le 33$ | **`-1 T, +1 k` vs `#108`, `+4 k` vs closure** | [cert_p224_d3_k37.json](certs/cert_p224_d3_k37.json) |
| **`[[157, 31, 3]]`** | 40 ($r=9$) | **`1.4766`** | `3` (`[0,1,80]`) | `[[157, 29, 3]]` (`#101`, $`\gamma=1.5373`$), closure $k \le 29$ | **`+2 k` at identical $n=157$** | [cert_p188_d3_k31.json](certs/cert_p188_d3_k31.json) |

*(Scope notes: `d_Z` is certified while `d_X` is not claimed; for `d_Z = 3`, larger blocks such as `[[750, 210, 3]]` achieve lower global $\gamma$, so the `d_Z = 3` claims apply to the $n' \le 187$ and $n' \le 157$ windows; for `d_Z = 5`, `[[393, 39, 5]]` in [`54-magic-distill-393-39-5`](../54-magic-distill-393-39-5/) has global $\gamma = 1.4354$ at $n = 393$, whereas the four $d_Z = 5$ codes here govern $n \le 365$.)*

## Construction

Bravyi–Haah triorthogonality only requires parent generator matrices with **even** row weights, **even** pairwise overlaps, and **even** triple overlaps — relaxing the stronger triply-even ($\equiv 0 \pmod 8$ / $\equiv 0 \pmod 4$) restriction unlocks $162$ previously unsearched parent codes from the catalogue. Puncturing $k$ linearly independent coordinates under an exact incremental meet-in-the-middle column-sum invariant search (`gp2`) produces all seven codes with transversal $T^{\otimes n}$ realizing logical $`T^{a_i}`$ ($a_i \in \{1, 3, 5, 7\}$) up to physical $S/\mathrm{CZ}$ Clifford corrections.

## Verification

Run the standalone verifier (requires `python-sat`):

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` verifies `SHA256SUMS`, exact triorthogonality across all row triples, CSS commutation ($`H_X H_Z^\top = 0`$), exact rank $k$, exact phase identity (`|x| mod 8`), exact $`d_Z`$ witnesses, exhaustive meet-in-the-middle `UNSAT <= d_Z - 1` proofs on all 7 codes (plus `Cadical153` SAT `UNSAT` on the four $n \le 300$ codes, and external `CaDiCaL` slot-SAT `UNSAT` verified on the three $n > 300$ codes), the live SOTA & direct-sum closure gate, and `16/16` planted negative controls.
