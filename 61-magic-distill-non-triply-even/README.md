# Non-Triply-Even Clifford-Corrected Pure-$T$ Magic-State Distillation Factories ($`d_Z \in \{3, 4, 5\}`$)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

Puncturing **non-triply-even** (triorthogonal-even, Clifford-corrected $S/\mathrm{CZ}$) parent codes over $`d_Z \in \{3, 4, 5\}`$ yields **fifteen** new pure-$`T^{\otimes k}`$ generalized triorthogonal magic-state distillation codes (`logical_T_powers` in $\{1, 3, 5, 7\} \pmod 8$, Clifford-equivalent to $|T\rangle^{\otimes k}$ under the standard catalogue `pure_t` convention). All fifteen strictly beat pre-`61` direct-sum knapsack closure (`closure_kmax`) and the prior best yield exponent $`\gamma = \log(n/k)/\log d_Z`$ in their length windows (`arXiv:2610.06535v1` Table V, `arXiv:2609.30860v1`, live Jain–Wills–Singh catalogue, and companion folders `49`–`58`):

| Code $`[[n, k, d_Z]]`$ | Qubits $N = k+r$ | Overhead $`\gamma = \log(n/k)/\log d_Z`$ | Witness Weight | Pre-`61` Closure $`k_{\max}`$ | Pre-`61` Best $`\gamma`$ ($`n' \le n`$) | Strict Improvement | Certificate |
|---|---:|---:|---|---:|---|---|---:|
| **`[[338, 54, 4]]`** | 74 ($r=20$) | **`1.3230`** | `4` (`[1,2,119,196]`) | 50 | `1.3373` (`[[249,39,4]]`, `58`) | **`+4 k` vs closure, `-0.0143 γ`** | [cert_p392_d4_k54.json](certs/cert_p392_d4_k54.json) |
| **`[[290, 46, 4]]`** | 65 ($r=19$) | **`1.3282`** | `4` (`[0,1,2,277]`) | 43 | `1.3373` (`[[249,39,4]]`, `58`) | **`+3 k` vs closure, `-0.0091 γ`** | [cert_p336_d4_k46.json](certs/cert_p336_d4_k46.json) |
| **`[[286, 24, 5]]`** | 55 ($r=31$) | **`1.5396`** | `5` (`[0,1,2,10,27]`) | 21 | `1.5937` (`[[208,16,5]]`) | **`+3 k` vs closure, `-0.0541 γ`** | [cert_p310_d5_k24.json](certs/cert_p310_d5_k24.json) |
| **`[[276, 22, 5]]`** | 54 ($r=32$) | **`1.5716`** | `5` (`[0,1,2,10,13]`) | 20 | `1.5937` (`[[208,16,5]]`) | **`+2 k` vs closure, `-0.0221 γ`** | [cert_p298_d5_k22.json](certs/cert_p298_d5_k22.json) |
| **`[[365, 29, 5]]`** | 70 ($r=41$) | **`1.5736`** | `5` (`[0,8,201,272,319]`) | 25 | `1.5937` (`[[208,16,5]]`) | **`+4 k` vs closure, `-0.0201 γ`** | [cert_p394_d5_k29.json](certs/cert_p394_d5_k29.json) |
| **`[[349, 27, 5]]`** | 66 ($r=39$) | **`1.5901`** | `5` (`[0,1,23,64,71]`) | 23 | `1.5937` (`[[208,16,5]]`) | **`+4 k` vs closure, `-0.0036 γ`** | [cert_p376_d5_k27.json](certs/cert_p376_d5_k27.json) |
| **`[[407, 103, 3]]`** | 114 ($r=11$) | **`1.2507`** | `3` (`[0,14,380]`) | 102 | `1.2574` (`[[406,102,3]]`) | **`+1 k` vs closure, `-0.0067 γ`** | [cert_p510_d3_k103.json](certs/cert_p510_d3_k103.json) |
| **`[[307, 71, 3]]`** | 81 ($r=10$) | **`1.3327`** | `3` (`[0,1,166]`) | 68 | `1.3510` (`[[300,68,3]]`) | **`+3 k` vs closure, `-0.0183 γ`** | [cert_p378_d3_k71.json](certs/cert_p378_d3_k71.json) |
| **`[[209, 47, 3]]`** | 56 ($r=9$) | **`1.3582`** | `3` (`[0,2,42]`) | 44 | `1.4139` (`[[208,44,3]]`) | **`+3 k` vs closure, `-0.0557 γ`** | [cert_p256_d3_k47.json](certs/cert_p256_d3_k47.json) |
| **`[[206, 44, 3]]`** | 54 ($r=10$) | **`1.4051`** | `3` (`[0,26,180]`) | 43 | `1.4216` (`[[205,43,3]]`) | **`+1 k` vs closure, `-0.0165 γ`** | [cert_p250_d3_k44.json](certs/cert_p250_d3_k44.json) |
| **`[[204, 42, 3]]`** | 52 ($r=10$) | **`1.4386`** | `3` (`[0,8,107]`) | 41 | `1.4560` (`[[203,41,3]]`) | **`+1 k` vs closure, `-0.0174 γ`** | [cert_p246_d3_k42.json](certs/cert_p246_d3_k42.json) |
| **`[[160, 32, 3]]`** | 41 ($r=9$) | **`1.4650`** | `3` (`[0,1,24]`) | 30 | `1.5237` (`[[160,30,3]]`) | **`+2 k` at `n=160` (`1.4650 < 1.4766`)** | [cert_p192_d3_k32.json](certs/cert_p192_d3_k32.json) |
| **`[[187, 37, 3]]`** | 47 ($r=10$) | **`1.4748`** | `3` (`[0,2,173]`) | 33 | `1.4995` (`[[161,31,3]]`) | **`-1 T, +1 k` vs `#108`, `+4 k` vs closure** | [cert_p224_d3_k37.json](certs/cert_p224_d3_k37.json) |
| **`[[157, 31, 3]]`** | 40 ($r=9$) | **`1.4766`** | `3` (`[0,1,80]`) | 29 | `1.5373` (`[[157,29,3]]`) | **`+2 k` at identical `n=157`** | [cert_p188_d3_k31.json](certs/cert_p188_d3_k31.json) |
| **`[[156, 30, 3]]`** | 39 ($r=9$) | **`1.5007`** | `3` (`[0,7,22]`) | 28 | `1.5517` (`[[154,28,3]]`) | **`+2 k` vs closure, `-0.0510 γ`** | [cert_p186_d3_k30.json](certs/cert_p186_d3_k30.json) |

*(Scope notes: `d_Z` is certified while `d_X` is not claimed; for `d_Z = 3`, larger blocks such as `[[750, 210, 3]]` achieve lower global $\gamma$, so each `d_Z = 3` claim governs its $`n' \le n`$ window; for `d_Z = 5`, [`66-magic-distill-388-40-5`](../66-magic-distill-388-40-5/) and [`71-magic-distill-371-41-5`](../71-magic-distill-371-41-5/) (`[[371, 41, 5]]`, $`\gamma = 1.3686`$) supersede these $`d_Z = 5`$ compact codes, including **`[[388, 40, 5]]`** ($`\gamma = 1.4118`$) as well as **`[[274, 22, 5]]`** (strictly beating `[[276, 22, 5]]`), **`[[285, 23, 5]]`**, and **`[[248, 38, 4]]`**.)*

## Construction

Bravyi–Haah triorthogonality only requires parent generator matrices with **even** row weights, **even** pairwise overlaps, and **even** triple overlaps — relaxing the stronger triply-even ($\equiv 0 \pmod 8$ / $\equiv 0 \pmod 4$) restriction unlocks $162$ previously unsearched parent codes from the catalogue, including high-rate ($`\mathrm{dim}/N \ge 0.19`$) and $N > 480$ parents at $`d_Z \in \{3, 4\}`$. Puncturing $k$ linearly independent coordinates under an exact incremental meet-in-the-middle column-sum invariant search (`gp2`) produces all fifteen codes with transversal $T^{\otimes n}$ realizing logical $`T^{a_i}`$ ($`a_i \in \{1, 3, 5, 7\}`$) up to physical $S/\mathrm{CZ}$ Clifford corrections.

## Verification

Run the standalone verifier (requires `python-sat`):

```bash
python3 -u verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` verifies `SHA256SUMS`, exact triorthogonality across all row triples, CSS commutation ($`H_X H_Z^\top = 0`$), exact rank $k$, exact phase identity (`|x| mod 8`), exact $`d_Z`$ witnesses, exhaustive meet-in-the-middle `UNSAT <= d_Z - 1` proofs on all 15 codes (plus `Cadical153` SAT `UNSAT` on the ten $n \le 300$ codes, and external ordered-slot `CaDiCaL` SAT `UNSAT` verified on the five $n > 300$ codes), the live pre-`61` SOTA & direct-sum closure gate, and `16/16` planted negative controls.
