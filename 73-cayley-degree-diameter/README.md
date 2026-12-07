# Sixteen Cayley Graph Degree–Diameter Lower Bounds ($`D \in \{2, 3, 4\}`$)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

Using simulated annealing with targeted uncovered-element moves over metacyclic semidirect products $`\mathbb{Z}_m \rtimes_r \mathbb{Z}_n`$ and small direct products, we construct **16 Cayley graphs** of degree $d$ and diameter $D \in \{2, 3, 4\}$ whose vertex counts $N$ strictly exceed the live CombinatoricsWiki **Cayley-graph** degree–diameter table (fetched December 7, 2026; last modified February 18, 2022). These are Cayley-graph records and do not exceed the general-graph degree–diameter table.

Each certificate in [certs/](certs/) stores only the compact group parameters and inverse-closed connection set $S$ (< 600 bytes each), from which `verify.py` rebuilds the group and `Cay(G, S)` from scratch.

| Diameter $D$ | Degree $d$ | Prior Cayley Record | New Order $N$ | Gain | Group | Certificate |
|---:|---:|---:|---:|---:|---|---|
| 2 | 18 | 200 | **208** | `+8` | $`\mathbb{Z}_{104} \rtimes_{27} \mathbb{Z}_2`$ | [cert_cayley_d18_D2_n208.json](certs/cert_cayley_d18_D2_n208.json) |
| 2 | 19 | 200 | **216** | `+16` | $`S_4 \times (\mathbb{Z}_3 \times \mathbb{Z}_3)`$ | [cert_cayley_d19_D2_n216.json](certs/cert_cayley_d19_D2_n216.json) |
| 2 | 20 | 210 | **216** | `+6` | $`A_4 \times (\mathbb{Z}_3 \rtimes_2 \mathbb{Z}_6)`$ | [cert_cayley_d20_D2_n216.json](certs/cert_cayley_d20_D2_n216.json) |
| 3 | 16 | 1,155 | **1,200** | `+45` | $`\mathbb{Z}_{25} \rtimes_7 \mathbb{Z}_{48}`$ | [cert_cayley_d16_D3_n1200.json](certs/cert_cayley_d16_D3_n1200.json) |
| 3 | 17 | 1,260 | **1,332** | `+72` | $`\mathbb{Z}_{37} \rtimes_6 \mathbb{Z}_{36}`$ | [cert_cayley_d17_D3_n1332.json](certs/cert_cayley_d17_D3_n1332.json) |
| 3 | 18 | 1,510 | **1,560** | `+50` | $`\mathbb{Z}_{39} \rtimes_5 \mathbb{Z}_{40}`$ | [cert_cayley_d18_D3_n1560.json](certs/cert_cayley_d18_D3_n1560.json) |
| 3 | 19 | 1,638 | **1,680** | `+42` | $`\mathbb{Z}_{35} \rtimes_4 \mathbb{Z}_{48}`$ | [cert_cayley_d19_D3_n1680.json](certs/cert_cayley_d19_D3_n1680.json) |
| 3 | 20 | 1,958 | **2,016** | `+58` | $`\mathbb{Z}_{56} \rtimes_3 \mathbb{Z}_{36}`$ | [cert_cayley_d20_D3_n2016.json](certs/cert_cayley_d20_D3_n2016.json) |
| 4 | 12 | 3,775 | **3,924** | `+149` | $`\mathbb{Z}_{109} \rtimes_4 \mathbb{Z}_{36}`$ | [cert_cayley_d12_D4_n3924.json](certs/cert_cayley_d12_D4_n3924.json) |
| 4 | 14 | 6,510 | **6,516** | `+6` | $`\mathbb{Z}_{181} \rtimes_{43} \mathbb{Z}_{36}`$ | [cert_cayley_d14_D4_n6516.json](certs/cert_cayley_d14_D4_n6516.json) |
| 4 | 15 | 7,956 | **8,052** | `+96` | $`\mathbb{Z}_{61} \rtimes_{32} \mathbb{Z}_{132}`$ | [cert_cayley_d15_D4_n8052.json](certs/cert_cayley_d15_D4_n8052.json) |
| 4 | 16 | 9,576 | **9,581** | `+5` | $`\mathbb{Z}_{67} \rtimes_9 \mathbb{Z}_{143}`$ | [cert_cayley_d16_D4_n9581.json](certs/cert_cayley_d16_D4_n9581.json) |
| 4 | 17 | 12,090 | **12,104** | `+14` | $`\mathbb{Z}_{89} \rtimes_{37} \mathbb{Z}_{136}`$ | [cert_cayley_d17_D4_n12104.json](certs/cert_cayley_d17_D4_n12104.json) |
| 4 | 18 | 15,026 | **15,029** | `+3` | $`\mathbb{Z}_{113} \rtimes_{16} \mathbb{Z}_{133}`$ | [cert_cayley_d18_D4_n15029.json](certs/cert_cayley_d18_D4_n15029.json) |
| 4 | 19 | 17,658 | **17,800** | `+142` | $`\mathbb{Z}_{89} \rtimes_{37} \mathbb{Z}_{200}`$ | [cert_cayley_d19_D4_n17800.json](certs/cert_cayley_d19_D4_n17800.json) |
| 4 | 20 | 21,333 | **21,336** | `+3` | $`\mathbb{Z}_{127} \rtimes_4 \mathbb{Z}_{168}`$ | [cert_cayley_d20_D4_n21336.json](certs/cert_cayley_d20_D4_n21336.json) |

## Verification

Run the standalone Python verifier (standard library only):

```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` validates `SHA256SUMS`, verifies the group axioms for each compact group specification, checks that $S$ is a valid inverse-closed $d$-element subset excluding the identity, rebuilds `Cay(G, S)`, verifies simplicity, symmetry, $d$-regularity, exact BFS diameter $\le D$, and strict improvement over the prior Cayley-table entries, and rejects `10/10` planted negative controls.
