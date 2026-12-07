# New Weight-8 Abelian Bivariate/Trivariate Bicycle CSS qLDPC Codes

Exact-distance-proved quantum CSS LDPC codes $[[n, k, d]]$ with uniform check weight $w = 8$ and uniform qubit degree $4 + 4 = 8$ ($`H_X = [A \mid B]`$, $`H_Z = [B^\top \mid A^\top]`$ over $`\mathbb{F}_2[G]`$).

## Discovered & Exactly Proved Codes

| Code $[[n, k, d]]$ | Group $G$ | $w$ | $kd^2/n$ | Generators $(A, B)$ | Prior SOTA at same $(n, w \le 8)$ |
|---|---|---:|---:|---|---|
| **$[[108, 16, 9]]$** | $`C_3 \times C_3 \times C_6`$ | 8 | 12.00 | $A=[0,19,21,46],\; B=[0,24,25,43]$ | `2BGA-codes` $[[108, 10, 11]]$ ($11.20$), $[[108, 18, 8]]$ ($10.67$); ATB $[[108, 12, 9]]$ ($9.00$); absent from `bicycle-race` |
| **$[[112, 18, 10]]$** | $`C_4 \times C_{14}`$ | 8 | 16.07 | $A=[0,1,16,46],\; B=[0,5,48,51]$ | `2BGA-codes` $[[112, 12, 12]]$ ($15.43$); ATB $[[112, 16, 10]]$ ($14.29$); `bicycle-race` only had $w=7$ $[[112, 12, 10]]$ ($10.71$) |
| **$[[128, 22, 10]]$** | $`C_4 \times C_{16}`$ | 8 | 17.19 | $A=[0,14,19,37],\; B=[0,15,28,63]$ | `2BGA-codes` $[[128, 8, 14]]$ ($12.25$); ATB $[[128, 16, 12]]$ ($18.00$, $k=16 < 22$); absent from `bicycle-race` |

All three parameter triples $[[108, 16, 9]]$, $[[112, 18, 10]]$, and $[[128, 22, 10]]$ are **globally Pareto-undominated** across:
- `arXiv:2610.13880` (*Bicycle Race*, Gideon Lee, Oct 2026; `gideonlsx/bicycle-race` `codes.jsonl`, 19,935 codes)
- `arXiv:2306.16400` (*Quantum two-block group algebra codes*, Lin & Pryadko, *Phys. Rev. A* 109, 2024; `QEC-pages/2BGA-codes`)
- `arXiv:2606.17268` (*Breaking the bicycle frame*, Aydin, Tamo, Barg, Jun 2026)
- `arXiv:2608.09115v4` (Lu et al., Aug/Nov 2026), `arXiv:2609.36213` (Liu, Sep 2026), `arXiv:2308.07915` (Bravyi et al., *Nature* 2024)

Note on unbounded-weight stabilizer bounds: these records are globally Pareto-undominated within **weight-$w \le 8$ CSS / 2BGA qLDPC codes**; general unbounded-weight additive stabilizer codes on Grassl's `codetables.de` ($q=4$) reach higher distances ($[[108, 16, 19]]$, $[[112, 18, 18]]$, $[[128, 22, 20]]$) using high-weight stabilizers.

## Verification

Run the standalone exact verifier (requires `numpy` and `python-sat`):

```bash
python3 verify.py
```

`verify.py` independently checks:
1. Exact binary shapes, row weight $w = 8$, and column weight $4$ directly from the stored $`H_X, H_Z`$ matrices in `codes/*.json`.
2. CSS commutation $`H_X H_Z^\top \equiv 0 \pmod 2`$ and Tanner graph connectedness.
3. Exact $`\mathbb{F}_2`$ rank and logical dimension $`k = \dim(\ker H_Z) - \mathrm{rank}(H_X) = \dim(\ker H_X) - \mathrm{rank}(H_Z)`$.
4. Explicit minimum-weight logical $Z$ and $X$ witnesses of weight $d$ outside $`\mathrm{rowspace}(H_X)`$ / $`\mathrm{rowspace}(H_Z)`$.
5. Exact group-shift invariance and two-orbit transitivity on the raw matrices.
6. Exact `Cadical195` UNSAT proof of $`d_Z \ge d`$ and $`d_X \ge d`$.
7. Rejection of 7 planted negative controls.
