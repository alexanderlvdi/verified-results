# 22 — Stanley Conjecture 7.4 Infinite Theorem (`Theorem R`) & Grinberg $\mathbb{Z}$-GT Saturation ($n=7,8$)

Packages four audited promotions (`r2`, `r4`, `r5`, `r6`) establishing general lattice-independent refutations of Stanley's Conjecture 7.4 (`arXiv:1602.00166`) at intermediate $k = p + 1$ for every odd prime $p$, plus exact saturation certificates for Grinberg's integral Gelfand–Tsetlin subalgebra problem (MO `#497831`).

## Main Results Included
1. **`THEOREM_R.md` (`r6`, Lemma R & Theorem R):** For **every odd prime $p$** and **every partition $\mu \vdash r$** with $2 \le \mu_1 \le p - 1$, the partition $\lambda = (m, \mu)$ fails Stanley's Conjecture 7.4 at $k = p + 1$ on **every** $X_k, S_p$-stable integral lattice for all $m \ge p + 1 + y_0(\mu)$ (in particular, all $n \ge p + 2r$).
2. **`THEOREM_G.md` (`r5`, Corollary G & Theorem G21):** Eliminates $S_p$ decomposition tables via Peel's hook theorem; proves the first intermediate-$k$ 3-corner family $(m, 2, 1)$ fails for every odd prime $p$ and $m \ge p + 2$ (sharp at $m = p + 1$ for $p=3,5$).
3. **`THEOREM_N.md` (`r4`, Theorem N & Corollary H):** General Brauer–Nesbitt rank bound for arbitrary $(k, p)$ and infinite hook failure family $(a, 1^b)$ at $k = p + 1$ ($a \ge p+1, b \ge p$).
4. **`THEOREM_GT_SAT.md` (`r2`, Grinberg $\mathbb{Z}$-GT Saturation):** Proves $A_n = \mathbb{Z}[X_1, \dots, X_n]$ is a direct addend (saturated) in $\mathbb{Z}[S_n]$ for every prime at **$n = 7$ and $n = 8$** (extending $n \le 6$), via exact determinants ($|d_7| = 2^{60} 5^6$, $|d_8| = 2^{281} 3^4 5^{24}$) and $764 \times 764$ mod-$p$ minor certificates (`gt_cert_n*.json`, `gt_n8_p{2,3,5}.json`).

## Verification
```bash
python3 verify.py
```
Runs `verify_win_r4.py`, `verify_win_r5.py`, and `verify_win_r6.py` (exact `Fraction`/SYT/DP checks + `26` negative controls in ~26s total with `numpy`), validates all `gt_cert_n3..n8.json` & `gt_n8_p{2,3,5}.json` certificates, and runs full `verify_win_r2.py` if `python-flint` is installed.
