# 22 — Stanley Conjecture 7.4 Infinite Refutations (`Theorem R, P, R2, R-(2p-1)`) & Grinberg $\mathbb{Z}$-GT Saturation ($n \le 9$)

Packages our audited preprint ([paper.pdf](paper.pdf), 9 pages), MathOverflow `#497831` answer draft ([mo_497831_draft.md](mo_497831_draft.md)), exact integer certificates (`certs/gt_cert_n3..n9.json`, `certs/gt_n8_p*.json`, `certs/gt_n9_p*.json`), and standalone verifier (`verify_stanley.py`).

## Main Results
1. **Grinberg $\mathbb{Z}$-GT Saturation ($3 \le n \le 9$, MO `#497831`):** Proves $`A_n = \mathbb{Z}[X_1, \dots, X_n]`$ is saturated (a direct $\mathbb{Z}$-module summand) in $`\mathbb{Z}[S_n]`$ for **every prime** through **$n = 9$** ($`r_9 = 2620`$, exact 565-digit determinant $`d_9 = -2^{1450} \cdot 3^{65} \cdot 5^{100} \cdot 7^{30} \cdot 41`$, and full rank $2620/2620$ mod all five prime divisors $p \in \{2, 3, 5, 7, 41\}$).
2. **Four Infinite Lattice-Independent Stanley Conjecture 7.4 Refutations (`arXiv:1602.00166`):**
   - **`Theorem R`** ($k = p+1$, odd $p$, $\mu \vdash r$ with $`2 \le \mu_1 \le p-1`$)
   - **`Theorem P`** ($k = p+2$, odd $p$, $\mu \vdash r$ with $`2 \le \mu_1 \le p, \ell(\mu) \ge 2`$)
   - **`Theorem R2`** ($p = 2, k = 5$, $\mu \vdash r \ge 2$ with $`\mu_1 \le 4`$ and all two-row $(m, r)$, $m \ge r + 4$)
   - **`Theorem R-(2p-1)`** ($k = 2p-1$, odd $p \ge 5$, two-row $(m, r)$ for $r \ge p-2, m \ge \max(2p-2, r+p)$)

## Verification
```bash
python3 verify.py
```
Validates all `n = 3..9` certificates (`d_9` exact factorization + mod-`p` minors) and runs `verify_stanley.py` (exact `n = 3..8` DFS replay + closed-form/DP/Specht checks across all 4 theorem families + `12/12` negative controls in ~17s; full `--full-n9` 428s replay logged in `VERIFY_TRANSCRIPT.txt`).
