# 15 — Infinite-Family Refutation of Stanley's Jucys–Murphy SNF Conjecture 7.4 & Eigenvalue-Product Remark

Refutes **Conjecture 7.4** and the **weaker eigenvalue-product remark** of Stanley (*Smith Normal Form in Combinatorics*, `arXiv:1602.00166`, §7 / p. 17; MathOverflow `#484782`) across multiple infinite families — including **unconditionally on every full-rank $`\mathbb{Z}[S_n]`$-invariant lattice**.

## Main Results
1. **Minimal & Odd-Prime Counterexamples (`verify_stanley_snf.py`)**:
   - Minimal counterexample to Conjecture 7.4 at $n=5, \lambda=(3,1,1), k=3$: all $3$ $`\mathbb{Z}_{(2)}[S_5]`$-invariant lattices yield $\mathrm{SNF} = (1,1,1,1,2,2) \ne (1,1,1,1,1,4)$.
   - Minimal unconditional counterexample to the eigenvalue-product remark at $n=7, \lambda=(5,2), k=7$: $W^2 = 4W$, yet $\mathrm{SNF} = (1^4, 2, 4^4, 0^5)$ contains $2$ ($`S^{(5,2)}_{\mathbb{F}_2}`$ proved irreducible over $`\mathbb{F}_2[S_7]`$ by exhaustive check over all $2^{14}-1$ nonzero vectors).
2. **All-Lattice Two-Row Family $\lambda = (n-2,2)$ & $(2,2,1^{n-4})$, $k=n$ (`THEOREM_INFINITE_SNF_r2.md`, Theorems A & B*)**:
   - For **every odd $n \ge 7$** and **every** full-rank $`\mathbb{Z}[S_n]`$-invariant lattice, $`\mathrm{SNF}(W_{(n-2,2),n}) = (1^{n-3}, 2, (n-3)^{(n^2-7n+8)/2}, 0^{n-2})`$, breaking both Conjecture 7.4 and the eigenvalue-product remark (eigenvalues lie in $\{0, n-3\}$). For even $n \ge 6$, both hold on every lattice.
3. **Closed-Form Classification of Every Hook $(n-k, 1^k)$, $k=n$ (`THEOREM_INFINITE_SNF_r2.md`, Theorem H)**:
   - Exact closed-form $\mathrm{SNF}$, showing Conjecture 7.4 holds $\iff \gcd(n-1,k)=1$, the remark holds $\iff \gcd(n-1,k) \in \{1, k, n-k-1\}$, and constructing infinite **odd-prime** families breaking the remark (e.g., $k=p^2, n=p^2+1+pu$, smallest instance $(16,6)$ containing entry $3$ with multiplicity $715$).
4. **General Two-Corner Classification (`THEOREM_INFINITE_SNF_r3.md`, Theorems C, P, F & Cor. T)**:
   - Covers every partition $\lambda$ with two removable corners of contents $a > b$: an infinite all-lattice positive family when $\gcd(a,b)=1$ (Theorem C / Cor. P) and broad two-row and three-row counterexample families (`(7,5)`, `(9,6)`, `(10,8)`, `(7,3,3)`) via $`\mathbb{F}_pS_{n-1}`$-homomorphism rank obstructions.

## Priority Note
`github.com/6/clank-lab` (PR `#138`, Nov 2026) gave non-peer-reviewed counterexamples to Conjecture 7.4 at $k=3$ and noticed `(5,2), k=7` on the standard lattice. Relative to prior work we found, the all-lattice odd-$n$ two-row proof (Theorem B*), exact hook classification with odd-prime remark failures (Theorem H), and general two-corner classification (Theorems C, P, F, Cor. T) are new.

## Verification
```bash
python3 verify.py
```
Runs `verify_stanley_snf.py --negative-controls` (`5/5` rejected), `verify_infinite_snf_r3.py controls` (`7/7` rejected), and exact integer edge-flow verification of Theorem A for $n = 6 \dots 12$.
