# Improved Thomson Problem Minimum on $S^2$ at $N = 548$

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

We present an explicit, locally stable equilibrium configuration of $N = 548$ unit-charge particles on the unit two-sphere $S^2$ whose Coulomb potential energy

$$E = \sum_{1 \le i < j \le 548} \frac{1}{\|r_i - r_j\|_2} = 143{,}066.965006674698$$

strictly improves upon the benchmark energy `143,067.0064628` reported in both Amore & Wales (October 2026, arXiv:2610.08122; *J. Chem. Phys.* **165**, 164104, Table 3) and the Cambridge Wales Group Riesz $s = 1$ database by $`\Delta E = -0.041456125298`$.

| Metric | Value |
|---|---:|
| Particle count $N$ | `548` |
| Coulomb energy $E$ (`math.fsum` & `np.sum`) | `143,066.965006674698` |
| Prior benchmark (Amore & Wales 2026 / Wales DB) | `143,067.0064628` |
| Energy improvement $`\Delta E`$ | `-0.041456125298` |
| Max radial error $`\max_i \lvert \|r_i\|_2 - 1 \rvert`$ | `2.220e-16` |
| Minimum pairwise chord separation | `0.14634492` |
| Riemannian tangent gradient $`\|\nabla_{S^2} E\|_2`$ | `4.278e-12` |
| Max per-particle tangent gradient | `6.002e-13` |
| 3 $SO(3)$ rotational zero modes | `[-8.312e-13, +2.500e-13, +2.702e-12]` |
| Smallest vibrational eigenvalue $`\lambda_{\min,\mathrm{vib}}`$ (1,093 modes) | `+2.427595` |
| Largest vibrational eigenvalue $`\lambda_{\max}`$ | `+2817.923378` |
| Certificate | [thomson_548_exact.xyz](certs/thomson_548_exact.xyz) |

## Verification

Run the standalone Python verifier (requires `numpy`):

```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` validates `SHA256SUMS`, loads [certs/thomson_548_exact.xyz](certs/thomson_548_exact.xyz) directly from disk, checks the unit-sphere constraint ($`\le 10^{-12}`$), recomputes the exact Coulomb energy via `np.sum`, `math.fsum`, and unit-renormalized `math.fsum`, verifies stationarity ($`\|\nabla_{S^2} E\|_2 < 10^{-10}`$), diagonalizes the exact $1096 \times 1096$ Riemannian Hessian (with geodesic finite-difference cross-check, relative error `6.650e-11`) to confirm 3 $SO(3)$ zero modes and 1,093 strictly positive vibrational modes, and rejects `6/6` planted negative controls.
