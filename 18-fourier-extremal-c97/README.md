# 18 — Reciprocal Fourier Extremal Constant $`C_{97} \ge 250000/293791 = 0.850945059583\dots`$ (Tao Row 97a)

Improves the lower bound on `teorth/optimizationproblems` **Row `97a`** ($`C_{97} = 1/\mathcal{C}^+(4)`$, reciprocal Carneiro–Milinovich–Soundararajan Fourier extremal constant at $A = 4$):
- **Prior Live SOTA (`[Lin2026]`, J. Linge, 5 Dec 2026)**: $10000/11753 = 0.8508465923\dots*$ ($\mathcal{C}^+(4) \le 1.1753$).
- **Open Competing PR (`#564`, 6 Dec 2026)**: $2500000/2938049 = 0.8509048011\dots$.
- **Our Bound (`certificate_C97.json`)**: **$`C_{97} \ge 250000/293791 = 0.850945059583\dots`$** ($\mathcal{C}^+(4) \le B = 293791/250000 = 1.175164$, beating `[Lin2026]` by `+9.85e-5` and closing `~48%` of the gap to `[Malko2026]* = 0.851051124384193`).

## Certificate & Verifiers
- `certificate_C97.json` (`T = 128`, `n = 10,240` piecewise-linear knots with exact rationals denominator $10^9$ in $[-3, 1]$, `sha256: 4ef59d5af9f972d33eb1e922fe37f6a5fc731647ca0d8934237088eb91f1af1a`).
- **`verify.py` + `verify_c97_ld.c`** (zero third-party Python dependencies + `gcc -O3 -lm`): checks exact `Fraction` box bounds, exact $h(0) = 12033652771189/10240000000000$, tail bound for $x \ge 41$, `80`-bit `long double` radix-2 FFT (`N = 2^21`) + Bernstein cubic-Hermite cover over `1,066,394` cells on $[0, 41]$, plus `4` negative controls (`NC1..NC4`).
- **`verify_win_arb.py`**: Optional `python-flint` 160-bit Arb ball verifier (`sup |h| <= [1.175163517153 +/- 1.80e-13] <= 293791/250000`, previously audited `8/8` chunks + `8/8` + `NC1..NC5` controls).

## Verification
```bash
python3 verify.py
```
