# 16 — Classic 2D No-Three-in-Line Constant $`C_{98} \ge 22100911/14400000 = 1.534785486111\dots`$ (Tao Row 98a)

Improves the lower bound on `teorth/optimizationproblems` **Row `98a`** ($`C_{98} = \liminf_{n \to \infty} F(n)/n`$, largest subset of $[n]^2$ with no three points collinear):
- **Live Upstream SOTA (`[D2026]`, DualverseAI, 6 Dec 2026)**: $6120099/4000000 = 1.53002475\dots*$ (using a $20 \times 20$ rational density table under the quadratic wavefront $t(x,y) = -(1-x)^2 - (1-y)^2$).
- **Our Certificate (`certificate_C98_M24.json`)**: **$`C_{98} \ge 22100911/14400000 = 1.534785486111\dots`$** — a **`+342773/72000000` (`+4.761e-3`)** improvement using a symmetric $24 \times 24$ nonnegative rational density table (`denominator = 100000`, $\max \mu = 953483/480000 = 1.986422917 < 2$).

## Triple Independent Verification
1. **Unmodified Official `[D2026]` Interval Verifier (`d2026_verifier_result.json`, `d2026_verifier_transcript.txt`)**:
   - Checked against SHA256-pinned `[D2026]` `verify_pillar1_quad.py` on 4 OpenMP cores (`226.71s`):
   - `c0 = 22100911/14400000`, `max_mu = 953483/480000` (`xi_lower = 6517/480000`), `sup_K_upper = 997999901/1000000000 < 1` (`eta_lower = 2000099/1000000000`), `598,326` boxes (`448,571` leaves, `max_depth = 12`); `uniform_1.30` and `scaled_1.56` controls rejected.
2. **Exact C `int128` Interval Replay (`replay24.c`, minimal patch shown in `replay24.diff`)**:
   - Compiled cleanly with `gcc -O3 -fopenmp -Wall -Wextra -Werror`: `PASS full square K <= 999998997/1000000000, nodes=766850, leaves=574941, depth=13`.
3. **Standalone Pure-Python Fraction Verifier (`verify_c98_exact.py` + `verify.py`)**:
   - Checks exact symmetry, nonnegativity, exact mass, exact primitive-line load `< 2`, invokes `replay24.c` in a temporary directory, and rejects `3` negative controls.

## Verification
```bash
python3 verify.py
```
