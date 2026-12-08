# Exact Global Optimality Closure of Five Open MIPLIB 2017 Scheduling Instances

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

We prove exact global optimality (0.00% primal–dual gap) for **five open MIPLIB 2017 instances** (`=best=` in `miplib2017-v38.solu` and marked `open` on `miplib.zib.de` as of December 2026): `fhnw-schedule-paira400`, `fhnw-schedule-pairb400`, `fhnw-schedule-paira200`, `fhnw-schedule-pairb200`, and `fhnw-schedule-paira100`.

Algebraic inspection of every row and column of the raw `.mps.gz` files establishes that all five instances encode single-machine job selection with release times $r_i$, processing times $p_i$, and an exact common due date $`d_i + p_i = 1.0`$ ($`\max_{i \in E} |d_i + p_i - 1.0| \le 5.68 \times 10^{-14}`$). By Jackson's Earliest-Release-Date (ERD) exchange theorem, any feasible non-overlapping subset can be scheduled in non-decreasing release-time order without violating the common due date. This yields an exact $O(N)$-variable, zero-big-$M$ ERD-MIP relaxation whose HiGHS global dual bound matches the lifted full-MPS primal schedule to machine precision (`mip_gap = 0.000e+00`), even under a conservative $`+10^{-7}`$ due-date relaxation.

| MIPLIB 2017 Instance | Raw MPS (Vars / Rows) | Eligible Jobs | Proven Optimal Objective | $`|S|`$ | Lifted MPS Max Row Viol. | Certificate |
|---|---:|---:|---:|---:|---:|---|
| `fhnw-schedule-paira400` | 80,600 / 160,000 | 304 / 400 | **`-36.276966742368863`** | 60 | `2.84e-14` | [fhnw-schedule-paira400.json](certs/fhnw-schedule-paira400.json) |
| `fhnw-schedule-pairb400` | 160,400 / 399,096 | 304 / 400 | **`-36.276966742368863`** | 60 | `2.22e-16` | [fhnw-schedule-pairb400.json](certs/fhnw-schedule-pairb400.json) |
| `fhnw-schedule-paira200` | 20,300 / 40,000 | 146 / 200 | **`-19.369961204645207`** | 30 | `1.40e-14` | [fhnw-schedule-paira200.json](certs/fhnw-schedule-paira200.json) |
| `fhnw-schedule-pairb200` | 40,200 / 99,554 | 146 / 200 | **`-19.369961204645207`** | 30 | `2.22e-16` | [fhnw-schedule-pairb200.json](certs/fhnw-schedule-pairb200.json) |
| `fhnw-schedule-paira100` | 5,150 / 10,000 | 73 / 100 | **`-15.113116512593402`** | 23 | `6.66e-15` | [fhnw-schedule-paira100.json](certs/fhnw-schedule-paira100.json) |

**Note on `fhnw-schedule-paira100`:** The official MIPLIB `v38` incumbent (`-15.1131226682367` in `paira100/3/v3.sol`) contains an `8.064e-6` integrality violation (including `C4 = 5.406e-6`, `C10 = 5.406e-6`), which passes MIPLIB's `1e-5` solution-checker tolerance and shifts the reported objective by `-6.156e-6` below the true exact integer optimum `-15.113116512593402`.

## Verification

Run the standalone Python verifier (requires `numpy` and `scipy`):

```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` validates `SHA256SUMS`, loads the five compact extracted instance/schedule certificates from [certs/](certs/), verifies the common due-date property ($`\max |d_i + p_i - 1.0| \le 10^{-12}`$), verifies primal schedule feasibility, re-solves the exact $O(N)$-variable ERD-MIP via HiGHS (`scipy.optimize.milp`, `mip_rel_gap = 0.0`) at both exact $D$ and relaxed $`D + 10^{-7}`$ to confirm identical primal and dual bounds, and rejects `6/6` planted negative controls.
