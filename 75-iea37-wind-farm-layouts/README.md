# Improved IEA Wind Task 37 Wind Farm Layouts (Case Study 4 & Case Study 1)

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

We present four strictly feasible, improved wind farm layouts for the **IEA Wind Task 37** benchmark suite under the official Bastankhah–Porté-Agel Gaussian wake model:

1. **Case Study 4 (Borssele III & IV, $N = 81$):** Five concave offshore boundary polygons, 10 MW turbines ($D = 198$ m, minimum spacing $2D = 396$ m), 360-direction wind rose. Achieves **2,914.908120 GWh** (`15.424978%` wake loss), strictly exceeding the DEBO benchmark (`2,913.220604 GWh`, `15.47394%` wake loss) of Thomas et al. (*Wind Energy Science* **8**, 865–891, 2023) by `+1.687516 GWh`.
2. **Case Study 1 Triple Sweep ($N \in \{64, 36, 16\}$):** Circular boundaries ($R \in \{3000, 2000, 1300\}$ m), 3.35 MW turbines ($D = 130$ m, minimum spacing $2D = 260$ m), 16-direction wind rose. All three layouts strictly satisfy $`\max_i \|x_i\|_2 \le R`$ and strictly exceed every submission in the official IEA37 CS1 repository (both strictly feasible and slightly boundary-violating submissions).

| Case Study | Turbines $N$ | Prior Best (Feasible / Any) | New AEP (GWh) | Wake Loss | Min Spacing (Req.) | Boundary Margin / Max $r$ | Certificate |
|---|---:|---:|---:|---:|---:|---:|---|
| CS4 Borssele | 81 | 2,913.220604 GWh (DEBO) | **2,914.908120** | `15.424978%` | `431.69 m` ($\ge 396$ m) | `+0.000788 m` inward | [iea37-opt4-record-2914.91.yaml](certs/iea37-opt4-record-2914.91.yaml) |
| CS1 Circular | 64 | 1,480.851 / 1,526.475 GWh | **1,560.164675** | `16.93051%` | `581.61 m` ($\ge 260$ m) | `2999.998 m` ($\le 3000$ m) | [iea37-cs1-n64-record.yaml](certs/iea37-cs1-n64-record.yaml) |
| CS1 Circular | 36 | 851.632 / 882.383 GWh | **885.182464** | `16.21208%` | `601.12 m` ($\ge 260$ m) | `1999.998 m` ($\le 2000$ m) | [iea37-cs1-n36-record.yaml](certs/iea37-cs1-n36-record.yaml) |
| CS1 Circular | 16 | 414.141 / 421.562 GWh | **423.170107** | `9.87483%` | `622.82 m` ($\ge 260$ m) | `1299.998 m` ($\le 1300$ m) | [iea37-cs1-n16-record.yaml](certs/iea37-cs1-n16-record.yaml) |

For CS4, the 81 turbines are distributed across the five Borssele regions as `IIIa: 29, IIIb: 10, IVa: 16, IVb: 12, IVc: 14`. All official IEA37 YAML turbine, wind-rose, and boundary specification files (`iea37-10mw.yaml`, `iea37-boundary-cs4.yaml`, `iea37-windrose-cs4.yaml`, `iea37-335mw.yaml`, `iea37-windrose.yaml`) are bundled in [certs/](certs/) so verification runs 100% offline.

## Verification

Run the standalone offline Python verifier (requires `numpy` only; no PyYAML needed):

```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` validates `SHA256SUMS`, evaluates exact Bastankhah–Porté-Agel AEP from scratch for all four layouts (matching the official IEA37 `iea37-aepcalc.py` CLI to relative difference $`< 3 \times 10^{-12}`$), checks concave 5-polygon membership by both even-odd ray-casting and winding-number algorithms (zero disagreements), checks circular boundaries and all-pairs $\ge 2D$ spacing, and rejects `12/12` planted negative controls (6 for CS4 and 6 for CS1).
