# 17 — Behrend 3-AP Constant $C \le 2.5857265253$ (Apex-Shifted Notch + Lean 4 Core)

Upgrades folder `09-behrend-3ap-constant/` (`C <= 2.589051945`) to **$C \le 2.5857265253$** ($\lambda = 28014629/50000000 = 0.56029258$) for Tao `optimizationproblems` Row `4c` (table sits at `2.66654 (2.650989*)`; Elsholtz–Roth `arXiv:2611.40206` sits at `2.60685`).

## Rigor & Scope
- **Discrete algebraic & potential core formalized in Lean 4**: `BehrendCore.lean` and `BehrendPotential.lean` (`25` theorems, **0 `sorry`**, **0 `native_decide`**, standard axioms `[propext, Classical.choice, Quot.sound]` only — see `LEAN_AXIOMS.txt`).
- **Complete proof writeup**: `PROOF_COMPLETE.md` (Theorems `B`, `P`, `N2`, `NP2` with depth-2 side-tower induction).
- **Exact rational certificate replay**: `cert_apex_k2_n96000.json` (`16,384`-bin apex-notch schedule) and `cert_apex_k2_n48000.json` verified with pure Python `Fraction` arithmetic (no floating point on the certified decision path).
- **Caveat**: Measure-theoretic and Green–Wolf pigeonhole tower reductions remain prose-checked in `PROOF_COMPLETE.md`, and the bound is conditional on the framework of `arXiv:2611.40206`.

## Verification
```bash
python3 verify.py
```
Verifies both `cert_apex_k2_n96000.json` (`C <= 2.5857265252458 < 2.5857265253`) and `cert_apex_k2_n48000.json`, then runs `run_controls.py` (`3` positive controls + `14` negative controls = `17/17` matched).
