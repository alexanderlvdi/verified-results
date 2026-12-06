# AUDIT — tao_93a_sign_uncertainty round 4 (independent auditor)

Claim: C_93a <= U = 60697877064071039/2e17 = 0.303489385320355195 (BCK record 0.303490059061597222).

## Main verification (own code: audit_verify.py, no code shared with verify_win.py)
```
== main check of ../cert.json
  PASS tc equals BCK Lean cutoff 1906884279970892581/1000000000000000000
  PASS g has 48 modes on L_{2k} (each self-Fourier, +1 eigenvalue)
  PASS ordering 0 < t1 < T0, T0 >= tc (t1=1.906880046729820, T0=40.0)
  PASS F(0) < 0 exact rational (F(0) = -9.618925e-08)
  PASS F(t1) > 0 (Arb recurrence 24000 bits: [5.22475e-12 +/- 3.44e-20])
  PASS t1/(2pi) = [0.3034893853203551942457610 +/- 1.68e-26] < U = 0.303489385320355187 (rigorous)
  PASS U < BCK 0.303490059061597206 (gap 6.7374e-07)
  PASS D > 0 on [T0, inf): exact Descartes/VCA subdivision, D(T0) = 1.0144e+02 (0.2s)
    [1.906880,2.6000] ok=True cells=149 minLB(F)=4.216529727173617e-12 prec=855 tail=7.41e-201 fail_at=None 46.9s
    [2.600000,3.5000] ok=True cells=128 minLB(F)=8.814088494887355e-07 prec=950 tail=2.93e-186 fail_at=None 31.2s
    [3.500000,5.0000] ok=True cells=150 minLB(F)=2.3889314838673533e-06 prec=1085 tail=1.21e-137 fail_at=None 25.2s
    [5.000000,7.0000] ok=True cells=218 minLB(F)=2.648665138493562e-07 prec=1237 tail=3.28e-121 fail_at=None 21.9s
    [7.000000,9.5000] ok=True cells=61 minLB(F)=12.19440655838011 prec=1398 tail=1.14e-111 fail_at=None 20.5s
    [9.500000,12.5000] ok=True cells=63 minLB(F)=704.792596137042 prec=1565 tail=6.47e-106 fail_at=None 19.6s
    [12.500000,16.0000] ok=True cells=64 minLB(F)=4161.873275469445 prec=1737 tail=8.00e-102 fail_at=None 18.2s
    [16.000000,20.0000] ok=True cells=64 minLB(F)=19793.584097856325 prec=1911 tail=1.04e-98 fail_at=None 18.0s
    [20.000000,25.0000] ok=True cells=72 minLB(F)=126527.94472257096 prec=2106 tail=3.75e-82 fail_at=None 17.8s
    [25.000000,31.0000] ok=True cells=145 minLB(F)=0.7362627305629591 prec=2316 tail=7.94e-71 fail_at=None 17.3s
    [31.000000,40.0000] ok=True cells=220 minLB(F)=11.007594908565023 prec=2595 tail=4.25e-29 fail_at=None 17.1s
  PASS F > 0 on [t1, T0] (own Arb Taylor models, 72.3s)
MAIN: VALID  (79.0s)
```

Wall time: 79.0 s (`timeout 180 nice -n 10 python3 -u audit_verify.py ../cert.json`, 4 workers, load ~5–6).

### What audit_verify.py checks (written from the definitions, not from verify_win.py)
- Witness: f(x) = F(2πx²)e^{-πx²}, with F = Σ_k (c_k + g_k) L_{2k}^{(-1/2)}. Each term is a Hermite function H_{4k}(√(2π)x)e^{-πx²} up to a constant, so it has Fourier eigenvalue (-i)^{4k} = +1. Hence f is self-Fourier, f̂(0) = f(0), and A(f)A(f̂) = A(f)² ≤ t1/(2π).
- BCK witness: SHA-256 is ae71adf6…13a8. **I downloaded it independently from github.com/Hallllllll/bck-sign-uncertainty-1d-lean4 at tag v1.0.0, and it is byte-identical.** The repo README states the Lean theorem: P(2πx²)e^{-πx²} with 8193 even Laguerre modes is nonnegative for t ≥ t* = 1906884279970892581/10^18. This equals cert `base_cutoff_tc`.
- F(0) < 0: exact rational arithmetic, using L_n^{(-1/2)}(0) = binom(n−1/2, n). Result: F(0) = −9.6189e-8.
- F(t1) > 0: three-term Laguerre recurrence in Arb at 24000 bits. This is an independent evaluation path, not the monomial form. Result: F(t1) = 5.22475e-12 ± 3.4e-20.
- t1/(2π) < U: rigorous Arb ball. t1/(2π) = 0.30348938532035519424…, and U = 0.303489385320355195 is exact. U < BCK by 6.737e-7.
- D = Σ g_k L_{2k} > 0 on [40, ∞): D is computed as an exact fmpq polynomial. The check uses Descartes/Vincent–Collins–Akritas subdivision on [40, B], plus all-positive coefficients of D(B+s). This differs from the solver's FLINT complex root isolation; my first run used an exact Sturm sequence and also found 0 roots. On [40, ∞), F = P + D > 0 by the BCK Lean theorem, since 40 ≥ t*.
- F > 0 on [t1, 40]:
  - I compute the monomial form via the Γ-ratio convolution A_m = (−1)^m/Γ(m+½) Σ_n W_n Γ(n+½)/(n−m)!, in Arb at 2595 bits.
  - For each of 11 intervals I compute the full Taylor expansion at the centre with a second convolution.
  - I truncate at degree 320. The explicit tail Σ_{j>320}|q_j|H^j is summed over all 16385 coefficients and is at most 4e-29.
  - There are ⌈ωH⌉ cells per interval (ω = √(N/t)). For each cell I re-expand, truncate to degree 60 with an explicit tail, and recursively bisect (degree ≤ 24 plus tail) until q0 − Σ_{j≥1}|q_j|r^j − tail > 0.
  - All intervals are certified. The smallest certified lower bound of F is 4.2e-12, attained next to t1.

## Negative controls (audit_controls.py; all must be rejected)
```
NC1 tampered BCK c_100 (SHA): REJECTED -- BCK SHA mismatch
NC2 c_0 += 1e-4 (math): REJECTED -- F(0) = 9.9904e-05
NC3 t1 - 1e-10: REJECTED -- F = [-5.2195e-9 +/- 1.01e-14]
NC4 U - 1e-18: REJECTED -- U=151744692660177597/500000000000000000
NC5 g_47 negated (tail): REJECTED -- Descartes tail check
NC6 T0 = 3 (off zone): REJECTED -- Descartes tail check
   (monomial conversion 4.9s)
NC7 zone [t1-1e-9, 2.6]: REJECTED -- F(t1-1e-9)=[-5.224e-8 +/- 1.93e-12]; zone ok=False fail_at=1.917381863218762
   grid min of F on [5,7] ~ [2.07087e-5 +/- 3.78e-12] at t=5.292000; plant eps=[2.07294e-5 +/- 1.25e-11]
NC8 planted dip F - eps on [5,7]: REJECTED -- F_bad(tmin)<0 confirmed; zone ok=False fail_at=5.293103448275862
POSITIVE CONTROL true F on [5,7]: zone ok=True (must be True)
ALL NEGATIVE CONTROLS REJECTED: True  (8 controls, 91.1s)
```

- Controls wall time: 91 s. NC7 and NC8 exercise the zone checker itself.
  - NC7 starts the zone 1e-9 below t1, where the recurrence confirms F = −5.2e-8.
  - NC8 plants a genuine dip, F − ε with ε = 2.0729e-5. The recurrence confirms F − ε < 0 at t ≈ 5.292, and only the zone checker sees it.
- Positive control: the true F on [5, 7] still passes.
- **Timing caveat:** main (79 s) plus controls (91 s) is about 170 s. That exceeds the 120 s design target, but every command finished within its `timeout 180`. The overrun comes from the auditor controls, which recompute the monomial form 3 times. It does not affect validity.

## Priority / literature
- **Live record (teorth/optimizationproblems 93a.md, fetched by the solver at src/93a.md):** the best upper bound is C_93a ≤ 0.303490059061597222 [BCK2026, Lean, Zenodo 10.5281/zenodo.24581721]. Before that it was 0.30349081 [Tomar 2026].
- **Our result:** the certified U = 0.303489385320355195 is 6.737e-7 below the BCK record. It is therefore below the published table record, not merely below a local baseline.
- **WebSearch** (3 queries: sign uncertainty, A_+(1), dimension one bounds) found:
  - Gonçalves–Oliveira e Silva–Ramos (arXiv 2003.10765)
  - Cohn–Gonçalves and related papers (arXiv 2210.01684, 2505.15994, 2611.08224)
  - Lee (arXiv 2608.15415), which covers d ≡ 0 mod 4 only
  - NeuralCert (arXiv 2609.30296), which cites A_+(1) ≤ 0.572990, i.e. squared ≈ 0.3283 (weaker)
- **None** of these gives a published d = 1 upper bound below 0.303490059. I found no prior result beating this U.
- The rounds 1–3 improvements were never merged upstream, so the comparison is against the live table.

## Caveats / dependencies
- The tail [40, ∞) relies on BCK's Lean theorem (P ≥ 0 for t ≥ t*), as an external published result. I confirmed the witness bytes and cutoff against the public repo; I did not re-run Lean.
- I rely on python-flint 0.9.0 Arb ball arithmetic. The solver uses the same library, but none of its code.
- The result is not peer reviewed. "Beats the record" means it beats the live optimizationproblems table entry (BCK 2026).

## Conclusion
- I independently reproduced every condition of the bound C_93a ≤ t1/(2π) ≤ U = 0.303489385320355195 < 0.303490059061597222 (BCK).
- All 8 planted negative controls were rejected, and the positive control passed.

AUDIT_VERDICT: PROMOTE
