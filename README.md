# Verified Math & Quantum Compilation Results

Twenty-seven self-contained folders of explicit constructions, counterexamples, infinite theorems, and certificates with standalone exact verifiers. Core verifiers run locally with Python 3 standard library (`numpy` for `22`, `gcc`/`g++` for `06`, `07`, `11`, `16`, `18`; optional `python-flint` unlocks full Arb interval replay on `22`, `24`–`27`).

> Results were discovered by an autonomous multi-node AI + HPC verification pipeline (Claude Opus 5.5 synthesis paired with independent zero-shared-code adversarial auditors, planted negative controls, and parallel C++/Kissat/CaDiCaL/Arb compute engines).

## Results

| # | Problem | Prior Published Bound | Result | Status | Folder |
|---|---|---|---|---|---|
| 1 | Cap-set capacity (`Λ`) | `2.2292064681` (Lu, arXiv:2611.30110v1) | `Λ > 2.2296357841` | Merged on Tao's table (`teorth/optimizationproblems` PR #406, `*`) | `01-capset-capacity/` |
| 2 | Erdős–Gyárfás `f(6)` | `32,640` (Garcia, arXiv:2609.04686 Thm 5.1) | `f(6) <= 8,692` (3.76× smaller) | Standalone certificate | `02-erdos-gyarfas-f6/` |
| 3 | Erdős #11 / Harman–Paquin Conj. 2 (`p ≡ 7 mod 36`, `a <= 5`) | Open conjecture (arXiv:2610.07214) | 27 prime counterexamples in `[10^8, 10^10)`, min `189,954,151` | Standalone certificate | `03-erdos-11-counterexamples/` |
| 4 | Vandaele `GF(2^5)` multiplier T-count | `49` T-gates (arXiv:2603.29894, V branch) | `47` T-gates | Standalone certificate | `04-quantum-gf25-tcount/` |
| 5 | Schur number `S(8)` | `5,372` (arXiv:2610.31362, Cor. 2) | `S(8) >= 5,382` (and `S(6) >= 538`) | Standalone certificate | `05-schur-S8/` |
| 6 | Hales–Jewett `HJ(t,2)` | `2,079,072` / `4,363,244` / `8,525,262` (`t=16,17,18`) | `HJ(16,2) >= 5,652,650`, `HJ(17,2) >= 11,766,218`, `HJ(18,2) >= 23,646,674` | Merged upstream (`ysmouhib/hj-vdw-reproducibility`, `bd4fcce6`) | `06-hales-jewett/` |
| 7 | BGW remainder constant `C_16` (Tao row 16a) | `[2.1562247706, 2.1562256466]` (2026-11-28 snapshot) | `2.1562254808 <= C_16 <= 2.1562255970` (7.54× narrower) | Superseded by newer 18-digit bounds | `07-bgw-constant-tao16/` |
| 8 | Binary m-sequence degree discrepancy (`d_k`) | `d_k <= 1` on tested `k` (Pääkkönen, arXiv:2611.15635v1) | `d_13 = 1.008359` (`747562/8191`), `d_15 = 1.072272` (`6360139/32767`) | Refutes finite-`k` `d_k <= 1` envelope | `08-mseq-degree-discrepancy/` |
| 9 | Behrend constant `C` (side-tower, `r_3(N)`) | `2.60685` (Elsholtz–Roth, arXiv:2611.40206 Thm 1.1) | `C <= 2.589051945` (`λ = 279728907/500000000`) | Standalone certificate | `09-behrend-3ap-constant/` |
| 10 | van der Waerden `W(r,3)`, `r = 13..17, 19, 20` | `2389` / `2461` / `2820` / `3237` / `3620` (arXiv:2611.41715, 2611.22205); `6987` / `7167` (recurrence) | `W(13,3) > 2393`, `W(14,3) > 2716`, `W(15,3) > 2960`, `W(16,3) > 3798`, `W(17,3) > 4040`, `W(19,3) > 7071`, `W(20,3) > 7318` | Standalone certificates | `10-vdw-3ap-colorings/` |
| 11 | Graham rearrangement conjecture for `Z_p^*` | `p <= 53` (Cameron–Lyons gluing method) | Every odd prime `p <= 61`; `p = 59, 61` new | Standalone certificate | `11-graham-rearrangement-p61/` |
| 12 | Reducible lifting sets in `F_p^d` | rate `6.105` in `F_11^n` (Elsholtz–Roth); `6` (Elsholtz–Klahn–Lipnik, arXiv:2211.02588) | `F_7^3 = 86` (rate `4.414005`), `F_11^2 = 44` (rate `6.633250`) | Standalone certificate | `12-fp-reducible-lifting-sets/` |
| 13 | No-three-in-line `a(n)` in the 3D grid | `a(11) >= 164` (OEIS A399138; Kudriashov, arXiv:2609.25133) | `a(12) >= 194`, `a(13) >= 222`, `a(14) >= 248`, `a(15) >= 278`, `a(16) >= 308`, `a(17) >= 344`, `a(18) >= 380`, `a(20) >= 452` | Standalone lower-bound witnesses | `13-no-three-in-line-3d/` |
| 14 | Berkovich–Dhar Conj. 1.5 (mod 7) | Conjecture: `d_{7m+6}(n), d_{7m+1}(n) <= 0` | False: `d_41(2) = d_43(2) = +1` | Standalone counterexample | `14-berkovich-dhar-counterexample/` |
| 15 | Stanley Jucys–Murphy SNF Conj. 7.4 & Remark | Open Conj. 7.4 & eigenvalue-product remark (`arXiv:1602.00166`, MO `#484782`) | Refuted across infinite families on EVERY lattice (all odd `n>=7` for `(n-2,2)`, hooks, 2-corner shapes) + compiled paper PDF | Self-contained proof + exact checks | `15-stanley-jucys-murphy-snf/` |
| 16 | 2D No-three-in-line constant `C_98` (Tao row 98a) | `6120099/4000000 = 1.53002475*` (`[D2026]`, 6 Dec 2026) | `C_98 >= 22100911/14400000 = 1.534785486...` (`+4.761e-3`) | PR `#571` submitted | `16-no-three-in-line-2d-c98/` |
| 17 | Behrend constant `C` (apex-notch, Tao row 4c) | `2.60685` (`arXiv:2611.40206`); `2.589051945` (`09/`) | `C <= 2.5857265253` (`λ = 28014629/50000000`, `25` Lean 4 theorems, `0 sorry`) | PR `#572` submitted | `17-behrend-apex-notch-25857/` |
| 18 | Reciprocal Fourier constant `C_97 = 1/C^+(4)` (Tao row 97a) | `10000/11753 = 0.8508465923*` (`[Lin2026]`, 5 Dec 2026) | `C_97 >= 250000/293791 = 0.850945059583...` (`+9.85e-5`) | Standalone certificate | `18-fourier-extremal-c97/` |
| 19 | Shannon capacity `Theta(C_7)` (Tao row 9a) | `3.258840743626256307481363428131` (`[SparksC72026]`, `PR #562`) | `Theta(C_7) >= 3.258840745092082977342885526311` (`+1.466e-9`) | PR `#573` submitted | `19-shannon-capacity-c7/` |
| 20 | Erdős discrepancy `C = 3`, `a(3)` (OEIS A237695) | `130,000` (Konev–Lisitsa, AIJ 2015) | **`a(3) >= 168,250`** (`+38,250` / `+29.42%`) | Dual-verified witness | `20-erdos-discrepancy-c3/` |
| 21 | Lonely Runner `K=18`, `p=37`, `l=19` (`M=703`) | `|Z| <= 3` orbits open (`56` orbits / `987` zero-sets) | Complete `|Z| <= 3` elimination (`46/46`, `9/9`, `1/1`, `0` survivors) | Exhaustive split certificate bundle | `21-lonely-runner-p37-m703/` |
| 22 | Stanley Conj. 7.4 `Theorem R` & Grinberg `Z`-GT Saturation | `k=3, p=2` (`clank-lab`); Grinberg `Z`-GT `n<=6` (`MO #497831`) | **`Theorem R`:** fails for all odd primes `p`, `k=p+1`, any `mu` (`2 <= mu_1 <= p-1`), `n >= p+2r`; **Grinberg `n=7,8`** proved saturated for every prime | Independently audited theorems & exact certificates | `22-stanley-snf-theorem-r-and-grinberg-gt/` |
| 23 | Romanoff's constant `C_45` (Tao row 45a) | `0.489439341500339*` (`[S2026b]`, 60 primes) | **`C_45 < 0.48935506`** (`6,656` primes, `-8.428e-5` = **54×** prior jump) via general Jensen fractional-prime lemma | Independently audited certificate (`r4`) | `23-romanoff-constant-c45/` |
| 24 | Positive sign uncertainty `C_93a` (Tao row 93a) | `0.303490059061597222*` (`[BCK2026]`) | **`C_93a <= 0.303489385320355195`** (`-6.737e-7`) via Arb `T0=40` ripple-zone LP | Independently audited certificate (`r4`) | `24-sign-uncertainty-c93/` |
| 25 | Brun's constant `C_81a` (Tao row 81a) | `2.28105*` (`[Rex2026]`, certified `2.2810409776`) | **`B < 2.28103`** (`2.28102975`, Route A) / **`B < 2.281025`** (`2.28102439`, Route B) | Independently audited Arb tail bound | `25-brun-constant-c81/` |
| 26 | Zhang–Zagier height `C_82a` (Tao row 82a) | `0.2518731*` (`[Son2026b]`, certified `0.251873024`) | **`C_82a <= 0.2518728823720683`** (`-2.18e-7` vs table, `-1.42e-7` vs certified) | Independently audited Doche certificate | `26-zhang-zagier-c82/` |
| 27 | Schur–Siegel–Smyth trace `C_86a` (Tao row 86a) | `1.80222466706*` (`[FS2026]`) | **`C_86 >= 180222466721/100000000000 = 1.80222466721`** (`+1.5e-10`) | Independently audited Smyth certificate | `27-smyth-trace-c86/` |

## Usage

Run all twenty-seven verifiers from the repository root:

```bash
bash verify_all.sh
```

To verify a single result or check file integrity:

```bash
cd 23-romanoff-constant-c45 && python3 verify.py
sha256sum -c SHA256.txt
```

## Verification Notes

- All verifiers use relative paths and require zero network access.
- Folders `04` through `27` include negative controls (corrupted witnesses/claims that must fail loudly).
- Folder `23` omits the 44 MB third-party `[S2026b]` base histogram (`hist60.txt.gz`, SHA-256 `faeb3840...`) from git; `verify.py` verifies all 6,656 primes, exact `ord_q(2)` values, brute-force Jensen inequalities, and 6 negative controls offline, and automatically triggers full histogram replay if `dl/hist60.txt.gz` + `numpy` are present.
- Folders `22` and `24`–`27` run exact rational/`Fraction`/schema/rank checks + negative controls cleanly without `python-flint`, and automatically run full Arb/FLINT interval verification (`verify_win.py`) when `python-flint` is installed.

## Folder Index

| Folder | Claim | Approx. Runtime |
|---|---|---|
| `01-capset-capacity/` | `Λ > 2.2296357841` via 3-link exact certificate chain | ~6 min |
| `02-erdos-gyarfas-f6/` | Cubic graph on 8,692 vertices with no 4/8/16/32/64-cycle | ~20 s |
| `03-erdos-11-counterexamples/` | 27 primes refuting bounded-exponent Conjecture 2 (`a <= 5`) | < 0.1 s |
| `04-quantum-gf25-tcount/` | 47-T phase-polynomial matrix matching Vandaele `GF(2^5)` tensor | < 1 s |
| `05-schur-S8/` | 8-colouring of `[1, 5382]` with no monochromatic `x + y = z` | < 0.1 s |
| `06-hales-jewett/` | Three Rabung coset certificates for `HJ(16,2)`, `HJ(17,2)`, `HJ(18,2)` | ~4 s |
| `07-bgw-constant-tao16/` | Certified bracket for `C_16` (lower sums + 55-box dual cover) | ~40 s |
| `08-mseq-degree-discrepancy/` | Exact `k=13, 15` binary m-sequence witnesses with `Delta(r) > 2^(k/2)` | ~1 s |
| `09-behrend-3ap-constant/` | Depth-1 side-tower certificate for `C <= 2.589051945` | ~4 s |
| `10-vdw-3ap-colorings/` | Seven explicit `r`-colourings with `W(r,3) > N` (`r = 13..17, 19, 20`) | ~0.3 s |
| `11-graham-rearrangement-p61/` | `FL(p)` certificates for every odd prime `p <= 61` | ~10 s |
| `12-fp-reducible-lifting-sets/` | Reducible sets `F_7^3 = 86` (rate `4.414005`), `F_11^2 = 44` (rate `6.633250`) | ~0.25 s |
| `13-no-three-in-line-3d/` | No-three-in-line witnesses for `n = 12..18, 20` (up to `452` points) | ~0.2 s |
| `14-berkovich-dhar-counterexample/` | `d_41(2) = d_43(2) = +1`, refuting Conjecture 1.5 as printed | ~0.03 s |
| `15-stanley-jucys-murphy-snf/` | All-lattice odd-`n` `(n-2,2)`, hook, and 2-corner SNF refutations (`arXiv:1602.00166`) | ~7 s |
| `16-no-three-in-line-2d-c98/` | 2D no-three-in-line `C_98 >= 22100911/14400000 = 1.534785486...` (`24x24` `int128` cover) | ~40 s |
| `17-behrend-apex-notch-25857/` | Behrend `C <= 2.5857265253` (`25` Lean 4 theorems, exact Fraction replay + `17/17` controls) | ~6 s |
| `18-fourier-extremal-c97/` | Reciprocal Fourier constant `C_97 >= 250000/293791 = 0.850945059583...` (`N=2^21` cover) | ~4 s |
| `19-shannon-capacity-c7/` | Shannon capacity `Theta(C_7) >= 3.258840745092082977342885526311` (`700D` DAG) | ~3 s |
| `20-erdos-discrepancy-c3/` | Erdős discrepancy `C = 3` sequence `a(3) >= 168,250` (dual verifier + `5/5` controls) | ~0.25 s |
| `21-lonely-runner-p37-m703/` | Lonely Runner `K=18, p=37, l=19` complete `|Z| <= 3` orbit closure (`46/46, 9/9, 1/1`) | ~0.1 s |
| `22-stanley-snf-theorem-r-and-grinberg-gt/` | Stanley `Theorem R` (`(m,mu)`, all odd `p`), `Theorem G21`/`N`, Grinberg `Z`-GT `n=7,8` | ~28 s |
| `23-romanoff-constant-c45/` | Romanoff `C_45 < 0.48935506` (`6,656` primes, generalized Jensen lemma + `6/6` controls) | ~3 s |
| `24-sign-uncertainty-c93/` | Sign uncertainty `C_93a <= 0.303489385320355195` (`T0=40` Arb LP + `5/5` controls) | < 0.1 s |
| `25-brun-constant-c81/` | Brun's constant `B < 2.28103` (Route A) / `B < 2.281025` (Route B) (`16` slices + `5/5` controls) | < 0.1 s |
| `26-zhang-zagier-c82/` | Zhang–Zagier `C_82a <= 0.2518728823720683` (Doche H1/H2 + `5/5` controls) | < 0.1 s |
| `27-smyth-trace-c86/` | Smyth trace `C_86 >= 1.80222466721` (Layer A exact Fraction + `5/5` controls) | ~0.3 s |
