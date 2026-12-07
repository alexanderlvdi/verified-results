# Verified Math & Quantum Compilation Results

Sixty-two self-contained folders of explicit constructions, counterexamples, infinite theorems, preprints, and certificates with standalone exact verifiers. Core verifiers run locally with Python 3 standard library (`numpy` for `22`, `31`, `32`, `35`, `40`, `41`, `42`, `43`, `47`, `51`, `52`, `55`, `56`, `57`, `62`; `python-sat` for `32`, `35`, `37`, `40`, `42`, `45`, `46`, `47`, `49`, `50`, `54`, `56`, `57`, `58`, `61`; `gcc`/`g++` for `06`, `07`, `11`, `16`, `18`, `31`, `34`, `36`, `39`, `40`, `42`, `47`, `48`, `49`, `53`, `55`, `56`, `57`, `59`, `60`; optional `python-flint` unlocks full Arb interval replay on `22`, `24`–`27`).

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
| 20 | Erdős discrepancy `C = 3`, `a(3)` (OEIS A237695) | `130,000` (Konev–Lisitsa, AIJ 2015) | **`a(3) >= 169,650`** (`+39,650` / `+30.50%`) | Dual-verified witness | `20-erdos-discrepancy-c3/` |
| 21 | Lonely Runner `K=18`, `p=37`, `l=19` (`M=703`) | `|Z| <= 3` orbits open (`56` orbits / `987` zero-sets) | Complete `|Z| <= 3` elimination (`46/46`, `9/9`, `1/1`, `0` survivors) | Exhaustive split certificate bundle | `21-lonely-runner-p37-m703/` |
| 22 | Stanley Conj. 7.4 `Theorem R/P/R2/R-(2p-1)` & Grinberg `Z`-GT Saturation | `k=3, p=2` (`clank-lab`); Grinberg `Z`-GT `n<=6` (`MO #497831`) | **Four infinite lattice-independent Conj. 7.4 theorem families** + **Grinberg `n=7,8,9`** (`|d_9|` 565 digits) proved saturated for every prime | 9-page PDF preprint, MO #497831 draft & audited certs | `22-stanley-snf-theorem-r-and-grinberg-gt/` |
| 23 | Romanoff's constant `C_45` (Tao row 45a) | `0.489439341500339*` (`[S2026b]`, 60 primes) | **`C_45 < 0.48935468`** (`21,270` primes, `999` orbit groups, `-8.467e-5`) via translation-orbit joint Jensen lemma | Independently audited certificate (`r8`) | `23-romanoff-constant-c45/` |
| 24 | Positive sign uncertainty `C_93a` (Tao row 93a) | `0.303490059061597222*` (`[BCK2026]`) | **`C_93a <= 60697561264267627/200000000000000000 = 0.303487806321338135`** (`-2.2527e-6`) via Arb Taylor-shift LP (`K=56`, `T0=440`) | Independently audited certificate (`r7`) | `24-sign-uncertainty-c93/` |
| 25 | Brun's constant `C_81a` (Tao row 81a) | `2.28105*` (`[Rex2026]`, certified `2.2810409776`) | **`B < 2.2810294`** (Route A) / **`B < 2.2810243`** (Route B) | Independently audited Arb tail bound (`r2`) | `25-brun-constant-c81/` |
| 26 | Zhang–Zagier height `C_82a` (Tao row 82a) | `0.24983225*` (`[Son2026a]`) / `0.2518731*` (`[Son2026b]`) | **`0.249832329 <= C_82a <= 0.2518728823720683`** (`+7.9e-8` LB, `-2.18e-7` UB) | Independently audited Smyth LB (`r4`) + Doche UB (`r1`) | `26-zhang-zagier-c82/` |
| 27 | Schur–Siegel–Smyth trace `C_86a` (Tao row 86a) | `1.80222466706*` (`[FS2026]`) | **`C_86 >= 3604449361/2000000000 = 1.8022246805`** (`+1.344e-8`) | Independently audited Smyth certificate (`r5`) | `27-smyth-trace-c86/` |
| 28 | Hypercube Turán `ex(Q_7, C_4)` (Erdős #86, `n = 7`) | `ex(Q_7, C_4) >= 304` (Minamoto `arXiv:2603.29127`; exact upper bound open) | **`ex(Q_7, C_4) = 304`** (`Q_2..Q_6` completeness, `c<=42` + `(131,131)` + `45,388/45,388` SAT closure) | 4-page PDF preprint & zero-shared-code adversarial audit | `28-ex-q7-c4-304/` |
| 29 | Generalized Romanoff `{p + b^k}` (`b = 2, 3, 5, 6, 7, 10`) | Elementary sieve ceilings (`b >= 3`: no prior explicit UBs known) | **`b=2 < 0.48935474`**, **`b=3 < 0.333249`**, **`b=5 < 0.373518`**, **`b=6 < 0.262469`**, **`b=7 < 0.284773`**, **`b=10 < 0.257057`** | 3-page PDF preprint & zero-shared-code adversarial audit (`7/7` certs, `58/58` controls) | `29-generalized-romanoff-multi-base/` |
| 30 | Ancilla-free `GF(2^m)` quantum multipliers (`m = 8, 11..16, 32, 64`) | `123..3,729` T (`arXiv:2603.29894v2` Table 1 / ATQ / FastTODD) | **`113`** (`m=8`), **`183`** (`11`), **`195`** (`12`), **`221`** (`13`), **`239`** (`14`), **`253`** (`15`), **`273`** (`16`), **`585`** (`32`), **`1,454`** (`64`) + `F_2[x]/(x^2)=15` | 5-page PDF preprint, OpenQASM circuits & `13/13` controls | `30-quantum-gf2m-tcount/` |
| 31 | Quantum crypto T-count (`GF(2^128)`, `GF(2^163)`, unitary AES S-box) | `11,545` / `4,704` (`2^128`); `14,420+` (`2^163`); `256` / `364` (unitary AES S-box) | **`GF(2^128) = 3,223` T**, **`GF(2^163) = 4,252` T**, **0-meas unitary AES S-box `30q = 187` T / `25q = 193` T** | 4-page PDF preprint, OpenQASM circuits & `9/9` controls | `31-quantum-aes-and-nist-crypto/` |
| 32 | Weight-8 CSS qLDPC codes (`w = 8`, col wt `4`) | `2BGA-codes` / `bicycle-race` / ATB (`arXiv:2606.17268`) Pareto frontier | **`[[108, 16, 9]]`** (`12.00`), **`[[112, 18, 10]]`** (`16.07`), **`[[128, 22, 10]]`** (`17.19`) globally Pareto-undominated for `w<=8` | 4-page PDF preprint, exact SAT distance proofs & `7/7` controls | `32-qldpc-weight8-bb-2bga/` |
| 33 | SKINNY-128 `S_8` & `S_8^{-1}` AND-depth | `4` AND-depth (Beierle et al., CRYPTO 2016); `5` (ePrint 2023/1426) | **Optimal AND-depth `3`** (`10` AND, `31` XOR, `4` NOT) for both `S_8` and `S_8^{-1}` (`-25%` depth) | 3-page PDF preprint, `.slp` circuits & `7/7` controls | `33-skinny128-and-depth3-sbox/` |
| 34 | Measurement-assisted AES S-box (`26q/128T` & `30q/131T`) | `137q/136T/34M` (Jaques et al., EUROCRYPT 2020); `41q/164T/41M`; `45q/192T` (`arXiv:2503.06097v2`); `123q/128T` uncleaned (`arXiv:2611.41529v1`) | **`26q = 128` T (`36` meas, 0 leakage)** & **`30q = 131` T (`14` meas)** | 3-page PDF preprint, OpenQASM circuits, $`\mathbb{Z}[\omega_8]`$ proofs & `8/8` controls | `34-measurement-assisted-aes-sbox/` |
| 35 | Weight-6 CSS qLDPC codes beyond 2BGA (`w = 6`, col wt `3`) | Lee `arXiv:2610.13880v1` (`[[120,8,12]]`); Liang et al. *PRX Quantum* 2025 (`[[124,10,10]]`, `[[90,8,10]]`); ATB `arXiv:2606.17268v1` (`w=7`); Gross `[[144,12,12]]` | **`[[124, 10, 12]]`** (`11.61`, Pareto-undominated $`n \le 143`$), **3× non-2BGA `[[144, 12, 12]]`** (ties Gross), **`[[96, 8, 10]]`** (`LP-22`) | 3-page PDF preprint, exact SAT distance proofs & `7/7` controls | `35-qldpc-weight6-beyond-2bga/` |
| 36 | NIST B-233 & B-283 ancilla-free multipliers | `6,323` Tof (`>= 25,292` T, Jang et al. ePrint 2025/017) & `6,204` Tof (`24,816+` T, `arXiv:2511.20618v3`) on B-233; `8,712` Tof (`34,848+` T) on B-283 | **`GF(2^233) = 6,342` T** (`699q`, `-74.9%..-85.7%`) & **`GF(2^283) = 7,956` T** (`849q`, `-77.2%..-87.0%`, below SOTA Toffoli count) | 2-page PDF preprint, OpenQASM circuits, full cubic tensor checks & `8/8` controls | `36-quantum-nist-b233-b283-tcount/` |
| 37 | SHA-256 Boolean circuits (`#AND` & `AND-depth`) & 32b prefix adder | `22,272` AND (Goldfeder); `22,572/73` AND (Bristol); `1,519` depth @ `450k` AND (`arXiv:2006.03845`); `size=57` (`PrefixGPT`) | **`22,226` AND** (512b), **`22,520` AND** (768b, `1,607`d), **`AND-depth = 490`** (`47,128/47,896` AND), **`32b d=7` size `56`** | 2-page PDF preprint, `.slp.gz` circuits, `CaDiCaL` SAT miters & `7/7` controls | `37-sha256-boolean-mc-and-depth/` |
| 38 | AND-depth-1 quadratic 5–9-bit S-boxes (all 56 Pareto-dominating) | Bolzer–Duval–Minier (`arXiv:2601.08368v1` Tables VII, IX–XII) | **56/56 Pareto-dom.**: 5b (`-1..-8`, `8/8`), 6b (`-1..-9`, `16/16` incl. `BL_ECCZ_1`), 7b (`-1..-15`, `13/13`), 8b (`12/12`), 9b (`7/7`) | 2-page PDF preprint, 56 JSON circuits & `13/13` controls | `38-and-depth1-quadratic-sboxes/` |
| 39 | Exact MC of inverse PRIMATEs 5-bit S-box | `MC in [7, 8]` (Zhang & Huang, ePrint 2023/1721 Table 9); `[6, 10]` (Stoffelen, FSE 2016) | **Exact `MC(PRIMATEs^{-1}) = 8`** (new exhaustive `K=7` span-BFS LB `>= 8` across `66,341` spans) | 2-page PDF preprint, 8-AND circuits (`40` XOR Paar) & `10/10` controls | `39-primates-inv-exact-mc8/` |
| 40 | IBM-beating weight-6 CSS qLDPC codes (`w = 6`, col wt `3`) | IBM `[[288,12,18]]` (`13.50`, *Nature* 2024); Lee `[[288,16,16]]` (`14.22`); Liang `[[254,14,16]]` (`14.11`); ATB `[[224,12,16]]` (`13.71`) | **`[[252, 12, 18]]`** (`15.43`), **`[[270, 12, 18]]`** (`14.40`), **`[[280, 12, 18]]`** (`13.89`), **`[[288, 16, 16]]`** (`LP-33`) | 2-page PDF preprint, cluster-SAT exact proofs & `7/7` controls | `40-qldpc-ibm-beating-weight6/` |
| 41 | Ancilla-free `GF(2^6)` quantum multiplier (`T = 71`) | `77` T (AlphaTensor-Quantum & VarTodd+GigaEvo, `arXiv:2603.29894v2` Table 1 K col.); `81` T (FastTODD) | **`T = 71`** (`18` qubits, `P=0x43`, `-6` T / `-7.8%`) | 2-page PDF preprint, $`2^{18}`$-state phase proof & `8/8` controls | `41-quantum-gf26-t71/` |
| 42 | Global weight-6 CSS qLDPC record `[[280, 12, 20]]` | IBM `[[288,12,18]]` (`13.50`, *Nature* 2024); Lee `[[288,16,16]]` (`14.22`); ATB `[[280,12,16]]` (`10.97`) | **`[[280, 12, 20]]`** (`17.14`, beats IBM in all 3 params: `-8q`, `k=12`, `+2d`, `+27.0%` $`kd^2/n`$) | 2-page PDF preprint, `32,906`-leaf SAT UNSAT proof & `7/7` controls | `42-qldpc-weight6-280-12-20/` |
| 43 | Integer ($\mathbb{Z}$) & ternary (`ZT`) rank records for `<4,11,16/14/13>` & `SYRK` | `480, 429, 401` (`arXiv:2606.02480`); `39..94` DP (`arXiv:2511.10786v2`) | **`477` ($\mathbb{Z}$) / `478` (`ZT`)**, **`428` (`ZT`)**, **`399` ($\mathbb{Z}$)**, **`SYRK(5,4)=51`**, **`(6,2..9)=36,54,70,90,106,124,140,160`**, **`(7,2..3)=48,71`**, **`(8,3)=90`** | 2-page PDF preprint, exact `int64` tensor checks & `8/8` controls | `43-matmul-syrk-integer-rank/` |
| 44 | `AlphaTensor-Quantum` 60-circuit suite & $`\mathrm{GF}(2^{10})`$ T-count records | `157` (`VarTODD`, `arXiv:2603.29894v2`); `97` & `102` (`arXiv:2612.03497v1`); `196, 100, 104` (`ATQ`) | **`gf_2pow10_mult_comp1 = 153`** (`-4`), **`hamming_15_high_block8 = 95`** (`-2`), **`qcla_mod_7_block2 = 100`** (`-2`) | 3-page PDF preprint, OpenQASM 2.0 circuits & `7/7` controls | `44-quantum-atq-suite-gf210/` |
| 45 | SAT refutation of `PrefixGPT` Table 1 `(48,7)` & overlapping-DAG optimality | `PrefixGPT` Table 1 claims `94` (`Ko.`) & `98` (`Br.`) (`arXiv:2511.19472v2`); `cell_map` only (`ArithTree`) | **`cell_map(48,7) >= 102`** (UNSAT `<= 101`, **refutes `94/98`**); **`overlap_dag` `(16,5)=31`, `(24,6)=45`** | 2-page PDF preprint, `Cadical195`/`Kissat404` proofs & `6/6` controls | `45-prefixgpt-exact-sat-refutation/` |
| 46 | Triorthogonal magic-state distillation code `[[224, 32, 4]]` ($`\gamma = 1.4037`$) | `[[116, 12, 4]]` / `[[232, 24, 4]]` ($`\gamma = 1.6365`$, `arXiv:2610.06535v1` Table V pure-$`T^{\otimes k}`$, $n < 407$) | **`[[224, 32, 4]]`** ($`\gamma = 1.4037`$, **`-8q, +8k, -14.2%` $`\gamma`$**), `[[227, 29, 4]]`, `[[231, 25, 4]]` | 2-page PDF preprint, $`\binom{224}{\le 3}`$ + `Cadical153` $`d_Z=4`$ proof & `11/11` controls | `46-magic-distill-224-32-4/` |
| 47 | Global weight-6 CSS qLDPC record `[[340, 16, 20]]` | Liang `[[340,16,18]]` (`15.25`); Qian–Li `w=6` `[[336,12,20]]` (`14.29`) & `w=7` `[[288,16,18]]` (`18.00`); IBM `[[288,12,18]]` (`13.50`) | **`[[340, 16, 20]]`** ($`kd^2/n = 18.82`$, `+23.4%` vs `[[340,16,18]]`, `+39.4%` vs IBM) | 2-page PDF preprint, `16,900`-leaf `Cadical195` UNSAT proof & `7/7` controls | `47-qldpc-weight6-340-16-20/` |
| 48 | Ancilla-free NIST B-409 & B-571 quantum multipliers | `15,093`–`17,101` Tof (`>=60,372`–`68,404` T) & `26,208`–`31,171` Tof (`>=104,832` T) (`arXiv:2511.20618v3`, `ePrint 2025/017`) | **B-409 `T = 11,649`** (`-80.7%`/`-83.0%`), **B-571 `T = 16,617`** (`-84.1%`/`-90.9%`) | 2-page PDF preprint, OpenQASM 2.0 circuits & `8/8` controls | `48-quantum-nist-b409-b571-tcount/` |
| 49 | Generalized triorthogonal MSD codes at $`d_Z \in \{5, 6\}`$ | `[[102,2,5]]` / `2x[[49,1,5]]`; Haah–Hastings `[[125,3,5]]`; `[[127,5,5]]`; `[[138,2,6]]` | **`[[66,2,5]]`** (`-32T`, strongly triorth.), **`[[97,3,5]]`** (`-28T`), **`[[110,4,5]]`** (`-17T`), **`[[134,2,6]]`** (`-4T`) | 2-page PDF preprint, MITM+`Cadical195` $`d_Z`$ proofs & `7/7` controls | `49-magic-distill-d5-d6/` |
| 50 | Triorthogonal MSD code `[[244, 12, 5]]` ($`\gamma = 1.8716 < 2`$) | `[[127,5,5]]` (`2.0099`), `[[255,9,5]]` (`2.078`), `[[511,17,5]]` (`2.115`) (`arXiv:2610.06535v1` Table V) | **`[[244, 12, 5]]`** ($`\gamma = 1.8716`$, **`-11T, +3k` vs `[[255,9,5]]`**, **`-10T, +2k` vs `2x[[127,5,5]]`**) | 2-page PDF preprint, MITM+`Cadical153` $`d_Z=5`$ proof & `13/13` controls | `50-magic-distill-244-12-5/` |
| 51 | Ancilla-free $`\mathrm{GF}(2^8)`$ multiplier (`T = 107`) | `123` T (`VarTODD+GigaEvo` & `FastTODD`, `arXiv:2603.29894v2` Table 1); `113` T (folder `30`) | **`T = 107`** (`0x11b`, `-16` T vs pub., `-6` T vs `30`), plus symmetric `T = 108` | 2-page PDF preprint, $`2^{24}`$-state mod-8 proof & `8/8` controls | `51-quantum-gf28-t107/` |
| 52 | Binary constant-weight code $`A(27, 10, 10) \ge 169`$ | `162` (`Nu` lower bound on Brouwer `Andw.html`; upper bound `555`) | **`A(27, 10, 10) >= 169`** (**`+7` codewords**, order-39 $`\mathbb{Z}_{13} \rtimes \mathbb{Z}_3`$ orbits) | 2-page PDF preprint, dual `14,196`-pair exact check & `6/6` controls | `52-constant-weight-a27-10-10/` |
| 53 | High-yield $`d_Z \in \{5, 6\}`$ triorthogonal MSD factories | `[[176,6,5]]`, `[[255,9,5]]`, `[[244,12,5]]` / `[[511,17,5]]`, `[[496,16,6]]` (`arXiv:2610.06535v1` Table V) | **`[[162,6,5]]`** (`-14T`), **`[[209,9,5]]`** (`-46T`), **`[[229,17,5]]`** ($`\gamma=1.6158`$), **`[[488,24,6]]`** ($`\gamma=1.6812`$) | 2-page PDF preprint, OpenQASM 2.0, MITM UNSAT & `7/7` controls | `53-magic-distill-high-yield-d5-d6/` |
| 54 | $`[[393, 39, 5]]`$ triorthogonal MSD factory ($`\gamma = 1.4354`$) | $k \le 26$ pure-$T$ closure ($n \le 393$), `[[208,16,5]]` ($`\gamma=1.5937`$) | **`[[393, 39, 5]]`** ($N=77$, $`\gamma=1.4354`$, $+13\,k$ vs closure) | 2-page PDF preprint, JSON certificate, exact MITM `d_Z=5` & `16/16` controls | `54-magic-distill-393-39-5/` |
| 55 | $`\mathrm{GF}(2^{10})`$ ancilla-free multiplication at $T = 143$ (`0x409`) | `157` (`arXiv:2603.29894v2`), `153` (`44` ATQ) | **`143`** (`-14` vs `157`; sym min **`150`**) | 2-page PDF preprint, $2^{30}$-state C++ exhaustive check & `11/11` controls | `55-quantum-gf210-t143/` |
| 56 | Weight-6 `(3,6)` CSS qLDPC **`[[372, 20, 20]]`** ($`kd^2/n = 21.51`$) | `[[372, 14, 20]]` (`15.05`, `PRX Quantum` '25), `[[340, 16, 20]]` (`18.82`, `47`) | **`[[372, 20, 20]]`** (`21.51`, $+6k$ vs `[[372,14,20]]`, commuting adjugate $`\mathbb{Z}_{93}`$) | 2-page PDF preprint, `15,429`-leaf `Cadical195` UNSAT & `7/7` controls | `56-qldpc-weight6-372-20-20/` |
| 57 | Weight-6 `(3,6)` non-abelian `LP-22` **`[[360, 20, 20]]`** ($`kd^2/n = 22.22`$) | `[[372, 20, 20]]` (`21.51`, `56`), `[[372, 14, 20]]` (`15.05`) | **`[[360, 20, 20]]`** (`22.22`, $-12q$ vs `56`, $`C_3\times C_3\times D_{10}`$) | 2-page PDF preprint, `17,606`-leaf `Cadical195` UNSAT & `7/7` controls | `57-qldpc-weight6-360-20-20/` |
| 58 | $`[[249, 39, 4]]`$ triorthogonal MSD factory ($`\gamma = 1.3373`$) | $k \le 37$ pure-$T$ closure ($n \le 249$), `[[243,37,4]]` ($`\gamma=1.3577`$) | **`[[249, 39, 4]]`** ($N=57$, $`\gamma=1.3373`$, $+2\,k$ vs closure) | 2-page PDF preprint, JSON certificate, MITM + `Cadical153` $`d_Z=4`$ & `16/16` controls | `58-magic-distill-249-39-4/` |
| 59 | $`d_Z = 7`$ $T^{\otimes 2}$ & $`d_Z \in \{6, 8\}`$ $\mathrm{CCZ}$ MSD factories | `[[190,2,7]]`/`[[184,2,7]]` ($T^{\otimes 2}$); `[[256,6,6]]` & `[[255,3,7]]` (`CCZ`) | **`[[162,2,7]]`** (`-22..-92T`), **`[[242,6,6]]`** (`-14T`), **`[[256,3,8]]`** (`+1d, -10q`) | 2-page PDF preprint, OpenQASM 2.0, C MITM UNSAT & `7/7` controls | `59-magic-distill-d7-ccz/` |
| 60 | Compact $`d_Z = 6`$ $\mathrm{CCZ}^{\otimes 3}$ & $\mathrm{CCZ}^{\otimes 4}$ MSD factories | $3\times[[128,3,6]]$ (`384`), $2\times[[256,6,6]]$ (`512`, `arXiv:2610.06535v1` Table VI) | **`[[346,9,6]]`** ($N=35$, `115.3 T/CCZ`), **`[[446,12,6]]`** ($N=39$, `111.5 T/CCZ`) | 2-page PDF preprint, OpenQASM 2.0, C MITM UNSAT & `7/7` controls | `60-magic-distill-ccz-d6/` |
| 61 | Non-triply-even pure-$T$ MSD factories ($`d_Z \in \{3, 4, 5\}`$) | `[[249,39,4]]`, `[[208,16,5]]`, `[[188,36,3]]`, `[[157,29,3]]` | **`[[338,54,4]]`** ($`\gamma=1.3230`$), **`[[286,24,5]]`** (`1.5396`), `[[276,22,5]]`, `[[365,29,5]]`, `[[349,27,5]]`, `[[187,37,3]]`, `[[157,31,3]]` | 2-page PDF preprint, 7 JSON certs, MITM + `Cadical153` & `16/16` controls | `61-magic-distill-non-triply-even/` |
| 62 | $`\mathrm{GF}(2^{12})`$ ancilla-free multiplication at $T = 189$ (`0x1053`) | `243` (`arXiv:2603.29894v2`), `195` (`30`) | **`189`** (`-54` vs `243`; `-6` vs `195`) | 1-page PDF preprint, exact $`\mathbb{F}_2`$ signatures, $2^{16}$ mod-8 checks & `8/8` controls | `62-quantum-gf212-t189/` |

## Usage

Run standalone verifiers from the repository root (`01`–`27` via `verify_all.sh`, or per-folder `python3 verify.py`):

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
- Folders `04` through `33` include negative controls (corrupted witnesses/claims that must fail loudly).
- Folders `23` and `29` omit the 44 MB third-party `[S2026b]` base histogram (`hist60.txt.gz`, SHA-256 `faeb3840...`) from git; `verify.py` verifies all primes, exact multiplicative orders, and negative controls offline, and automatically triggers full histogram replay if `dl/hist60.txt.gz` + `numpy` are present.
- Folders `22` and `24`–`27` run exact rational/`Fraction`/schema/rank checks + negative controls cleanly without `python-flint`, and automatically run full Arb/FLINT interval verification (`verify_win.py`) when `python-flint` is installed.
- Note: results, proofs, and verification scripts were developed with AI assistance.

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
| `20-erdos-discrepancy-c3/` | Erdős discrepancy `C = 3` sequence `a(3) >= 169,650` (dual verifier + `5/5` controls) | ~0.25 s |
| `21-lonely-runner-p37-m703/` | Lonely Runner `K=18, p=37, l=19` complete `|Z| <= 3` orbit closure (`46/46, 9/9, 1/1`) | ~0.1 s |
| `22-stanley-snf-theorem-r-and-grinberg-gt/` | Stanley `Theorem R, P, R2, R-(2p-1)`, Grinberg `Z`-GT `n=7,8,9` (`paper.pdf` + `12/12` controls) | ~18 s |
| `23-romanoff-constant-c45/` | Romanoff `C_45 < 0.48935468` (`21,270` primes, translation-orbit Jensen + `6/6` controls) | ~3 s |
| `24-sign-uncertainty-c93/` | Sign uncertainty `C_93a <= 0.303487806321338135` (`56` Laguerre modes, `T0=440` + `5/5` controls) | < 0.1 s |
| `25-brun-constant-c81/` | Brun's constant `B < 2.2810294` (Route A) / `< 2.2810243` (Route B) (`16` slices + `5/5` controls) | < 0.1 s |
| `26-zhang-zagier-c82/` | Zhang–Zagier `0.249832329 <= C_82a <= 0.2518728823720683` (Smyth LB `K=2000` + Doche UB + `5/5` controls) | < 0.1 s |
| `27-smyth-trace-c86/` | Smyth trace `C_86 >= 1.8022246805` (Layer A exact Fraction + `5/5` controls) | ~0.3 s |
| `28-ex-q7-c4-304/` | Exact `ex(Q_7, C_4) = 304` (`304`-edge witnesses, `45,388/45,388` shards, `paper.pdf` + `5/5` controls) | < 0.5 s |
| `29-generalized-romanoff-multi-base/` | Multi-base `{p + b^k}` (`b = 2, 3, 5, 6, 7, 10`, `7` certs, `paper.pdf` + `5/5` controls) | < 1.5 s |
| `30-quantum-gf2m-tcount/` | 9 ancilla-free `GF(2^m)` T-count records (`m=8..64`, OpenQASM + `paper.pdf` + `13/13` controls) | < 60 s |
| `31-quantum-aes-and-nist-crypto/` | `GF(2^128)=3223`, `GF(2^163)=4252`, unitary AES S-box `30q=187` / `25q=193` (`paper.pdf` + `9/9` controls) | < 60 s |
| `32-qldpc-weight8-bb-2bga/` | Weight-8 CSS qLDPC `[[108,16,9]]`, `[[112,18,10]]`, `[[128,22,10]]` (`Cadical195` + `paper.pdf` + `7/7` controls) | < 60 s |
| `33-skinny128-and-depth3-sbox/` | SKINNY-128 `S_8` & `S_8^{-1}` optimal AND-depth 3 (`10` AND, `31` XOR, `4` NOT + `paper.pdf` + `7/7` controls) | < 5 s |
