# VERDICT — tao_86a_47a_hl_poly, round 1

## 1. Live SOTA and open-PR check (2026-12-06, about 21:04 UTC)
- Raw sources fetched with curl and saved as `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/src/86a.md` and `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/src/47a.md`:
  - https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/86a.md
  - https://raw.githubusercontent.com/teorth/optimizationproblems/main/constants/47a.md
- 86a live lower-bound SOTA: `90111233353/50000000000 = 1.80222466706*` [FS2026] (over [K2026] 1.802224664).
- 47a live upper-bound SOTA: `1149/320 = 3.590625*` [Pinho2026c]. **47a was not attempted this round.**
- Open PRs: `https://api.github.com/repos/teorth/optimizationproblems/pulls?state=open&per_page=100` returned 12 open PRs (#531, #554, #566–#575). None touch 86a or 47a. Saved as `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/src/pulls.json`.
- The WebSearch preprint check was **not** run, because time went to the computation. Only the raw table and the open PRs were checked.

## 2. Result for 86a (lower bound)
**Claim: C86 >= 180222466721/100000000000 = 1.80222466721.** This beats the live SOTA 90111233353/50000000000 by exactly 1.5e-10.

### Construction
- The hat density (8,678 rational hat masses on 8,680 nodes) of [K2026] `record.cert` (commit ef957ba, SHA-256 a7eb0943…) is used **unchanged**, so the energy term I(g)/s is unchanged.
- An LP over the auxiliary-polynomial weights maximised min F on about 116k grid points, refined around local minima. Here F(x) = x − Σ c_Q log|Q(x)| − 2U_g(x) + I(g)/s. The search code is `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/work/lp.py` and `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/work/build.py`. Its float potential routine is taken from the [K2026] discovery code.
- Candidate columns were all 94,808 primitive irreducible integer polynomials with all roots real in (0, 7.5) and small size: degree ≤ 2 with leading coefficient ≤ 15, and degree 3 with leading coefficient ≤ 3. They were added by LP reduced-cost pricing against the dual measure. No LLL search was run.
- The certificate has two parts:
  - **Base file** `cert/base_new.cert`: the [K2026] record with the weights of its 14 polynomials re-optimised (each changed by at most ±50%, and all remain positive).
  - **Extras** `cert/certificate.json`, five polynomials:
    - 5x^4−21x^3+27x^2−11x+1, weight 7/200000000000 (the FS2026 polynomial, weight halved)
    - x^3−6x^2+8x−1, weight 323/50000000000000
    - 2x^3−9x^2+10x−2, weight 501/500000000000000
    - x−3, weight 309/200000000000000
    - x^3−6x^2+7x−1, weight 11/31250000000000
- Most of the gain comes from reweighting. Dropping x^3−6x^2+8x−1 still verified at the same target in an earlier run.
- The criterion is the energy-dual Smyth lemma (Tomar Lemma 2.1, PROOF.md §1 of [K2026]). Non-monic integer Q are allowed, because Res(P_α, Q) is a nonzero integer for monic P_α ∤ Q.

### Verification and its independence
`/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/verify_win.py` runs in **58.0 s** total, including all controls. It has two layers:
- **Layer A**, written here from scratch: exact Fraction and flint checks. It covers parsing, primitivity, irreducibility, total reality and roots in [0,8), root-bracket sign changes, node order, the exact total mass, the tail exponent B < 8, and target > SOTA as an exact rational comparison.
- **Layer B** is the rigorous 192-bit Arb interval proof of F ≥ target on [0,8], plus the analytic right tail. **This layer is the vendored, unmodified [FS2026] Arb engine** (`cert/fs_engine.py`, SHA-256 da75dcc8…, from FireflySentinel commit f797b56). It was not written from scratch here. It shares no code with my LP search, but the requirement of a from-scratch interval layer is **not** met.
- The [K2026] MPFR checker could not be run, because GMP/MPFR headers and pkg-config are not installed on ora2.

### Transcript (verbatim, `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/verify_win.log`)
```
sha256 base_new.cert 7d697db7890da03ce97fed860c643c0e60a3e7fe4577b041470e3245fad646e4
sha256 certificate.json c3cda4e88dc77624af03fe59dac0a181539467792bc09ba8205743867c174739
LAYER A PASS: 14 base polys, 5 extra polys, 8680 nodes; target 180222466721/100000000000 = 1.802224667210 > SOTA 90111233353/50000000000 by 1.500e-10
old function at witness = [1.80222466720090803298286361261 +/- 5.28e-30]
right tail margin > [0.535685003330022977988363936027334573490076116576391062707 +/- 2.79e-58]
covered [0,8] with 13948 terminal intervals; minimum certified margin > [8.64059503430808000776148383188534911311878596830152490665e-13 +/- 1.65e-70]
PASS  C86 >= 180222466721/100000000000 = 1.80222466721
NEG-CONTROL FAILS LOUDLY (good) | NC1 target raised to 1.80222466730 (interval) | REJECTED: 374701145381550304591655731201171875000, radius 2.77555756156289135105907917022705078125000000000000000000e-17
NEG-CONTROL FAILS LOUDLY (good) | NC2 base weights reverted to unmodified K2026 record (interval) | REJECTED: 962941311692702583968639373779296875000, radius 2.77555756156289135105907917022705078125000000000000000000e-17
NEG-CONTROL FAILS LOUDLY (good) | NC3 negative weight | REJECTED: extra weight<=0
NEG-CONTROL FAILS LOUDLY (good) | NC4 non-primitive extra | REJECTED: non-primitive [2, -12, 16, -2]
NEG-CONTROL FAILS LOUDLY (good) | NC5 sub/equal-SOTA target | REJECTED: target 90111233353/50000000000 does not beat SOTA 90111233353/50000000000
NEG-CONTROL FAILS LOUDLY (good) | NC6 corrupted root bracket | REJECTED: root bracket
NEG-CONTROL FAILS LOUDLY (good) | NC7 tampered hat mass | REJECTED: mass
NEG-CONTROL FAILS LOUDLY (good) | NC8 reducible extra (x-2)(x-3) | REJECTED: reducible [1, -5, 6]
total 58.0s
VERDICT: PASS
```

### Artifacts
- `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/cert/base_new.cert`, SHA-256 7d697db7890da03ce97fed860c643c0e60a3e7fe4577b041470e3245fad646e4
- `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/cert/certificate.json`, SHA-256 c3cda4e88dc77624af03fe59dac0a181539467792bc09ba8205743867c174739
- `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/cert/fs_engine.py` (vendored third-party engine) and `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/cert/k2026_record.cert` (used by control NC2)
- `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/verify_win.py` and `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/verify_win.log`; negative-control inputs are in `/home/ubuntu/fable-daemon/runs/tao_86a_47a_hl_poly/round_1/nc/`

## 3. Caveats
- The improvement is small: 1.5e-10, with a minimum certified margin of 8.64e-13.
- The bound rests on Tomar Lemma 2.1 / [K2026] §1, taken as published.
- The interval layer is third-party code, as stated above.
- 47a was not attempted.

STATUS: CANDIDATE_WIN
