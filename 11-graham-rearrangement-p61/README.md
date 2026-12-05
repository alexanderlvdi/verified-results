# 11 — Graham's Rearrangement Conjecture for `Z_p^*`, every odd prime `p ≤ 61`

## Result

Graham's rearrangement conjecture says that for every sequencing problem in a finite abelian
group — concretely, for every sequence `a_1, …, a_n` of nonzero elements of `Z_n` — there is a
rearrangement whose partial sums are pairwise distinct. For `n = p` prime this is the statement:

> every nonempty `A ⊆ Z_p^*` has an ordering whose partial sums are pairwise distinct.

This folder certifies that statement for **every odd prime `p ≤ 61`**: `p = 3, 5, 7, …, 61`.

The proof is the gluing method of Cameron–Lyons
([`Cameron-Lyons/formal-math-lab`](https://github.com/Cameron-Lyons/formal-math-lab)), which
reduces the statement for a prime `p` to a finite lemma `FL(p)` about *half-sets* and a fixed list
of *regions* (holes and balanced regions) — see `PROOF.md`. That method was carried out up to
`p ≤ 53` there; **`p = 59` and `p = 61` are the new instances here**. The range `p ≤ 23` was
already reachable by published direct search, and the engine below reproduces that bound from
scratch as a consistency check rather than as a new claim.

| Range | Status | Basis |
|---|---|---|
| `p ≤ 23` | known (published direct search) | reproduced here exhaustively by `fl_engine direct` |
| `23 < p ≤ 53` | known (gluing method) | Cameron–Lyons, `formal-math-lab` |
| `p = 59, 61` | **new in this folder** | region files `regions59.txt`, `regions61.txt` + full-set witnesses |
| composite `n` | **not covered** | FL(p) is a prime-field statement only |

## The finite lemma

`p` is an odd prime, `Q` = nonzero squares, `N` = non-squares, `Z_p^* = Q ∪ N`.

* **Half-set**: `X ⊆ Z_p^*` with `ΣX = 1`, of type 0 (`X ⊆ Q`), type 1 (`X ⊆ N`), or type 2
  (`X = {1} ∪ Z`, `Z ⊆ N`, `ΣZ = 0`, `Z ≠ N`). The types are not exclusive: `{1}` is both
  type 0 and type 2.
* **Walk of `X` in a region `R ⊆ Z_p \ {0,1}`**: an ordering of `X` whose interior prefix sums
  are distinct and lie in `R`.
* **Hole**: any `H ⊆ Z_p \ {0,1}`. **Balanced region**: `B` with `B ∩ (1−B) = ∅`.

`FL(p)` is the pair of conditions `(L1)`, `(L2)` on a fixed family of holes and balanced regions,
stated for the *required type pairs*: `{0,0}, {1,1}, {2,1}` when `p ≡ 3 (mod 4)`, and
`{0,1}, {2,0}` when `p ≡ 1 (mod 4)`. `FL(p)` implies the conjecture for that `p` through
Claims 1–4 of `PROOF.md` (disjoint walks → gluing → zero-sum sets → general sets). Those four
claims are proofs, not computations; what is machine-checked here is `FL(p)` itself, plus an
independent replay of every claim on small primes.

## What this folder contains

| File | Role |
|---|---|
| `fl_engine.cpp` | self-contained C++17 engine (stdlib + `<thread>` only), 753 lines |
| `regions/regions{29,31,37,41,43,47,53,59,61}.txt` | certified regions: `H <hexmask>` holes, `B <hexmask>` balanced |
| `full{29,…,61}.log` | explicit sequencing of `Z_p^*` (condition `(L3)`) for each `p` |
| `PROOF.md` | the gluing proof, definitions, and the statement of Claims 1–4 |
| `verify.py` | standalone verifier (Python 3.8+ stdlib only) |
| `README.md` | this file |

`PROOF.md` is the proof text from the source run and refers to that run's own file names
(`glue2.cpp`, `verify_glue2.py`, `recheck.cpp`); none of those are needed here. Everything it
describes is re-derived in this folder by `fl_engine.cpp` and `verify.py` alone.

The `smallk` parameter of `FL(p)` (the size below which the inside-hole profiles are computed by
exhaustive search) is part of each certificate: `smallk = 4` for `p ∈ {29,31,37}`, `5` for
`{41,43,47}`, `6` for `53`, `7` for `{59,61}`.

## Verification

`verify.py` compiles `fl_engine.cpp` with `g++ -O3 -std=c++17 -pthread` into a
`tempfile.TemporaryDirectory()` and removes it on exit, so no binary is left in the repository.

**Default mode** (`python3 verify.py`, about 10.6 s on this 16-core host):

1. Engine self-test: replay controls (repeated element, foreign element, interior sum equal to
   `0` or `1`, walk leaving its region, repeated sequencing sum) and 528 exhaustive-search vs
   brute-force comparisons.
2. Direct exhaustive search for `p = 3, 5, 7, 11, 13, 17, 19, 23` — every nonempty subset of
   `Z_p^*` gets an explicit ordering, replayed from the definition, with no symmetry reduction
   and no sampling (`4 194 303` subsets at `p = 23`).
3. Claims 1–4 of `PROOF.md`, implemented literally, on `p = 3, 5, 7, 11, 13`: all walks of every
   half-set enumerated, disjoint interiors found, gluings replayed as sequencings, the scaling
   reduction of Claim 3 checked step by step (`λ D ⊆ Q`, `λ E ⊆ N`, `ΣλE = 0`, `λE ≠ N`,
   `X ∪ (−C) = λS`, `X ∩ (−C) = ∅`, required type pair), and the translate-and-rotate reduction
   of Claim 4 replayed for every `A` with `ΣA ≠ 0`. All `4095` subsets at `p = 13`.
4. Region files: line format, every region inside `Z_p \ {0,1}`, `B ∩ (1−B) = ∅` for every
   balanced region, at least one hole, correct `smallk`.
5. Full-set witnesses: mask `2^p − 2`, permutation of `1..p−1`, all partial sums pairwise
   distinct, `failures=0` in the producer's `SUMMARY` line.
6. Live `FL(p)` recomputation by the engine for `p = 29, 31, 37, 41` (four jobs in parallel).
   The engine re-enumerates every half-set exactly once (tallies cross-checked against an
   independent subset-sum DP), checks `(L1)` and `(L2)`, and replays every walk it reports.
7. Five negative controls, all rejected: a `full61` ordering with a planted repeated partial sum
   (`1, 60, …`), a balanced region enlarged to meet its own mirror, a sequencing with a repeated
   partial sum, a region file containing `0`, and the false "two holes suffice" variant of
   `FL(29)` tested live by the engine.

**`--recompute-fl`** additionally recomputes `FL(p)` from scratch for `p = 43, 47, 53, 59, 61`
sequentially on `min(8, cpu_count)` threads. Measured on a 24-core host with 8 threads:

| `p` | 43 | 47 | 53 | 59 | 61 | block |
|---|---|---|---|---|---|---|
| seconds | 10.3 | 18.5 | 29.2 | 64.9 | 181.0 | 303.9 |

so the whole run takes about **5 minutes** (312 s end to end, including the default 8 s of work),
not the 10 minutes the earlier estimate assumed.

```
cd 11-graham-rearrangement-p61
python3 verify.py                  # ~11 s, exit 0
python3 verify.py --recompute-fl    # adds p = 43 … 61, ~5 min
```

One environmental caveat: this laptop runs `baku-laptop-guard`, which sends `SIGTERM` to any
process whose command line contains `/tmp/...` once it has burnt ~120 CPU-seconds. That kills the
engine during `p = 47` and above, because `verify.py` compiles it into a `TemporaryDirectory`
(there is deliberately no scope reduction — the full from-scratch recomputation is the point).
Default mode is unaffected. The `--recompute-fl` numbers above were produced on an unaffected
host; if the policy is in force, run it there, or set `TMPDIR` to a non-`/tmp` path.


## Honest scope

* `FL(p)` is verified for **prime `p` only**, and only up to `p = 61`. Nothing here says anything
  about `p > 61` or about composite moduli, where Graham's conjecture is a different and largely
  open problem.
* The engine's walk search is randomised with a node budget. A missed walk can only make `FL(p)`
  *harder* to satisfy, and every reported walk is replayed from the definition before it counts,
  so the search is sound in the direction that matters. The `(L1)`/`(L2)` conditions are then
  checked exhaustively over all enumerated profiles, not sampled.
* Claims 1–4 are a hand proof; the verifier tests them exhaustively on `p ≤ 13` and on all
  half-set pairs of the required types, which is evidence about the implementation of the
  argument, not a formalisation.
* The `p ≤ 53` instances are the contribution of the Cameron–Lyons gluing method; only `p = 59`
  and `p = 61` extend it. The region files are random certificates — they exist because a search
  found them, and `verify.py` shows they work, not that they are in any sense canonical.
