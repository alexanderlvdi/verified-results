# Gluing proof of Graham's rearrangement conjecture for a fixed prime p (finite certificate)

Throughout p is an odd prime, Q = nonzero squares mod p, N = non-squares, Z_p^* = Q ∪ N.
A *sequencing* of A ⊆ Z_p^* is an ordering a_1..a_k of A whose partial sums s_j = a_1+..+a_j (1 ≤ j ≤ k) are
pairwise distinct (s_j = 0 is allowed; equivalently no block a_{i+1}+..+a_j with 1 ≤ i < j ≤ k sums to 0).

## Definitions
* **Half-set**: X ⊆ Z_p^* with ΣX = 1 that is of
  type 0: X ⊆ Q;  type 1: X ⊆ N;  type 2: X = {1} ∪ Z with Z ⊆ N, ΣZ = 0, Z ≠ N.
* **Walk of X in a region R** (R ⊆ Z_p \ {0,1}): an ordering x_1..x_k of X whose prefix sums t_1..t_{k-1}
  (the *interior*) are pairwise distinct and lie in R.  (t_k = 1 automatically; think of a path 0 → 1.)
* **Hole**: any H ⊆ Z_p \ {0,1}.  **Balanced region**: B ⊆ Z_p \ {0,1} with B ∩ (1 − B) = ∅.

## Finite lemma FL(p) (machine-checked; parameters: smallk, holes H_1..H_r, balanced B_1..B_m)
(L1),(L2) are required only for pairs (X, C) whose types form a **required type pair**:
p ≡ 3 (mod 4): {0,0}, {1,1}, {2,1};   p ≡ 1 (mod 4): {0,1}, {2,0}.
(Other pairs are never needed and can genuinely fail: for p ≡ 1 mod 4 the set {1, (p−1)/2, (p+1)/2} — of type 0 or 2 —
has only two walks, both through (p+1)/2, so it cannot be paired with itself.)
* (L1) For every half-set X with |X| ≤ smallk and every half-set C there is j such that X has a walk in H_j and
  C has a walk in Z_p \ ({0,1} ∪ H_j).
* (L2) For every two half-sets X, C with |X|, |C| > smallk there is i such that both X and C have a walk in B_i.
* (L3) Z_p^* itself has a sequencing (explicit witness).

## Theorem. FL(p) ⟹ every nonempty A ⊆ Z_p^* has a sequencing.

**Claim 1 (disjoint walks).** Under (L1),(L2) any two half-sets X, C of a required type pair have walks with disjoint interiors.
If min(|X|,|C|) ≤ smallk, apply (L1) with the smaller one in the role of X: the interiors lie in H_j and in its
complement.  Otherwise take B_i from (L2); if c_1..c_m is a walk of C in B_i with prefix sums u_1..u_{m-1}, the
reversed ordering c_m..c_1 has prefix sums 1 − u_{m-1}, .., 1 − u_1 ∈ 1 − B_i, which is disjoint from B_i ∌ 0,1;
so the walk of X in B_i and the reversed walk of C have disjoint interiors.

**Claim 2 (gluing).** Let X, C be half-sets with X ∩ (−C) = ∅ and walks x_1..x_k, c_1..c_m with disjoint
interiors {t_i}, {u_j}.  Then x_1, .., x_k, −c_m, −c_{m-1}, .., −c_1 is a sequencing of X ∪ (−C):
its partial sums are t_1, .., t_{k-1}, 1, u_{m-1}, .., u_1, 0 — pairwise distinct.

**Claim 3 (zero-sum sets).** Every zero-sum S ⊆ Z_p^*, S ≠ ∅, has a sequencing.
If S = Z_p^* use (L3).  Otherwise put A0 = S ∩ Q, B0 = S ∩ N, t = ΣA0 (so ΣB0 = −t).
* t ≠ 0: λ = 1/t, X = λ·A0, C = −λ·B0.  Each of X, C lies inside one class (Q or N) and has sum 1, so both
  are half-sets of type 0/1; as −1 ∈ N iff p ≡ 3 (mod 4), X and C lie in the same class if p ≡ 3 and in opposite
  classes if p ≡ 1 (mod 4): type pair {0,0} or {1,1}, resp. {0,1}.  Moreover X ∩ (−C) = λ(A0 ∩ B0) = ∅.
* t = 0: both A0 and B0 are zero-sum.  Pick q ∈ S as follows: q ∈ A0 if A0 = Q; q ∈ B0 if B0 = N; any q ∈ S
  otherwise (A0 = Q and B0 = N cannot both hold).  Let D be the class-part containing q and E the other part,
  λ = 1/q.  Then λD ⊆ Q, λE ⊆ N, Σ λE = 0 and λE ≠ N by the choice of q.  X = {1} ∪ λE is a half-set of type 2,
  C = −λ·(D \ {q}) ⊆ −Q has sum −λ(0 − q) = 1, so it is a half-set of type 1 if p ≡ 3 and of type 0 if p ≡ 1 (mod 4)
  (type pair {2,1}, resp. {2,0}),
  and X ∩ (−C) = ∅ (as 1 = λq ∉ λ(D \ {q}) and D ∩ E = ∅).
In both cases X ∪ (−C) = λS and (X, C) is of a required type pair.  Claims 1+2 give a sequencing of λS; multiplying by 1/λ gives one of S.

**Claim 4 (general sets).** Let A ≠ ∅, s = ΣA ≠ 0.  There is a ∈ A ∪ {0} with b := a − s ∉ A ∪ {0}
(otherwise A ∪ {0} is invariant under translation by −s, i.e. A = Z_p^*, whose sum is 0).  S = (A \ {a}) ∪ {b}
is zero-sum.  Take a sequencing of S (Claim 3); since ΣS = 0, every cyclic rotation is again a sequencing and
no proper cyclic block sums to 0.  Rotate so that b comes first: b, y_2, .., y_n.  Then (a, y_2, .., y_n) if a ≠ 0,
resp. (y_2, .., y_n) if a = 0, is an ordering of A in which every block not containing the first element is a
proper block of the cyclic sequence, hence nonzero; so all partial sums are distinct.  ∎

## What is machine-checked
* FL(p): `glue.cpp`/`glue2.cpp` enumerate **all** half-sets, search walks (every reported walk is replayed inside the
  engine by an independent `check`), and print tables TI/TO/TB = multiset of (type, size, profile) where profile =
  bitmask of regions in which a walk was found (inside-hole profiles of sets ≤ smallk are computed by exhaustive
  search; a missing bit can only make the lemma harder).  `verify_glue.py`/`verify_glue2.py lemma` (Python, no shared code)
  checks: chunk tiling; per-(type,size) counts against an independent subset-sum DP (every half-set tabulated exactly
  once); B_i ∩ (1−B_i) = ∅; (L1) on all TI×TO profile pairs; (L2) on all TB×TB pairs; replays every sampled walk; (L3).
* `recheck.cpp` is a second, from-scratch C++ implementation (different enumeration, own search, own replay, own
  count DP and L1/L2 check) that re-proves FL(p) for the same region files.
* Claims 1–4 are implemented literally in `verify_glue*.py: reduce_and_glue` and tested exhaustively on all subsets of
  size ≤ 8 for p = 11, 13 (`pipeline`), and end-to-end on random subsets for the certified p (`demo`).
