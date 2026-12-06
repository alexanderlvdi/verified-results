# Round 5 — Corollary G (k = p+1, every odd prime p, every shape) and Theorem G21 (3-corner family (m,2,1))

Notation as in round 4 `THEOREM_N.md` (promoted). W = X_k acting on a Z_(p)-lattice M in S^λ_Q that is stable
under X_k and S_{k-1} (this includes every Z[S_n]-invariant lattice). For a cell x, occ(x) = #SYT of shape λ with k in x.
Lemma (round 4): if Conj. 7.4 holds on M, then rank_Fp W = f − O, where O = max{occ(x) : p | c(x)}.
Theorem N (round 4): rank_Fp W ≤ f − Σ_D dim D · max_{c∈P}[L̄_c : D], where D runs over the simple F_p S_{k-1}-modules.

## Corollary G (closed form, no decomposition tables, every odd p)
Let p be odd, k = p+1, and λ ⊢ n ≥ k. Contents of the cell holding k lie in [−p, p], so P ⊆ {−p, 0, p}. Put
- A = f^{λ/(p+1)} (V_p, the cell (1,p+1)) and C = f^{λ/(1^{p+1})} (V_{−p});
- B = dim V_0 = Σ_{i≥2} occ(i,i);
- t0 = f^{λ/(p−1,2)} and s0 = f^{λ/(2,2,1^{p−3})}. A skew count is 0 when the inner shape is not contained in λ.

Then rank_Fp W ≤ f − T with T = B + (A − t0)^+ + (C − s0)^+.
Consequently Conj 7.4 fails on every such lattice when T > O = max(A, C, max_i occ(i,i)).

*Proof.*
1. **S_p-structure of the eigenspaces.** Restricted to S_p (GZ branching):
   - V_p ≅ (S^{(p)})^A is trivial-isotypic;
   - V_{−p} ≅ (S^{(1^p)})^C is sign-isotypic;
   - V_0 ≅ ⊕_ν (S^ν)^{m_ν}. Here ν ⊢ p, ν plus one diagonal box is a partition μ, and m_ν = f^{λ/μ}.
2. **Brauer–Nesbitt.** The composition factors of L̄_c are those of the reductions.
3. **Which ν contribute trivial or sign factors.**
   - Non-hook ν ⊢ p are p-cores. Their Specht modules are simple projective blocks (Nakayama), so they have no trivial or sign factor.
   - For the hook ν = (p−j, 1^j), Peel's theorem (James LNM 682, Thm 24.1) gives mod p the factors D_{j−1}, D_j, where D_i = Λ^i(heart) has dimension C(p−2, i).
   - The trivial module D_0 therefore occurs only in ν = (p) and (p−1,1), each once. The sign module D_{p−2} occurs only in (1^p) and (2,1^{p−2}).
   - For p = 3, S^{(2,1)} has the factors triv and sgn, and the same formula holds.
4. **Counting.** The only diagonal box addable to (p) is none, and to (p−1,1) it is (2,2). Hence [L̄_0 : triv] = t0, and symmetrically [L̄_0 : sgn] = s0.
5. **Evaluating Theorem N.** Since [L̄_p : D] = A·δ_{D,triv} and [L̄_{−p} : D] = C·δ_{D,sgn}:
   Σ_D dim D · max = max(A, t0) + max(C, s0) + Σ_{D ≠ triv, sgn} dim D [L̄_0 : D] = B + (A − t0)^+ + (C − s0)^+. ∎

This recovers round 4's Corollary H (hooks: B = t0 = s0 = 0) and Corollary N4 (p = 3). It removes the need for decomposition tables at every odd p.

## Theorem G21 (3-corner family, every odd prime)
Let p be odd, m ≥ p+1, λ = (m, 2, 1), n = m+3, k = p+1. Then
- A = 2·C(m+2−p, 3) and C = 0;
- the only diagonal cell is (2,2), with occ = B = (p−1)(m−p+2) + [p ≥ 5]·C(p−1, 2), coming from μ = (p−1,2) and μ = (p−2,2,1);
- t0 = m−p+2, and s0 = 0 for p ≥ 5 (s0 = t0 for p = 3, which is irrelevant since C = 0).

**Claim:** Conj 7.4 fails for ((m,2,1), k = p+1) on every X_k, S_p-stable lattice ⇔ (criterion) m ≥ p+2, i.e. n ≥ p+5.

*Proof.* T = B + (A − t0)^+ and O = max(A, B).
- If A ≥ B, then T − A = B − t0 > 0.
- If A < B, then T > O ⇔ A > t0.
- In both cases failure is detected ⇔ A > t0. With x = m+2−p this reads 2·C(x,3) > x ⇔ (x−1)(x−2) > 3 ⇔ x ≥ 4 ⇔ m ≥ p+2.

The closed forms:
- λ/(p+1) is the disjoint union of a row of m−p−1 boxes and the shape (2,1). This gives C(n−p−1, 3)·2 = 2·C(m+2−p, 3).
- λ/(p−1,2) is a row of m−p+1 boxes plus one free box. This gives m−p+2.
- λ/(p−2,2,1) is a single row, which gives 1. ∎

**Sharpness (Specht lattice, computed).** At the boundary m = p+1 the criterion is silent and the conjecture actually holds on the Specht lattice:
- (4,2,1), p = 3: rank 29 = predicted 29;
- (6,2,1), p = 5: rank 87 = predicted 87.

So on the Specht lattice the family threshold is exact for p = 3, 5.

**Necessity of the Peel correction:** the naive bound T' = A + B, which ignores the trivial factor in S̄^{(p−1,1)}, is *false*. For (7,2,1), p = 5, it would give rank ≤ 130, but the actual rank is 133 (verify_win.py, NC8).

Other 3-corner families checked by the same closed form (explore/corG.py → explore/corG.log; the formula is evaluated by skew-SYT DP for n ≤ p+39):
- (n−4,2,2): n ≥ p+7;
- (n−5,3,2): n ≥ p+9;
- (n−4,3,1): n ≥ p+7;

for p = 3, 5, 7, 11. These are not proved in closed form here.
