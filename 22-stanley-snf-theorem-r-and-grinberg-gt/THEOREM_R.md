# Round 6 — Theorem R: every shape (m, μ) fails Conjecture 7.4 at k = p+1 for all large m (every odd prime p)

Notation as in round 4 (Theorem N, promoted) and round 5 (Corollary G, promoted).
- p is an odd prime and k = p+1.
- W = X_k acts on a Z_(p)-lattice M ⊂ S^λ_Q that is stable under X_k and S_p. Every Z[S_n]-invariant lattice is of this kind, including the Specht lattice.
- occ(x) is the number of SYT of shape λ that have k in cell x.

The quantities are:
- A = occ(1,p+1) = f^{λ/(p+1)};
- C = occ(p+1,1) = f^{λ/(1^{p+1})};
- B = Σ_{i≥2} occ(i,i);
- t0 = f^{λ/(p−1,2)};
- s0 = f^{λ/(2,2,1^{p−3})}.

Corollary G (round 5) says rank_Fp W ≤ f − T, with T = B + (A−t0)^+ + (C−s0)^+. Conjecture 7.4 forces rank_Fp W = f − O, where O = max(A, C, max_{i≥2} occ(i,i)). This uses the round-4 Lemma; the only cells of content in pZ that k = p+1 can occupy are (1,p+1), (p+1,1) and (i,i) with i ≥ 2.

## Lemma R (one-line criterion)
If A > t0 ≥ 1, or C > s0 ≥ 1, then T > O. Hence Conjecture 7.4 fails for (λ, k = p+1) on every such lattice.

*Proof.*
1. **B ≥ (p−1)·max(t0, s0).** occ(2,2) contains the term for the subshape ν = (p−1,2) ⊢ p+1 with k in its corner (2,2). That term is f^{(p−1,1)} · f^{λ/(p−1,2)} = (p−1)·t0. Symmetrically, ν = (2,2,1^{p−3}) contributes f^{(2,1^{p−2})}·s0 = (p−1)·s0. For p = 3 the two ν coincide and the bound still holds.
2. **Hence, when t0 ≥ 1, B ≥ 2·t0 > t0, and always B ≥ s0.**
3. **Suppose A > t0 ≥ 1.**
   - If O = A: T − O ≥ B − t0 > 0.
   - If O = C: T ≥ B + (A − t0) + (C − s0) > C, or, when C ≤ s0, T ≥ B + (A − t0) > B ≥ s0 ≥ C.
   - If O = occ(i,i): T ≥ B + (A − t0) > B ≥ O.
4. The case C > s0 ≥ 1 is symmetric (conjugation). ∎

## Theorem R (infinite families, any number of corners)
Let p be odd and μ ⊢ r with 2 ≤ μ_1 ≤ p−1. Let λ = (m, μ) with m ≥ p+1, n = m + r, k = p+1, and y = m − p − 1. Then:
- A = C(y+r, r) · f^μ;
- t0 = C(y+r, r−2) · f^{μ/(2)} ≥ 1.

Define y0(μ) as the least y ≥ 0 with (y+1)(y+2)·f^μ > r(r−1)·f^{μ/(2)}. Then:

**Conjecture 7.4 fails for ((m, μ), k = p+1) on every X_k, S_p-stable lattice for every m ≥ p + 1 + y0(μ).**

Moreover:
- y0(μ) ≤ r − 1, and y0(μ) ≤ r − 2 if ℓ(μ) ≥ 2.
- So failure holds for all n ≥ p + 2r (respectively n ≥ p + 2r − 1).
- y0 does not depend on p.

*Proof.*
1. **Formula for A.** Since μ_1 ≤ p−1 < p+1, the skew shape λ/(p+1) is the disjoint union of a row of m−p−1 = y boxes and the shape μ. These are not edge-adjacent, because row 2 ends at column μ_1 ≤ p+1. The number of SYT of a disjoint union is a multinomial times the product of the counts, so A = C(y+r, r)·f^μ.
2. **Formula for t0.** Since μ_1 ≤ p−1, the skew shape λ/(p−1,2) is the disjoint union of a row of m−p+1 = y+2 boxes and μ/(2). The first-row boxes start at column p ≥ μ_1+1, so the two pieces are not adjacent. Hence t0 = C(y+r, r−2)·f^{μ/(2)}. This is ≥ 1 because μ_1 ≥ 2.
3. **Reduction to the inequality.** We have C(y+r, r)/C(y+r, r−2) = (y+1)(y+2)/(r(r−1)). So A > t0 ⇔ (y+1)(y+2) f^μ > r(r−1) f^{μ/(2)}. The left side increases with y, so this is equivalent to y ≥ y0.
4. **Apply Lemma R.**
5. **Bound on y0.** f^{μ/(2)} is the number of SYT of μ with 2 in cell (1,2), so f^{μ/(2)} ≤ f^μ, with strict inequality if ℓ(μ) ≥ 2. At y = r−1 we get (y+1)(y+2) = r(r+1) > r(r−1). At y = r−2 we get equality in the ratio, so strictness must come from f^{μ/(2)} < f^μ. ∎

**Conjugate form.** For λ = (m, μ)', the same statement holds with C, s0 in place of A, t0 (Lemma R, second alternative).

### Explicit 3-corner instances (every odd p with μ_1 ≤ p−1)
| μ | f^μ | f^{μ/(2)} | y0 | fails for |
|---|---|---|---|---|
| (2,1) | 2 | 1 | 1 | (m,2,1), m ≥ p+2 (round 5 G21 recovered) |
| (2,2) | 2 | 1 | 2 | (m,2,2), m ≥ p+3, i.e. n ≥ p+7 |
| (3,1) | 3 | 2 | 2 | (m,3,1), m ≥ p+3, i.e. n ≥ p+7 (p ≥ 5) |
| (3,2) | 5 | 3 | 3 | (m,3,2), m ≥ p+4, i.e. n ≥ p+9 (p ≥ 5) |
| (2,1,1) | 3 | 1 | 1 | (m,2,1,1), m ≥ p+2 |
| (2,2,1) | 5 | 2 | 2 | (m,2,2,1), m ≥ p+3 |
| (3,2,1) | 16 | 8 | 3 | (m,3,2,1), m ≥ p+4 (4 corners, p ≥ 5) |

These match the round-5 DP evidence (`round_5/explore/corG.log`): (n−4,2,2) n ≥ p+7, (n−4,3,1) n ≥ p+7, (n−5,3,2) n ≥ p+9 for p = 5, 7, 11. Round 5 left these unproved; they are now proved for every admissible odd p. For p = 3, μ_1 ≥ 3 lies outside the hypothesis; NC5 in the verifier shows that the closed form for t0 then really does fail.

### Sharpness and limits (Specht lattice, computed in `verify_win.py`)
- **(7,3,1), p = 5** (y = y0 − 1). The criterion is silent, and the conjecture **holds**: rank 440 = predicted 440.
- **(5,2,2), p = 3** (y = y0 − 1). The criterion is silent, but the conjecture **fails** on the Specht lattice: rank 95 < predicted 100. So y0 is a sufficient threshold, not always the true one. Whether this boundary failure is lattice-independent is not decided here.
- **Proved-range instances.** (6,2,2) p=3: rank 174 < 195. (8,3,1) p=5: rank 714 < 735. (6,2,2,1) p=3: rank 890 < 960.

### Cited, not re-derived
- Round-5 Corollary G (promoted), which in turn rests on Peel's theorem, Nakayama blocks and Brauer–Nesbitt.
- The round-4 Lemma relating Conjecture 7.4 to rank_Fp W = f − O.
- The SYT count for a disjoint union of skew shapes (an elementary multinomial).
