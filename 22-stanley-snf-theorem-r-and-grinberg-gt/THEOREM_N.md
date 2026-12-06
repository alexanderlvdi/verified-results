# Theorem N — a composition-factor criterion for Conjecture 7.4 failures (any k, any number of p-divisible eigenvalues, every invariant lattice)

**Notation.** $\lambda\vdash n$, $2\le k\le n$, $f=f^\lambda$, $W=X_k|_M$.
- $M$ is any full $\mathbb Z_{(p)}$-lattice in $S^\lambda_{\mathbb Q}$ stable under $X_k$ and $S_{k-1}$. In particular every $\mathbb Z[S_n]$-invariant lattice qualifies, and so does the Specht lattice.
- $V_c$ is the $c$-eigenspace of $X_k$.
- By Gelfand–Tsetlin branching, as an $S_{k-1}$-module $V_c\cong\bigoplus_\mu (S^\mu_{\mathbb Q})^{a_{c,\mu}}$. Here $a_{c,\mu}=\#\{T\in\mathrm{SYT}(\lambda): k \text{ has content } c,\ \mathrm{sh}(T|_{\le k-1})=\mu\}/f^\mu$.
- $P=\{c : p\mid c\}$ is the set of eigenvalues divisible by $p$.
- $O=\max\{\mathrm{occ}(x): x \text{ a cell with } p\mid c(x)\}$, where $\mathrm{occ}(x)$ is the number of SYT in which $k$ occupies $x$.

**Lemma (what the conjecture predicts mod p).** If Conjecture 7.4 holds on $M$, then exactly $O$ SNF entries are divisible by $p$, so $\mathrm{rank}_{\mathbb F_p}W=f-O$.
- *Proof.* $\alpha_{f-r+1}=\prod_{x\in S_r}c(x)$, with $S_r=\{x:\mathrm{occ}(x)\ge r\}$ decreasing in $r$. This entry is divisible by $p$ iff some $x\in S_r$ has $p\mid c(x)$, i.e. iff $r\le O$. ∎

**Theorem N.** For every such $M$:
$$\mathrm{rank}_{\mathbb F_p}W\;\le\; f-\sum_{D}\dim D\cdot\max_{c\in P}\,[\bar L_c:D],\qquad [\bar L_c:D]=\sum_\mu a_{c,\mu}\,d_{\mu D},$$
- $D$ runs over the irreducible $\mathbb F_pS_{k-1}$-modules.
- $d_{\mu D}$ is the decomposition matrix of $S_{k-1}$.
- Consequently, if the right-hand side is $<f-O$, then **Conjecture 7.4 fails for $(\lambda,k)$ on every such lattice $M$.**

**Proof.**
1. *Bezout splitting.* $W$ is $\mathbb Q$-diagonalisable with integer eigenvalues. Write $g=\prod_{c\in P}(x-c)$ and $h=\prod_{c\notin P}(x-c)$.
   - $\mathrm{Res}(g,h)=\prod(c-d)$ is a $p$-adic unit, since $c\equiv0\not\equiv d$. So $ug+vh=1$ for some $u,v\in\mathbb Z_{(p)}[x]$.
   - Then $e=(vh)(W)$ is an idempotent, and $M=E\oplus E'$ with $E=eM=M\cap\bigoplus_{c\in P}V_c$.
   - $W|_{E'}$ has unit determinant $\prod_{d\notin P}d^{m_d}$. Hence $\mathrm{rank}_{\mathbb F_p}W=(f-\dim E)+\mathrm{rank}_{\mathbb F_p}W|_E$.
   - $e$ is a polynomial in $W$, so $E$ is $S_{k-1}$-stable.
2. *Eigenlattices.* For $c\in P$, put $L_c=E\cap V_c$. It is pure in $E$, so $\bar L_c=L_c/pL_c\hookrightarrow \bar E=E/pE$ has dimension $m_c$. It is an $\mathbb F_pS_{k-1}$-submodule.
   - For $x\in L_c$ we have $Wx=cx\in pE$. So $\bar W$ kills $\bar L_c$, and therefore kills $\Sigma:=\sum_{c\in P}\bar L_c$.
   - Hence $\mathrm{rank}\,\bar W|_{\bar E}\le\dim E-\dim\Sigma$.
3. *Lattice independence (Brauer–Nesbitt).* $\bar L_c$ is the reduction of a $\mathbb Z_{(p)}$-form of $V_c$. So its composition factors are $[\bar L_c:D]=\sum_\mu a_{c,\mu}d_{\mu D}$, independent of $M$.
   - $\Sigma\supseteq\bar L_c$ for each $c$, so $[\Sigma:D]\ge\max_c[\bar L_c:D]$.
   - Therefore $\dim\Sigma\ge\sum_D\dim D\max_c[\bar L_c:D]$. ∎

**Comparison with round 3's Theorem L.**
- Theorem L needed $|P|=2$ and a one-sided dominance/regularity hypothesis. Its conclusion was the "+1" bound $f-\max(m_a,m_b)-1$.
- Theorem N allows any $|P|$, needs no regularity hypothesis, and gives a quantitative bound. For example, $(5,2,1)$, $k=5$, $p=2$ has $|P|=4$; the bound is rank $\le48$ against a prediction of 49 (the true rank is 46).
- At $n=9$, $k\in\{4,5,6\}$, $p\in\{2,3,5\}$: Theorem N covers 62 (λ,k,p) triples, and 40 of these are **not** covered by Theorem L (`explore/n9.log` plus the count above).

## Corollary N4 (k=4, p=3, closed form)
Let $A=f^{\lambda/(4)}$, $B=f^{\lambda/(2,2)}$, $C=f^{\lambda/(1^4)}$.
- The 3-divisible eigenvalues are $3,0,-3$, with
  - $V_3\cong (S^{(3)})^A$,
  - $V_0\cong(S^{(2,1)})^B$,
  - $V_{-3}\cong(S^{(1^3)})^C$.
- Over $\mathbb F_3$: $S^{(3)}=D^{(3)}$ (trivial), $S^{(1^3)}=D^{(2,1)}$ (sign), and $S^{(2,1)}=D^{(3)}+D^{(2,1)}$.
- The cells are $(1,4),(2,2),(4,1)$, each a single cell, so $O=\max(A,2B,C)$.

Hence: **if $\max(A,B)+\max(B,C)>\max(A,2B,C)$, Conjecture 7.4 fails at $k=4$ on every $X_4,S_3$-stable lattice.**

Infinite families:
- **(a) Hooks $(a,1^b)$, $a\ge4$, $b\ge3$.** Here $B=0$, $A=\binom{a+b-4}{b}>0$ and $C=\binom{a+b-4}{a-1}>0$, so $A+C>\max(A,C)$. These are failures at intermediate $k$ for **every** such hook. Hooks are 2-corner shapes; $P=\{3,-3\}$ and $0$ is not an eigenvalue. Round 3's Theorem L does **not** cover them: $(3)$ dominates $(1^3)$, so its regularity/dominance hypothesis fails in both orientations (checked with `explore/thmL.py:criterion` for $4\le a\le7$, $3\le b\le5$, all `False`). Theorem N covers them because $S^{(3)}$ and $S^{(1^3)}$ reduce to *different* simples mod 3 (trivial and sign).
- **(b) 3-corner $(n-3,2,1)$, $n\ge8$.** $A=2\binom{n-4}{3}>B=n-4>0$ and $C=0$. The criterion is "$A>B>0$" for $\le3$ rows, which sharpens round 3's hypothesis $A\ge2B$.
- **(c) 3-corner shapes with ≥4 rows, where 3 divides all three eigenvalues $3,0,-3$:**
  - $(n-4,2,1,1)$ for $n\ge9$ ($n=8$: $A=3,B=6,C=3$, not covered);
  - $(n-5,2,1,1,1)$ for $n\ge9$.
  - Theorem L does not apply here at all, since $|P|=3$.
  - The verifier checks the closed-form inequality for $n<60$. For (a) the inequality is proved by the closed form for all $a,b$; for (b) the closed form gives $2\binom{n-4}{3}>n-4\iff (n-5)(n-6)>3$.

**Decomposition matrices used** (James, LNM 682, Appendix). These are $S_3$ ($p=2,3$), $S_4$ ($p=2,3$) and $S_5$ ($p=5$; a Brauer-tree line plus two projective simples).
- `verify_win.py` re-checks each table for consistency: $\dim D^\nu$ is computed as the $\mathbb F_p$-rank of the Gram matrix of $S^\nu$, each row must sum to $f^\mu$, and the table must be unitriangular and dominance-compatible.
- This is a consistency check, not a derivation. The tables themselves are cited.

**Corroboration.**
- For $n\le9$, $k\in\{4,5,6\}$ and $p\in\{2,3,5\}$ (only where the needed table is available), the Specht-lattice rank never exceeds the Theorem N bound.
- Every covered case fails the conjecture: 0 contradictions across 26 (n≤8) + 62 (n=9) covered triples.
- Coverage is partial: out of 47 failing rows for n≤8 and 105 for n=9, these 26 and 62 are covered.

## Corollary H (every odd prime p; hooks at the intermediate value k = p+1; no decomposition tables needed)
**Statement.** Let $p$ be an odd prime and $\lambda=(a,1^b)$ with $a\ge p+1$ and $b\ge p$, so $n=a+b\ge 2p+1>k=p+1$. Then on **every** $\mathbb Z_{(p)}$-lattice in $S^\lambda_{\mathbb Q}$ stable under $X_{p+1}$ and $S_p$:
$$\mathrm{rank}_{\mathbb F_p}X_{p+1}\le f-A-C< f-\max(A,C)=\text{Conj. 7.4 prediction},$$
where $A=\binom{a+b-p-1}{b}$ and $C=\binom{a+b-p-1}{a-1}$. So Conjecture 7.4 fails for every such $(\lambda,p+1)$.

**Proof.**
1. *Which eigenvalues are divisible by $p$.* In a hook SYT, the entry $k=p+1$ sits either at $(1,j)$ with $2\le j\le p+1$ (content $j-1$) or at $(i,1)$ with $2\le i\le p+1$ (content $-(i-1)$). Content $0$ is impossible. So $P=\{p,-p\}$, and these come from the single cells $(1,p+1)$ and $(p+1,1)$.
2. *The two eigenspaces as $S_p$-modules.*
   - If $k$ is at $(1,p+1)$, the entries $1..p$ fill row 1, so $V_p\cong(S^{(p)})^{A}$ with $A=f^{\lambda/(p+1)}$.
   - Symmetrically, $V_{-p}\cong(S^{(1^p)})^{C}$ with $C=f^{\lambda/(1^{p+1})}$.
   - The skew shapes are disjoint unions of a row and a column, which gives the binomials.
   - Also $O=\max(A,C)$.
3. *Reduction mod p.* $S^{(p)}\otimes\mathbb F_p$ is the trivial module and $S^{(1^p)}\otimes\mathbb F_p$ is the sign module. For $p$ odd these are non-isomorphic simple modules.
4. *Apply Theorem N.* $\dim\Sigma\ge A+C$. Since $A,C>0$, we get $A+C>\max(A,C)$. ∎

**Remarks.**
- For $p=2$ the trivial and sign modules coincide and the argument is silent (negative control NC10). $k=3$ is the regime of clank-lab's k=3 theorem.
- Numerically the bound is sharp: rank $=f-A-C$ exactly for $(6,1^5),(7,1^5),(6,1^6)$ at $k=6,p=5$ and for $(4,1^3),(5,1^3)$ at $k=4,p=3$ (`explore/hookp.py`).
- Corollary H is new relative to everything we found:
  - clank-lab treats only $k=3$;
  - round 3's Theorem L does not fire on these hooks: `explore/thmL.py:criterion` returns False for p=3,5,7, a in [p+1,p+3], b in [p,p+2].
