# Round 3: the two-corner reduction for Stanley's Conjecture 7.4 at k = n

Setting (Stanley, arXiv:1602.00166 §7). $W_{\lambda,k}$ is the matrix of $X_k=\sum_{i<k}(i\,k)$ on the integral Specht lattice $L=S^\lambda_\mathbb Z$, in the standard-polytabloid basis. Throughout, $k=n=|\lambda|$.
- **Conjecture 7.4:** $\alpha_{f-r+1}=\pm\prod_{(i,j)\in S_r}(j-i)$.
- **Remark:** every SNF entry is $\pm$ a product of eigenvalues.

**What changes this round.** Rounds 1–2 treated two separate shapes: $(n-2,2)$ by edge flows, and hooks by wedge powers. Round 3 replaces shape-by-shape computation with one structural reduction that covers **every partition with exactly two removable corners**. The steps are:
1. an elementary two-eigenvalue lemma reduces Conjecture 7.4 at $k=n$ to a single $\mathbb F_p$-rank condition;
2. James's branching theorem identifies that rank with the rank of an $\mathbb F_pS_{n-1}$-homomorphism $S^{\mu_b}\to S^{\mu_a}$;
3. the uniqueness of heads of Specht modules ($p$-regular case) then forces failure on large explicit regions.

New consequences:
- all two-row shapes in the region $m\ge d(d+1)/2$, and their conjugates;
- three-row shapes such as $(7,3,3)$;
- an infinite **positive** family, valid on every lattice;
- **new remark failures** at $(9,6)$ ($n=15$), $(7,3,3)$ ($n=13$), and the infinite two-row families below.

## Notation

$\lambda$ has exactly two removable corners:
- the upper one, at row $r_1$, with content $a$;
- the lower one, at row $r_2>r_1$, with content $b$.

Then $a>b$. Put:
- $\mu_a=\lambda\setminus(\text{upper corner})$ and $\mu_b=\lambda\setminus(\text{lower corner})$, both partitions of $n-1$;
- $f_a=f^{\mu_a}$ and $f_b=f^{\mu_b}$, the numbers of SYT of shape $\lambda$ with $n$ in the upper (resp. lower) corner;
- $f=f_a+f_b$, $q=\min(f_a,f_b)$, and $g=\gcd(a,b)$.

By Jucys–Murphy theory, $X_n$ is diagonalisable on $S^\lambda_\mathbb Q$ with eigenvalue $a$ of multiplicity $f_a$ and eigenvalue $b$ of multiplicity $f_b$. Hence $(W-a)(W-b)=0$.

**The prediction.** The cell holding $n$ is a corner. $S_r$ is both corners for $r\le q$, the more frequent corner for $q<r\le\max(f_a,f_b)$, and empty after that. So Conjecture 7.4 predicts
$$\mathrm{SNF}=(1^{q},\ h^{|f_a-f_b|},\ |ab|^{q}),$$
where $h=|a|$ if $f_a>f_b$ and $h=|b|$ otherwise.

---

## 1. The two-eigenvalue lemma (any integer matrix)

**Lemma 1.** Let $W\in M_f(\mathbb Z)$ satisfy $(W-a)(W-b)=0$ with integers $a\ne b$, and let the eigenvalue multiplicities be $f_a,f_b$. Then:
1. There are $d_1,\dots,d_q\in\mathbb Z_{\ge0}$, with $q=\min(f_a,f_b)$, such that
$$W\ \overset{\mathbb Z\text{-sim}}{\sim}\ \bigoplus_{i=1}^{q}\begin{pmatrix}a&d_i\\0&b\end{pmatrix}\ \oplus\ aI_{f_a-q}\oplus bI_{f_b-q}.$$
2. With $e_i=\gcd(a,b,d_i)$, the SNF of $W$ is the Smith form of the diagonal multiset $\{e_i,\ ab/e_i\}_{i\le q}\cup\{a^{f_a-q},\,b^{f_b-q}\}$, obtained by sorting valuations prime by prime.
3. For a prime $p\mid g$: $\mathrm{rank}_{\mathbb F_p}W=\#\{i:p\nmid d_i\}=\#\{i: p\nmid e_i\}\le q$.

*Proof.*
1. $K=\ker(W-a)\cap\mathbb Z^f$ is a pure sublattice of rank $f_a$. Choose a basis of $\mathbb Z^f$ that extends a basis of $K$.
2. $W$ acts on $K$ as $a$. Also $(W-b)\mathbb Z^f$ is integral and killed by $W-a$, so it lies in $K$. Therefore $W$ acts on $\mathbb Z^f/K$ as $b$, and $W=\begin{psmallmatrix}aI&B\\0&bI\end{psmallmatrix}$.
3. Conjugating by $\mathrm{diag}(U,V)\in GL_f(\mathbb Z)$ replaces $B$ by $UBV^{-1}$. So we may take $B$ to be in Smith form $\mathrm{diag}(d_i)$; a permutation then gives the block sum in (1).
4. The SNF of $\begin{psmallmatrix}a&d\\0&b\end{psmallmatrix}$ is $(\gcd(a,b,d),\,|ab|/\gcd(a,b,d))$: the first entry is the gcd of the entries and the product is $|\det|$. This holds also when $ab=0$. That gives (2).
5. For $p\mid a$ and $p\mid b$, $W\equiv\begin{psmallmatrix}0&D\\0&0\end{psmallmatrix}$, which gives (3). ∎

The proof never uses the particular lattice. So the lemma applies to $X_n$ on **every** full-rank $\mathbb Z[S_n]$-invariant lattice of $S^\lambda_\mathbb Q$.

**Theorem C (criterion).** Let $\lambda$ have two corners, and let $W$ be the matrix of $X_n$ on any invariant lattice.
- **(i)** If $g=\gcd(a,b)=1$, then $\mathrm{SNF}(W)=(1^q,h^{|f_a-f_b|},|ab|^q)$. So Conjecture 7.4 and the remark both hold, **on every invariant lattice**.
- **(ii)** In general, Conjecture 7.4 holds $\iff$ $\mathrm{rank}_{\mathbb F_p}W=q$ for every prime $p\mid g$.

*Proof.*
- (i) Every $e_i=1$, and Lemma 1(2) gives the stated SNF.
- (ii), direction ⇐. If all the ranks equal $q$, every $e_i$ is coprime to $g$, so $e_i=1$, and the SNF is as in (i).
- (ii), direction ⇒. Suppose $g>1$. Then either $|a|,|b|\ge2$, or one of them is $0$ and the other has absolute value at least $2$; otherwise $g=1$. So the predicted SNF has exactly $q$ unit entries.
  - The number of unit SNF entries is $\#\{i:e_i=1\}$, because $|a|,|b|\ge2$ and $|ab|/e_i\ge \mathrm{lcm}(a,b)\ge2$ (or $=0$).
  - If some rank is $<q$, some $e_i>1$, so there are fewer than $q$ unit entries.
  - Therefore Conjecture 7.4 fails. ∎

**Corollary P (new infinite positive family, all lattices).** Conjecture 7.4 and the remark hold for $(\lambda,n)$ on every invariant lattice whenever $\lambda$ has two corners with coprime contents. Three examples:
- every $(n-3,3)$, since $b=1$;
- every two-row $(m+d,m)$ with $\gcd(d+1,m-2)=1$;
- every $(c_1^{r_1},c_2^{r_2})$ with $\gcd(c_1-r_1,\ c_2-r_1-r_2)=1$.

**Remark lemma.** Suppose $ab\ne0$, neither of $a,b$ divides the other, and Conjecture 7.4 fails. Then the remark fails as well.

*Proof.*
- Let $p\mid g$ with $\rho=\mathrm{rank}_{\mathbb F_p}W<q$.
- In the multiset of Lemma 1(2), the $q$ values $v_\ell(e_i)$ are all $\le v_\ell(g)$. Hence the $(\rho+1)$-st smallest $\ell$-valuation is $\le v_\ell(g)$ for every $\ell$, and so $\alpha_{\rho+1}\mid g$.
- At $p$, only $\rho$ entries have $v_p=0$, so $p\mid\alpha_{\rho+1}$. Thus $1<\alpha_{\rho+1}\le g<\min(|a|,|b|)$.
- Every product of eigenvalues is $1$ or at least $\min(|a|,|b|)$. So $\alpha_{\rho+1}$ is not a product of eigenvalues. ∎

The same argument applies whenever $\alpha_{\rho+1}$ is a divisor of $g$ that is not a product of eigenvalues. For example, if $g=p$ is prime and $p\notin\{|a|,|b|\}$, the entry $p$ breaks the remark.

---

## 2. Identifying the rank with a Specht-module homomorphism (standard lattice)

**Lemma 2.** Let $V_1\subseteq L$ be the $\mathbb Z$-span of the standard polytabloids $e_t$ with $n$ in row $r_1$ (the upper corner). Then $V_1=K=\ker(W-a)\cap L$. Moreover, for every prime $p$:
- $V_1/pV_1\cong S^{\mu_a}_{\mathbb F_p}$;
- $L/(V_1+pL)\cong S^{\mu_b}_{\mathbb F_p}$.

Both isomorphisms are of $\mathbb F_pS_{n-1}$-modules.

*Proof.*
- James's branching theorem (James, *The Representation Theory of the Symmetric Groups*, LNM 682, Thm 9.3) holds over any field. In the order of rows, $V_1\otimes F$ is the bottom of the Specht filtration of $S^\lambda_F\!\downarrow_{S_{n-1}}$, with $V_1\otimes F\cong S^{\mu_a}_F$ and quotient $S^{\mu_b}_F$.
- Take $F=\mathbb Q$. The sum $C_m$ of all transpositions of $S_m$ is central, and acts on $S^\nu_\mathbb Q$ by the content sum $c(\nu)$. Hence $X_n=C_n-C_{n-1}$ acts on $V_1\otimes\mathbb Q$ as $c(\lambda)-c(\mu_a)=a$.
- $V_1$ is spanned by part of a $\mathbb Z$-basis, so it is pure of rank $f_a$. So is $K$. Hence $V_1=K$.
- The two isomorphisms are the case $F=\mathbb F_p$.

Computational check: in `check_order.py` the $V_1$-columns of $W$ are exactly $a\,e_t$, and the complementary diagonal block is $bI$. This held for $(5,2),(3,1,1),(4,2,2),(3,3,1,1),(5,3,3),(7,5)$. ∎

**Proposition 3.** Let $p\mid g$. Then $\bar X_n$ kills $\bar K$ and maps $L/pL$ into $\bar K$. It therefore induces an $\mathbb F_pS_{n-1}$-homomorphism
$$\psi_p:\ S^{\mu_b}_{\mathbb F_p}\longrightarrow S^{\mu_a}_{\mathbb F_p},\qquad \mathrm{rank}_{\mathbb F_p}W=\mathrm{rank}\,\psi_p .$$
Moreover, $\mathrm{rank}_{\mathbb F_p}W$ equals the $\mathbb F_p$-rank of the submatrix $C[\text{std tabloids with } n \text{ in row } r_1,\ \text{std tableaux with } n\text{ in row } r_2]$ of $C=$ (coefficients of standard tabloids in $X_ne_t$).

*Proof.*
- $a\equiv0$, so $\bar X_n\bar K=0$.
- $(W-b)L\subseteq K$ and $b\equiv0$, so $\bar X_n(L/pL)\subseteq\bar K$.
- $X_n$ commutes with $S_{n-1}$, so $\psi_p$ is equivariant.
- For the matrix statement: restricting to the standard tabloids with $n$ in row $r_1$ is injective on $\bar K$. The reason is that the corresponding minor of the polytabloid matrix is unitriangular. In addition, the $V_1$-columns of $C$ are $a\cdot(\dots)\equiv0$.

`psi_check.log` agrees with the full rank of $C$ on 10 test cases. ∎

---

## 3. Theorem F: failure from heads of Specht modules

**Theorem F.** Let $\lambda$ have two corners and let $p$ be a prime with $p\mid\gcd(a,b)$. Suppose one of:
- **(i)** $f_a\le f_b$, and $\mu_a,\mu_b$ are both $p$-regular;
- **(ii)** $f_b\le f_a$, and $\mu_a',\mu_b'$ are both $p$-regular.

Then $\mathrm{rank}_{\mathbb F_p}W_{\lambda,n}<q$, so **Conjecture 7.4 fails** for $(\lambda,n)$. If in addition $ab\ne0$ and neither of $a,b$ divides the other, the **remark fails** too.

*Proof.* By Theorem C and Proposition 3, it suffices to show that $\psi=\psi_p$ is not of full rank.

(i) Full rank would mean $\psi$ is **onto** $S^{\mu_a}$.
- $\mu_a$ is $p$-regular, so $S^{\mu_a}$ has a unique maximal submodule $S^{\mu_a}\cap S^{\mu_a\perp}$, with simple quotient $D^{\mu_a}\ne0$. This is James's Submodule Theorem 4.8 together with Thm 4.9 and Lemma 10.4 / Thm 11.5 of LNM 682.
- So $D^{\mu_a}$ would be a simple quotient of $S^{\mu_b}$. Likewise the unique simple quotient of $S^{\mu_b}$ is $D^{\mu_b}$.
- Hence $D^{\mu_a}\cong D^{\mu_b}$. Distinct $p$-regular partitions give non-isomorphic $D$'s (James, Thm 11.5), so $\mu_a=\mu_b$. That is absurd.

(ii) Full rank would mean $\psi$ is **injective**.
- Dualising gives a surjection $(S^{\mu_a})^*\twoheadrightarrow (S^{\mu_b})^*$.
- By James 8.15, $(S^{\mu})^*\cong S^{\mu'}\otimes\mathrm{sgn}$. Tensoring with sgn gives a surjection $S^{\mu_a'}\twoheadrightarrow S^{\mu_b'}$.
- Apply the argument of (i) to the $p$-regular partitions $\mu_a'\ne\mu_b'$.

The remark statement is the Remark lemma. ∎

### Corollary T (two-row family, both directions)

Let $\lambda=(m+d,m)$ with $d\ge2$ and $m\ge3$. Then $a=m+d-1$, $b=m-2$, and $g=\gcd(d+1,m-2)$.
- $f_a\le f_b\iff m\ge d(d+1)/2$. This follows from the ratio $f^{(N-m,m)}/f^{(N-m+1,m-1)}=d(m+d+1)/(m(d+2))$ with $N=2m+d-1$.
- Both $\mu_a=(m+d-1,m)$ and $\mu_b=(m+d,m-1)$ have distinct parts when $d\ge2$, so they are $p$-regular for every $p$.

Hence:

> **If $g>1$ and $m\ge d(d+1)/2$, Conjecture 7.4 fails for $((m+d,m),n)$. If moreover $(m-2)\nmid(d+1)$, the eigenvalue-product remark fails as well.**

By Theorem F(ii), the same conclusions hold for the conjugate shapes $(2^m,1^d)$. There $\mu_{a}^{\lambda'}{}'=\mu_b^\lambda$, so the hypotheses are identical.

Explicit infinite families:
- **(T1)** $d=2$ and $m\equiv2\pmod 3$, $m\ge5$, i.e. $\lambda=(m+2,m)$ with $n=2m+2$:
  - Conjecture 7.4 fails, with eigenvalues $m+1,\,m-2$ and $g=3$;
  - for $m\ge8$ the remark also fails, with the entry $3$ (here $b=m-2\ne3$).
  - Instances: $(7,5)$ at $n=12$ (computed), $(10,8)$ at $n=18$, $(13,11)$ at $n=24$, …
- **(T2)** $d=3$ and $m$ even, $m\ge6$, i.e. $\lambda=(m+3,m)$ with $n=2m+3$ odd:
  - Conjecture 7.4 fails, with eigenvalues $m+2,\,m-2$;
  - for $m\ge8$ the remark fails, because $g\in\{2,4\}<m-2$;
  - for $m=6$ (the shape $(9,6)$) the remark also fails, by computation: the SNF contains the entry $2$, with eigenvalues $8,4$.
- More generally, any $d\ge2$, any prime $p\mid d+1$, and any $m\equiv2\pmod p$ with $m\ge d(d+1)/2$ gives a failure.

Here Conjecture 7.4 and the remark fail **at primes other than the ones in Theorem A**, and on two-row shapes far from $(n-2,2)$.

**Theorem A in this language.** For $\lambda=(n-2,2)$ we have $b=0$, $a=n-3$, and $f_a>f_b$. The rank of $\psi_p$ is $n-2=q$ for odd $p$, and $n-3$ for $p=2$ when $n$ is odd (round 1). So Theorem C recovers Theorem A's verdicts.

**Computed two-row picture** (`tworow_sweep.log`, every two-row shape with $g>1$ and $5\le n\le17$; 28 (shape, $p$) cases):
- deficient ($\Rightarrow$ Conjecture 7.4 fails) in every case with $m\ge3$ and $d\ge2$, including all cases outside the region of Corollary T: $(7,4),(9,4),(11,4),(10,5),(13,4),(11,6)$;
- full rank (Conjecture 7.4 holds) for $d=1$ [$(5,4),(7,6),(9,8)$, where $\mu_a=(m,m)$ is not 2-regular], and for $m=2$ with $p$ odd;
- no violation of Corollary T.

**Conjecture (two-row classification, $k=n$).** For $\lambda=(m+d,m)$, Conjecture 7.4 fails iff some prime $p\mid\gcd(d+1,m-2)$ satisfies one of:
- $m\ge3$ and $d\ge2$;
- $m=2$ and $p=2$.

The case $m=2$ is Theorem A, proved. The region $m\ge d(d+1)/2$ is proved by Corollary T. The rest is verified for $n\le17$.

### Three-row and other instances (Theorem F, solver `psi_rank.py`, `psi_big.log`)

| $\lambda$ | $n$ | $a,b$ | $p$ | criterion | $f_a,f_b$ | $\mathrm{rank}_{\mathbb F_p}$ | $q$ |
|---|---|---|---|---|---|---|---|
| (6,3,3) | 12 | 5,0 | 5 | F(i) | 660, 990 | 605 | 660 |
| (3,3,3,1,1,1) | 12 | 0,−5 | 5 | F(ii) | 990, 660 | 605 | 660 |
| (7,3,3) | 13 | 6,0 | 3 | F(i) | 1650, 1925 | 1310 | 1650 |
| (7,3,3) | 13 | 6,0 | 2 | (computed) | | 1188 | 1650 |
| (8,3,3) | 14 | 7,0 | 7 | F(ii) | 3575, 3432 | 2496 | 3432 |

For $(7,3,3)$, every nonzero invariant factor divides $6$ (Lemma 1, $b=0$), and $\rho_2=1188<\rho_3=1310$. So the SNF is
$$(1^{1188},\,2^{122},\,6^{340},\,0^{1925}).$$
The entry $2$ is not a product of the eigenvalues $6,0$, so the **remark fails at $(7,3,3)$, $n=13$**.

---

## 4. Computed SNFs (via Lemma 1, cross-checked by a direct SNF where $f\le400$)

| $\lambda$ | $n$ | eigenvalues | SNF | Conj 7.4 prediction | remark |
|---|---|---|---|---|---|
| (7,5) | 12 | 6, 3 | $(1^{131},3^{34},6^{1},18^{131})$ (direct SNF agrees) | $(1^{132},3^{33},18^{132})$ | holds |
| (9,6) | 15 | 8, 4 | $(1^{572},2^{365},4^{64},8^{64},16^{365},32^{572})$ | $(1^{1001},32^{1001})$ | **fails (2)** |
| (7,3,3) | 13 | 6, 0 | $(1^{1188},2^{122},6^{340},0^{1925})$ | $(1^{1650},0^{1925})$ | **fails (2)** |

Note on $(7,3,3)$: $q=f_a=1650$ and $h=|b|=0$, so the prediction is $(1^{1650},0^{275},0^{1650})=(1^{1650},0^{1925})$.

For $(9,6)$, the counts are $\rho_2=572$ and $\#\{v_2\le1\}=937$, from the kernel-lift method (solver `big_instances.py`; independent verifier below). Every invariant factor divides $32$, because $W(W-12)=-32I$.

**$(10,8)$, $n=18$** (`psi_10_8.log`, solver only). The eigenvalues are $9,6$, $g=3$, $f_a=4862$, $f_b=7072$, and $\mathrm{rank}_{\mathbb F_3}\psi=4861<q=4862$. Since $v_3(g)=1$, Lemma 1 gives
$$\mathrm{SNF}=(1^{4861},3^{1},6^{2210},18^{1},54^{4861}),\qquad\text{prediction }(1^{4862},6^{2210},54^{4862}).$$
The entries $3$ and $18$ are not products of $9$ and $6$, so the **remark fails**. This is family T1 at $m=8$.

**$(11,8)$, $n=19$** (family T2, $m=8$). Its rank computation timed out at 300 s (`psi_11_8.log`, exit 124). Here the failure rests on Corollary T alone.

## 5. Scope and caveats

- Theorem F and Corollary T concern Stanley's standard lattice. Theorem C(i) and Corollary P hold on every lattice.
- Theorem F uses three published results from James, LNM 682: the branching theorem 9.3, the Submodule Theorem 4.8 with the simple-head and distinctness results (4.9, 10.4, 11.5), and the duality 8.15. Its other ingredients are proved here.
- The two-row classification conjecture outside the region $m\ge d(d+1)/2$ is supported only by computation for $n\le17$.
