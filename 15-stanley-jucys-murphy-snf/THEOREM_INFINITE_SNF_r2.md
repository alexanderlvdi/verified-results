# Jucys–Murphy Smith forms on Specht lattices: two infinite families, proved (round 2)

Setting (Stanley, arXiv:1602.00166 §7; Grinberg's reading): $W_{\lambda,k}$ is the matrix of $X_k=\sum_{i<k}(i\,k)$ on the integral Specht module $S^\lambda_\mathbb Z$ in the standard-polytabloid basis. Throughout, $k=n$.
**Conjecture 7.4** says $\alpha_{f-r+1}=\pm\prod_{(i,j)\in S_r}(j-i)$, where $S_r$ is the set of cells that $n$ occupies in at least $r$ SYT.
**The remark** says every SNF entry is a product of eigenvalues.

Round 1 proved Theorem A below. This round adds three things:
- **Theorem B\***: lattice independence for *every* $n$. It is now proved with no citation; round 1 relied on James's theorem and on computation for $n\equiv1\pmod4$.
- **Theorem H**: a closed-form SNF for *every hook* $(n-k,1^k)$ at $k=n$. It gives an exact criterion for when Conjecture 7.4 fails and an exact criterion for when the remark fails. This yields a 2-parameter infinite family of failures of the remark, including failures at **odd primes**.
- A correction of round 1's Proposition C lattice counts (they were inflated by one).

---

## Part I. $\lambda=(n-2,2)$, $k=n$

Notation: $m=n-3$, $f=n(n-3)/2$, $c=(n^2-7n+8)/2$, $E=E(K_n)$.

**Theorem A** (round 1, proof in `../round_1/THEOREM_INFINITE_SNF.md`). On $L=S^{(n-2,2)}_\mathbb Z=\{x\in\mathbb Z^E:\partial x=0\}$, where $\partial$ is the unsigned vertex-sum map, we have $W^2=mW$ and
$$\mathrm{SNF}=(1^{n-3},2,m^c,0^{n-2})\ (n\text{ odd}),\qquad (1^{n-2},m^c,0^{n-2})\ (n\text{ even}).$$

**Theorem B\*** (new). Let $n\ge 7$ and let $\Lambda\subset S^{(n-2,2)}_\mathbb Q$ be *any* full-rank $\mathbb Z[S_n]$-invariant lattice. Then the SNF of $X_n$ on $\Lambda$ equals the Theorem A formula. Consequences:
- For every odd $n\ge7$, Conjecture 7.4 and the eigenvalue remark fail on every lattice.
- For every even $n$, Conjecture 7.4 holds on every lattice.
- The same statements hold for $(2,2,1^{n-4})$. The reason: $S^{\lambda'}_\mathbb Q\cong S^\lambda_\mathbb Q\otimes\mathrm{sgn}$ has the same invariant lattices, and $X_n$ acts on them as $-X_n$.

### Proof

**Step 0 (reduction).** The integral SNF is the product of the $p$-local SNFs. The Lemma of Theorem A (any lattice with $W^2=mW$) gives two facts on $\Lambda$: there are exactly $n-2$ zeros, and every nonzero entry divides $m$. So only primes $p\mid m$ matter. We may work with $\Lambda_{(p)}$ and scale so that $\Lambda\subseteq L$ and $\Lambda\not\subseteq pL$.

**Lemma 1 ($p$ odd, $p\nmid(n-1)(n-2)$; in particular every odd $p\mid n-3$).** $L/pL$ is an irreducible $\mathbb F_p S_n$-module.

*Proof.* Since $L$ is saturated in $\mathbb Z^E$, $L/pL$ embeds in $\ker(\bar\partial)\subseteq\mathbb F_p^E$. For odd $p$, the unsigned incidence matrix of the non-bipartite connected graph $K_n$ has rank $n$, so both sides have dimension $|E|-n=f$ and $L/pL=\ker\bar\partial$.

Let $0\ne x\in U$, where $U$ is a submodule.
1. *Find $a,b$ with $d\ne0$.* For $a\neq b$ put $y=x-(ab)x$. Then $y=\sum_{c\ne a,b}d_c(e_{ac}-e_{bc})$ with $d_c=x_{ac}-x_{bc}$. Moreover $\sum_c d_c=-x_{ab}+x_{ab}=0$, by the vertex sums at $a$ and $b$. If $d=0$ for every pair $a,b$, then $x$ is constant, say $x=\kappa\mathbf 1$. Then $\bar\partial x=(n-1)\kappa\mathbf 1=0$ forces $\kappa=0$, since $p\nmid n-1$. So some pair has $d\neq0$.
2. *Find $c,e$ with $d_c\ne d_e$.* If all $d_c$ were equal, then $(n-2)d_c=0$ would force $d=0$, since $p\nmid n-2$. So pick $c,e$ with $d_c\ne d_e$.
3. *Get a polytabloid.* Then $y-(ce)y=(d_c-d_e)\,(e_{ac}-e_{bc}-e_{ae}+e_{be})$. This is a nonzero multiple of a polytabloid. Polytabloids form one $S_n$-orbit up to sign and span $L/pL$, so $U=L/pL$. ∎

**Lemma 2 ($p=2$, $n$ odd).** $L/2L=C^+:=\{$even subgraphs of $K_n$ with an even number of edges$\}$. Every submodule $U\not\subseteq\langle\mathbf 1_E\rangle$ equals $C^+$. Hence:
- if $n\equiv3\pmod4$, then $C^+$ is irreducible, because $|E|$ is odd and so $\mathbf 1_E\notin C^+$;
- if $n\equiv1\pmod4$, then $T=\langle\mathbf 1_E\rangle$ is the unique proper nonzero submodule, and $D=C^+/T$ is simple of dimension $f-1$.

*Proof.* For $x\in L$, $\sum_e x_e=\tfrac12\sum_v(\partial x)_v=0$, so $L/2L\subseteq C^+$. A triangle shows $C^+\subsetneq C$. Hence $\dim C^+=|E|-n=f$, and $L/2L$ (saturated) is all of $C^+$.

Let $x\in U\setminus\{0,\mathbf 1_E\}$.
1. *A double star.* $x$ is not fixed by every transposition, so some $y=x+(ab)x\ne0$. This $y$ is the double star $\sum_{c\in S}(e_{ac}+e_{bc})$, with $S=\{c:x_{ac}\ne x_{bc}\}$. Since $y\in C^+$, $|S|=\deg_a y$ is even and nonzero.
2. *A vertex outside.* $n-2$ is odd, so there is a vertex $e\notin S\cup\{a,b\}$.
3. *A 4-cycle.* For $c\in S$, $y+(ce)y=e_{ac}+e_{bc}+e_{ae}+e_{be}$ is a 4-cycle, which is a polytabloid mod 2. Hence $U=C^+$. ∎

**Lemma 3 (rank of $\bar X_n$ on $D$).** For $x\in C^+$ one has $(\bar X_n x)_{jn}=x_{jn}+\sum_{i\ne j,n}x_{ij}=\deg_j x\equiv0$. So $\bar X_n(C^+)$ vanishes on the star of $n$ and does not contain $\mathbf 1_E$. The 2-local form of Theorem A gives $\mathrm{rank}_{\mathbb F_2}\bar X_n|_{L/2L}=n-3$. Therefore $\mathrm{rank}\,\bar X_n|_D=n-3$ and $\bar X_nT=0$, because $X_n$ acts on $T$ by $n-1\equiv0$.

**Lemma 4 (lattice classification, $n\equiv1\pmod 4$, 2-locally).** By Brauer–Nesbitt (Curtis–Reiner, *Methods* I, 16.16), every $\Lambda/2\Lambda$ has composition factors $\{T,D\}$, which are non-isomorphic. Hence $\Lambda/2\Lambda$ is one of three types:
- (b) uniserial with socle $T$;
- (c) uniserial with socle $\cong D$;
- (s) $T\oplus D$.

Claims:
- If $\Lambda$ is of type (b), then $\Lambda$ is homothetic to $L$.
- If $\Lambda$ is of type (c), then $\Lambda$ is homothetic to $L^\#$, the dual for the dot product of $\mathbb Z^E$.

*Proof.* Scale so that $\Lambda\subseteq L$ and $\Lambda\not\subseteq 2L$. Define $L_0=L$, and let $L_{j+1}$ be the preimage in $L_j$ of the $T$-submodule of $L_j/2L_j$, whenever that submodule exists. For $j\ge1$, $L_j/2L_j$ contains $2L_{j-1}/2L_j\cong L_{j-1}/L_j\cong D$, so it is of type (s) or (c).

Suppose $\Lambda\subseteq L_j$. Then $(\Lambda+2L_j)/2L_j$ is nonzero, because $2L_j\subseteq2L$. There are three possibilities:
1. It is everything. Then $\Lambda=L_j$ by Nakayama. For $j\ge1$ this contradicts type (b); for $j=0$ we get $\Lambda=L$.
2. It is the $D$-submodule $2L_{j-1}/2L_j$. Then $\Lambda\subseteq2L$, a contradiction.
3. It is $T$. Then $\Lambda\subseteq L_{j+1}$.

Since $[L:L_j]\ge2^j$, case 3 cannot happen forever. Hence $\Lambda=L$.

For type (c), apply this to $\Lambda^\#$. (The duality $\Lambda\mapsto\Lambda^\#$ swaps socle and head because $\Lambda^\#/2\Lambda^\#\cong(\Lambda/2\Lambda)^*$.) ∎

**Conclusion for $n\equiv1\pmod4$.** We have $v_2(m)=1$, so the 2-local SNF on $\Lambda$ is $(1^\rho,2^{f-n+2-\rho},0^{n-2})$ with $\rho=\mathrm{rank}_{\mathbb F_2}\bar X_n|_{\Lambda/2\Lambda}$. By type:
- type (b): $\rho=n-3$, by Theorem A;
- type (c): $X_n$ is self-adjoint for the invariant form, so its matrix on $L^\#$ is $W^{T}$, which has the same SNF;
- type (s): $\rho=\mathrm{rank}|_T+\mathrm{rank}|_D=0+(n-3)$. Both summands are submodules and hence $\bar X_n$-stable.

So the 2-part is always the Theorem A 2-part.

**All other cases.**
- Odd $p\mid m$: Lemma 1 gives $\Lambda_{(p)}=p^jL_{(p)}$.
- $p=2$ with $n\equiv3\pmod4$: Lemma 2 gives the same.
- Even $n$: $m$ is odd, and Lemma 1 applies to every $p\mid m$.

∎

This makes the round-1 citation of James LNM 682, Thm 23.13 unnecessary. The theorem is now self-contained apart from Brauer–Nesbitt and the standard local-global SNF principle.

**Computational confirmation** (`lattice_graph.py`, FLINT; `verify_infinite_snf.py lattices`, pure Python):
- For $n=9,13,17,21$, the invariant $\mathbb Z_{(2)}$-lattices up to scaling form a **path**, with ends $L$ (type b) and $L^\#$ (type c) and all interior lattices of type (s).
- The number of classes is $v_2(n-1)$: 3, 2, 4, 2.
- $\mathrm{rank}_{\mathbb F_2}\bar X_n=n-3$ on every lattice, and the SNF is the same on every lattice.

*Correction to round 1:* Proposition C reported 4, 3, 5, 3 classes. Its log lists two "(trivial sub:1, quot:0)" lattices for each $n$. The type-(b) class is unique (Lemma 4), so these were the same class counted twice by a faulty canonical form. Its SNF conclusions are unaffected.

---

## Part II. Hooks $\lambda=(n-k,1^k)$, $k=n$

Notation: $\alpha=n-k-1$, $\beta=-k$ (the two contents available to $n$), and
$$r=\tbinom{n-3}{k-1},\quad s=\tbinom{n-3}{k},\quad t=\tbinom{n-3}{k-2}.$$
Let $g=\gcd(\alpha,k)=\gcd(n-1,k)$, $\ell=\mathrm{lcm}(\alpha,k)$, $\mu=\min(s,t)$, $\nu=|s-t|$, and $h=\alpha$ if $s>t$, else $h=k$.

**Theorem H.** For $n\ge4$ and $1\le k\le n-2$:
1. $W_{(n-k,1^k),n}$ is equivalent over $\mathbb Z$ to $\mathrm{diag}(1^{r},(\alpha k)^{r},\alpha^{s},k^{t})$. In particular $(W-\alpha)(W-\beta)=0$.
2. For $2\le k\le n-3$:
$$\mathrm{SNF}(W_{(n-k,1^k),n})=\bigl(1^{r},\ g^{\mu},\ h^{\nu},\ \ell^{\mu},\ (\alpha k)^{r}\bigr).$$
3. Conjecture 7.4 holds for $((n-k,1^k),n)$ **iff $\gcd(n-1,k)=1$**. (For $k\in\{1,n-2\}$ it always holds.)
4. The eigenvalue-product remark holds **iff $\gcd(n-1,k)\in\{1,\,k,\,n-k-1\}$**. When it fails, the entries $g$ and $\ell$ are not $\pm$ products of eigenvalues.

**Corollaries (infinite families).**
- $k=2$, $n$ odd: Conjecture 7.4 fails and the remark holds. This proves round 1's conjectural $p=2$ family.
- $k=3$, $n\equiv1\pmod3$: Conjecture 7.4 fails, at $p=3$. This proves round 1's conjectural $p=3$ family. For example, $n=13$ gives $(1^{45},3^{10},9^{120},27^{45})$.
- **Remark fails, $p=2$:** $k=4$ and $n\equiv3\pmod4$, $n\ge11$. Here $\alpha=n-5\equiv2\pmod4$, $g=2$, and the SNF has entries $2$ and $2\alpha$. For example, $n=11$: $(1^{56},2^{28},6^{42},12^{28},24^{56})$ with eigenvalues $6,-4$.
- **Remark fails at an odd prime $p$:** $k=p^2$ and $n=p^2+1+pu$ with $u\ge2$, $p\nmid u$. Then $g=p$, and the entry $p$ is not a product of $pu$ and $p^2$. The smallest case is $p=3$: $(n,k)=(16,9)$, or its conjugate $(16,6)$, with SNF $(1^{1287},3^{715},9^{1001},18^{715},54^{1287})$ and eigenvalues $9,-6$ (or $6,-9$).
- Conjugation $k\leftrightarrow n-1-k$ maps the family to itself.

### Proof of Theorem H

**(a) Model.** Let $A=\{v\in\mathbb Z^n:\sum v=0\}$. Map tabloids of shape $(n-k,1^k)$ to $\Lambda^k\mathbb Z^n$ by $\{t\}\mapsto\delta_{t_{2,1}}\wedge\dots\wedge\delta_{t_{k+1,1}}$. This map is $S_n$-equivariant. It sends a polytabloid with first column $(a,x_1,\dots,x_k)$ to $\pm k!\,\omega$, where $\omega=\bigwedge_i(\delta_{x_i}-\delta_a)$. The standard polytabloids ($a=1$, $x_i\in\{2..n\}$) therefore go to a $\mathbb Z$-basis of $\Lambda^kA$. So $S^{(n-k,1^k)}_\mathbb Z\cong\Lambda^kA$ as $\mathbb Z S_n$-lattices.

The verifier independently builds the actual polytabloids in $M^\lambda$, for $n\le11$. It confirms the resulting SNFs, so this identification is checked numerically as well.

**(b) $X_n$ in block form.** Let $e_i=\delta_i-\delta_n$ for $i<n$; these form a basis of $A$. Let $A'=A\cap\mathbb Z^{[n-1]}$. Then $\Lambda^kA=\Lambda^kA'\oplus(\Lambda^{k-1}A')\wedge e_1$.

For $v\in A'$ we have $(i\,n)v=v-v_ie_i$ and $\sum_{i<n}v_ie_i=v$. Hence:
- $X_n\omega=(n-1)\omega-k\omega=\alpha\omega$ for $\omega\in\Lambda^kA'$.
- $X_n(z\wedge e_1)=\beta\, z\wedge e_1-z\wedge b$ for $z\in\Lambda^{k-1}A'$, where $b=\sum_{i=2}^{n-1}(\delta_i-\delta_1)\in A'$. This uses $(i\,n)e_1=e_1-e_i$ for $i\ne1$, $(1\,n)e_1=-e_1$, and $\sum_{i<n}e_i=(n-1)e_1+b$.

So
$$W\sim\begin{pmatrix}\alpha I_{a}&-B\\0&\beta I_{b'}\end{pmatrix},\qquad B=(z\mapsto z\wedge b).$$

**(c) Reduce to blocks.** $b$ is primitive in $A'$, so extend it to a basis $b=g_1,g_2,\dots,g_{n-2}$ of $A'$. In the wedge bases, $B$ sends $g_J\mapsto\pm g_{J\cup\{1\}}$ when $1\notin J$ and sends $g_J\mapsto 0$ when $1\in J$. After permuting rows and columns and changing signs, $W$ is a direct sum of:
- $r$ blocks $\begin{psmallmatrix}\alpha&\mp1\\0&\beta\end{psmallmatrix}$, each $\sim\mathrm{diag}(1,\alpha\beta)$;
- $s$ copies of $(\alpha)$;
- $t$ copies of $(\beta)$.

This proves (1).

**(d) Sort valuations.** For (2), sort the $p$-adic valuations prime by prime, writing $u=v_p(\alpha)$ and $w=v_p(k)$. The sorted list is $0^r,\ \min(u,w)^{\#},\dots,\ (u+w)^r$. Reading off positions gives $1^r$, then $g^{\mu}$, then $h^{\nu}$, then $\ell^\mu$, then $(\alpha k)^r$.

**(e) Compare with Conjecture 7.4.** The entry $n$ sits at content $\alpha$ in $a=\binom{n-2}{k}=r+s$ SYT and at content $\beta$ in $b=\binom{n-2}{k-1}=r+t$ SYT. So the prediction is $(1^{\min(a,b)},h^{\nu},(\alpha k)^{\min(a,b)})$. This equals (2) iff $g=1$, because $\min(a,b)=r+\mu$ and $\mu\ge1$ for $2\le k\le n-3$. This proves (3).

**(f) The remark.** $g$ divides both $\alpha$ and $k$, so $g=\alpha^ik^j$ forces $g\in\{1,\alpha,k\}$. If $g\notin\{1,\alpha,k\}$, then $\ell=\alpha k/g$ is a common multiple of $\alpha$ and $k$ with $\ell<\alpha k$, so it is not $\alpha^ik^j$: having $k^j\mid$ would force $k\mid\alpha$. Conversely, if $g\in\{1,\alpha,k\}$, all five entries are products of eigenvalues. This proves (4). ∎

**Computational confirmation.** Direct matrices of $X_n$ on $\Lambda^kA$, exact SNF:
- `hook_family.py`: every $(n,k)$ with $4\le n\le16$ and $f\le1001$ matches Theorem H(1)–(2), including the remark failures at $(11,4),(11,6),(15,4),(15,10)$.
- `oddprime_instance.py`: at $(16,6)$, $f=5005$, an exact $\mathbb F_2/\mathbb F_3$ rank and Bockstein check confirms 715 entries equal to $3$.
- `verify_infinite_snf.py hook`: actual polytabloids, $n\le11$.
- `hook_remark_scan.py`: the closed form against criteria (3)–(4), for all $n\le70$.

**Scope.** Theorem H concerns the standard-polytabloid lattice, which is Stanley's $W_{\lambda,k}$. Lattice independence for hooks is not proved here.
