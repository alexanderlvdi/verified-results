# Proof that $\operatorname{ex}(Q_7, C_4) = 304$

**Theorem.** The Turán number of the 4-cycle $C_4$ in the 7-dimensional hypercube $Q_7$ is
$$\operatorname{ex}(Q_7, C_4) = 304,$$
resolving the gap between the lower bound $\operatorname{ex}(Q_7, C_4) \ge 304$ (Minamoto 2026, `arXiv:2603.29127`, who also proved $g(7) = 304$ in the odd-square subclass) and the elementary subcube-averaging upper bound $\operatorname{ex}(Q_7, C_4) \le \frac{14}{6}\operatorname{ex}(Q_6, C_4) = 308$ derived from $\operatorname{ex}(Q_6, C_4) = 132$ (Harborth--Nienborg 1994).

---

## 1. Lower Bound: $\operatorname{ex}(Q_7, C_4) \ge 304$

Three explicit $304$-edge $C_4$-free subgraphs of $Q_7$ are archived and independently verified (`verify_q7_proof.py`):
- `ref_r5/recon_304_00.txt` (304 distinct $Q_7$ edges, 0 four-cycles)
- `ref_r5/hit304_ctrl.txt` (304 distinct $Q_7$ edges, 0 four-cycles)
- `ref_r5/sym_304_25.txt` (304 distinct $Q_7$ edges, 0 four-cycles)

---

## 2. Upper Bound Proof Structure: $\operatorname{ex}(Q_7, C_4) \le 304$

Assume for contradiction that $G \subseteq E(Q_7)$ is $C_4$-free with $|G| \ge 305$. Deleting arbitrary edges preserves $C_4$-freeness, so we may assume $|G| = 305$. Let $c_k$ ($k \in \{0,\dots,6\}$) denote the number of edges of $G$ in coordinate direction $k$, so $\sum_{k=0}^6 c_k = 305$.

### Step A: Complete Inductive Enumeration of $Q_k$ Subgraphs up to $Q_6$ (`lev2.cpp`)

For any $C_4$-free $H \subseteq Q_k$ with $E \ge t$ edges, its sparsest direction $d$ satisfies $c_d \le \lfloor E/k \rfloor$. Deleting direction $d$ yields two $C_4$-free $Q_{k-1}$ halves $A, B$ with
$$|A| + |B| = E - c_d \ge E - \lfloor E/k \rfloor \ge t - \lfloor t/k \rfloor,$$
since $E \mapsto E - \lfloor E/k \rfloor = \lceil E(k-1)/k \rceil$ is non-decreasing. Because $|A|, |B| \le \operatorname{ex}(Q_{k-1}, C_4)$, both halves must contain at least
$$\text{halfmin}(k, t) = t - \lfloor t/k \rfloor - \operatorname{ex}(Q_{k-1}, C_4)$$
edges. Up to $\operatorname{Aut}(Q_k)$, we align $d = k-1$, $|A| \ge |B|$, map $A$ to its $\operatorname{Aut}(Q_{k-1})$ canonical representative, loop over all $g \in \operatorname{Aut}(Q_{k-1})$ acting on $B$, and enumerate all independent sets $M \subseteq V(Q_{k-1})$ in $A \cap gB$ of size $\ge t - |A| - |B|$ and $\le \min_{d'} (A_{d'} + (gB)_{d'})$.

Running `lev2.cpp` with exact canonicalization (`canonmode = -1`, zero hash approximation) from all $2^4 - 1 = 15$ $C_4$-free subgraphs of $Q_2$ yields:
- $Q_2$ (all non-empty $C_4$-free): **4** classes, $\operatorname{ex}(Q_2, C_4) = 3$.
- $Q_3$ ($t = 6$, $\text{halfmin} = 1$): **45** classes, $\operatorname{ex}(Q_3, C_4) = 9$.
- $Q_4$ ($t = 19$, $\text{halfmin} = 6$): **27,187** classes, $\operatorname{ex}(Q_4, C_4) = 24$.
- $Q_5$ ($t = 54$, $\text{halfmin} = 20$): **40,304** classes, $\operatorname{ex}(Q_5, C_4) = 56$.
- $Q_6$ ($t = 131$, `maxonly = 1`, $\text{halfmin} = 54$): **2,333** maximal classes:
  - **122** classes of size $132$,
  - **2,211** classes of size $131$,
  - $\operatorname{ex}(Q_6, C_4) = 132$.

Reproduced independently on `ora1:/tmp/q7_audit/` and verified canonically identical (`diff -u` empty) to `ref_r4/q6_max_ge131.txt`.

### Step B: Exclusion of $c_{\min} \le 42$ (`pair.cpp` and `tight.cpp`)

Along any direction $k$ with $Q_6$ halves $T, B$, the $C_4$-free condition on direction-$k$ edges $M \subseteq V(Q_6)$ is precisely that $M$ is an independent set in $T \cap B$, so
$$|G| \le \operatorname{val}(T, B) := |T| + |B| + \alpha(T \cap B).$$
Adding one edge to $T$ or $B$ increases $|T|+|B|$ by $1$ and decreases $\alpha(T \cap B)$ by at most $1$, so $\operatorname{val}(T, B)$ is monotone under enlarging $T, B$ to maximal $C_4$-free $Q_6$ subgraphs $T', B'$.

1. **Case $c_k \le 41$ (`(132, 132)`):** Here $|T| + |B| = 305 - c_k \ge 264$, forcing $|T'| = |B'| = 132$. Checking all $\binom{122+1}{2} = 7,503$ pairs over all $46,080$ automorphisms $g \in \operatorname{Aut}(Q_6)$ via `pair.cpp` (reproduced on `ora1`) gives $\max \operatorname{val} = 304 < 305$. Thus **$c_k \ge 42$ for all $k \in \{0,\dots,6\}$**.
2. **Case $c_k = 42$ (`(max-131, 132)`):** Here $|T| + |B| = 263$, so maximal closures must have sizes $(132, 132)$ (already excluded) or $(131, 132)$. All $2,211 \times 122 = 269,742$ pairs were checked via `pair.cpp` in rounds 3–4 ($\max \operatorname{val} = 304$) and independently re-verified on `ora1` via `tight.cpp` (`target=305, sumreq=263`, since $c_e \ge 42$ for every direction $e$): **0 hits**. Thus **$c_k \ge 43$ for all $k \in \{0,\dots,6\}$**.

### Step C: Exclusion of $c_k = 43$ with $(131, 131)$ Split (`tight.cpp`)

Suppose some direction $k$ has $c_k = 43$ and halves of sizes $(131, 131)$. If either half enlarges to a $132$-class, it is excluded by Step B. Otherwise both maximal closures $T', B'$ have size $131$ (`|T'| + |B'| = 262`), $\alpha(T' \cap gB') \ge 43$, and for every $Q_6$ direction $e \in \{0,\dots,5\}$, $T'_e + (gB')_e \ge T_e + B_e = c_e \ge 43$. Checking all $\binom{2211+1}{2} = 2,445,366$ pairs via `tight.cpp` (`target=305, sumreq=262`) yields **0 hits** (round 4 and `ora1` reproduction).

### Step D: Exclusion of $(132, 130)$ via $k \ge 3$ Lemma and Exact SAT Sweep (`glue_fast.py`)

**Lemma ($k \ge 3$).** Since $\sum_{k=0}^6 c_k = 305$ and every $c_k \ge 43$, if $m$ directions have $c_k = 43$ then $43m + 44(7-m) = 308 - m \le 305$, so $m \ge 3$.

Thus $G$ has at least two distinct count-$43$ directions $i \neq j$. Each must split $G$ into $(132, 130)$ halves, so $G$ contains two $132$-edge $Q_6$ halves $H_i = \{x_i = a\}$ and $H_j = \{x_j = b\}$, overlapping on the $Q_5$ quarter $\{x_i = a, x_j = b\}$.

Up to $\operatorname{Aut}(Q_7)$:
- The $1,464$ $(T, \text{dir}, \text{side})$ $Q_5$-halves of the $122$ $132$-classes fall into $180$ $\operatorname{Aut}(Q_5)$-classes and $1,027$ $\operatorname{Aut}(T)$-orbit representatives (`audit_chain/verify_halves_reps.py`).
- Accounting for $\operatorname{Aut}(T)$-orbits and $(i,a) \leftrightarrow (j,b)$ symmetry reduces all possible gluings $H_i \cup H_j$ to exactly **45,388** instances (`reps.pkl`, `halves.pkl`, `m132.txt`).
- Fixing $H_i \cup H_j$ leaves exactly **144 free edges** ($32$ in direction $i$, $32$ in direction $j$, $80$ in the opposite $Q_5$ quarter).

Each of the $45,388$ instances is encoded in `sweep/glue_fast.py` using `Cadical153` + `EncType.totalizer` enforcing:
1. All $Q_7$ 4-cycles forbidden;
2. Exact direction-$6$ and direction-$j$ counts ($43 - c_d(U)$ and $43 - c_j(T)$);
3. Opposite $Q_5$ quarter edge count $\ge \text{need}$ and $\le 56 = \operatorname{ex}(Q_5, C_4)$;
4. Remaining directions $k \notin \{j, 6\}$ satisfy $c_k \ge 43$ (valid by Step B).

**Controls (`sweep/ctrl_fast.py`):** 6/6 positive controls (known $304$-edge graphs with two $Q_6$ halves fixed, `target=304, min_ck=40`) return `SAT` with valid $304$-edge $C_4$-free graphs; 6/6 negative controls (`target=305, min_ck=43`) return `UNSAT` or `PRUNE_size`.

**Exhaustive Sweep (`results/shard_00.log .. shard_19.log`):**
- Partitioned cleanly across 20 disjoint contiguous shards covering `[0, 45388)`:
  - `ora1` (8 shards, `[0, 18160)`), `ora2` (10 shards, `[18160, 40850)`), `gcp2` (2 shards, `[40850, 45388)`).
- **45,388 / 45,388** unique instances decided, **0** missing, **0** duplicates:
  - `UNSAT`: **44,470**
  - `PRUNE_size` ($\text{need} > 56 = \operatorname{ex}(Q_5, C_4)$): **918**
  - `WIN` (`SAT` at 305): **0**

Hence no $305$-edge $C_4$-free subgraph of $Q_7$ exists, completing the proof that $\operatorname{ex}(Q_7, C_4) = 304$. $\blacksquare$
