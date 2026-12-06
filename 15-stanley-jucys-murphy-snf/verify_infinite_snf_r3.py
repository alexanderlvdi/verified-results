#!/usr/bin/env python3
"""Independent verifier, round 3.  Pure Python standard library; shares NO code with
twocorner.py / psi_rank.py / big_instances.py / tworow_sweep.py.

For a partition lam with exactly two removable corners (contents a > b), it checks from
the definitions:
  (V1) polytabloids e_t (t standard) built in the tabloid module M^lam; the matrix of
       standard-tabloid coefficients is unitriangular (acyclic support digraph + unit
       diagonal), so C := [coeff of std tabloid {s} in X_n e_t] has SNF(C) = SNF(W).
  (V2) (X_n - a)(X_n - b) e_t = 0 in M^lam for every standard t
       => W(W-(a+b)) = -ab I, so every nonzero invariant factor divides ab (or a if b=0).
  (V3) rank_Fp(C) for each prime p | gcd(a,b) (own elimination, bitsets for p=2).
  (V4) for p with p^2 | gcd: #invariant factors with v_p <= 1 (kernel-lift method).
  (V5) Conjecture 7.4 prediction recomputed by brute-force counting SYT with n in each cell.
  (V6) the claimed verdicts: Conj 7.4 fails iff some rank_p < min(fa,fb); and the
       claimed non-product SNF entry exists.
Usage: verify_infinite_snf.py instances | controls
"""
import sys, itertools
from math import gcd

# ---------- tableaux ----------
def syt(shape):
    n = sum(shape)
    out = []
    def go(rows, x):
        if x > n:
            out.append(tuple(tuple(r) for r in rows)); return
        for i in range(len(shape)):
            if len(rows[i]) < shape[i] and (i == 0 or len(rows[i-1]) > len(rows[i])):
                rows[i].append(x); go(rows, x + 1); rows[i].pop()
    go([[] for _ in shape], 1)
    return out

def rows_of(t, n):
    r = [None] * (n + 1)
    for i, row in enumerate(t):
        for x in row: r[x] = i
    return tuple(r[1:])

def sign(perm):
    perm = list(perm); s = 1
    for i in range(len(perm)):
        while perm[i] != i:
            j = perm[i]; perm[i], perm[j] = perm[j], perm[i]; s = -s
    return s

def poly(t, n):
    """polytabloid as dict: row-vector -> coefficient."""
    ncol = len(t[0])
    columns = [[t[i][j] for i in range(len(t)) if j < len(t[i])] for j in range(ncol)]
    base = list(rows_of(t, n))
    res = {}
    choices = [list(itertools.permutations(range(len(c)))) for c in columns]
    for combo in itertools.product(*choices):
        r = base[:]; s = 1
        for c, pm in zip(columns, combo):
            s *= sign(pm)
            for pos, x in enumerate(c): r[x - 1] = pm[pos]
        key = tuple(r); res[key] = res.get(key, 0) + s
    return {k: v for k, v in res.items() if v}

def apply_Xn(vec, n):
    out = {}
    for key, c in vec.items():
        for i in range(n - 1):
            k = list(key); k[i], k[n - 1] = k[n - 1], k[i]; k = tuple(k)
            out[k] = out.get(k, 0) + c
    return {k: v for k, v in out.items() if v}

def compress(d):
    out = []
    for x in d:
        if out and out[-1][0] == x: out[-1][1] += 1
        else: out.append([x, 1])
    return " ".join(f"{x}^{c}" for x, c in out)

def removable(shape):
    res = []
    for i, L in enumerate(shape):
        if i == len(shape) - 1 or shape[i + 1] < L:
            res.append((i, L - 1 - i))   # (row index 0-based, content)
    return res

# ---------- linear algebra ----------
def rank_mod2(cols_bits):
    basis = {}   # pivot bit -> vector
    r = 0
    for v in cols_bits:
        while v:
            h = v.bit_length() - 1
            if h in basis: v ^= basis[h]
            else: basis[h] = v; r += 1; break
    return r

def rank_modp(rows, p):
    M = [[x % p for x in row] for row in rows]
    r = 0; ncol = len(M[0]) if M else 0
    for c in range(ncol):
        piv = None
        for i in range(r, len(M)):
            if M[i][c]: piv = i; break
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        inv = pow(M[r][c], p - 2, p)
        M[r] = [(x * inv) % p for x in M[r]]
        for i in range(len(M)):
            if i != r and M[i][c]:
                fct = M[i][c]; Mi = M[i]; Mr = M[r]
                M[i] = [(Mi[j] - fct * Mr[j]) % p for j in range(ncol)]
        r += 1
    return r

def kernel_mod2(cols_bits, f):
    """basis of kernel of the F2 matrix whose j-th column is cols_bits[j] (as integer bitmasks over columns)."""
    basis = {}   # pivot -> (vector, combination mask)
    ker = []
    for j, v in enumerate(cols_bits):
        comb = 1 << j
        while v:
            h = v.bit_length() - 1
            if h in basis:
                bv, bc = basis[h]; v ^= bv; comb ^= bc
            else:
                basis[h] = (v, comb); break
        if v == 0: ker.append(comb)
    return ker


def local_vals(Ccols, f, l, E):
    """sorted l-adic valuations (capped at E) of the invariant factors of the integer matrix with given sparse columns."""
    mod = l ** E
    M = [[0] * f for _ in range(f)]
    for j, col in enumerate(Ccols):
        for i, v in col.items(): M[i][j] = v % mod
    def val(x):
        if x % mod == 0: return E
        e = 0
        while x % l == 0: x //= l; e += 1
        return e
    vals = []
    rows = list(range(f)); cols = list(range(f))
    R = M
    k = 0
    active_r = list(range(f)); active_c = list(range(f))
    while active_r and active_c:
        best = None
        for i in active_r:
            Ri = R[i]
            for j in active_c:
                if Ri[j]:
                    v = val(Ri[j])
                    if best is None or v < best[0]:
                        best = (v, i, j)
                        if v == 0: break
            if best and best[0] == 0: break
        if best is None or best[0] >= E: break
        v, i, j = best
        vals.append(v)
        piv = R[i][j]; u = piv // (l ** v)
        uinv = pow(u, -1, mod)
        Ri = R[i]
        for r in active_r:
            if r != i and R[r][j]:
                fct = (R[r][j] // (l ** v)) * uinv % mod
                Rr = R[r]
                for c in active_c:
                    if Ri[c]: Rr[c] = (Rr[c] - fct * Ri[c]) % mod
        active_r.remove(i); active_c.remove(j)
    vals += [E] * (f - len(vals))
    return sorted(vals)

def full_snf(Ccols, f, bound):
    def primes(x):
        x = abs(x); ps = []; d = 2
        while d * d <= x:
            if x % d == 0:
                ps.append(d)
                while x % d == 0: x //= d
            d += 1
        if x > 1: ps.append(x)
        return ps
    res = [1] * f; zero = [True] * f
    if abs(bound) <= 1:
        return res
    for l in primes(bound):
        e = 0; y = abs(bound)
        while y % l == 0: y //= l; e += 1
        E = e + 1
        vs = local_vals(Ccols, f, l, E)
        for i, v in enumerate(vs):
            if v >= E: res[i] = 0
            else: res[i] *= l ** v
    return res

# ---------- main check ----------
def build(shape):
    n = sum(shape)
    T = syt(shape)
    keys = [rows_of(t, n) for t in T]
    index = {k: i for i, k in enumerate(keys)}
    polys = [poly(t, n) for t in T]
    # V1 unitriangularity
    for i, e in enumerate(polys):
        assert e.get(keys[i]) in (1, -1), "diagonal not a unit"
    adj = [[index[k] for k in e if k in index and index[k] != i] for i, e in enumerate(polys)]
    state = [0] * len(T)
    def acyclic_from(s):
        stack = [(s, 0)]; state[s] = 1
        while stack:
            u, it = stack.pop()
            if it < len(adj[u]):
                stack.append((u, it + 1)); v = adj[u][it]
                if state[v] == 1: return False
                if state[v] == 0: state[v] = 1; stack.append((v, 0))
            else: state[u] = 2
        return True
    for s in range(len(T)):
        if state[s] == 0: assert acyclic_from(s), "support digraph has a cycle"
    return n, T, keys, index, polys

def check_instance(shape, claim, verbose=True):
    """claim: dict with keys 'conj_fails' (bool), optional 'bad_entry' (int claimed to be an SNF entry and not a
    product of eigenvalues), optional 'ranks' {p: r}."""
    n, T, keys, index, polys = build(shape)
    f = len(T)
    (i1, a), (i2, b) = removable(shape)
    # contents: corner of row i1 has larger content
    fa = sum(1 for t in T if n in t[i1]); fb = f - fa
    q = min(fa, fb); g = gcd(a, b)
    # V2 eigen-identity on M
    for e in polys:
        y = apply_Xn(e, n)
        z = {k: y.get(k, 0) - b * e.get(k, 0) for k in set(y) | set(e)}
        w = apply_Xn(z, n)
        assert all(w.get(k, 0) - a * z.get(k, 0) == 0 for k in set(w) | set(z)), "(X-a)(X-b) != 0"
    # C matrix columns (sparse)
    Ccols = []
    for e in polys:
        y = apply_Xn(e, n)
        Ccols.append({index[k]: v for k, v in y.items() if k in index})
    # V5 conjecture prediction by counting
    counts = []
    for (ri, c) in removable(shape):
        counts.append((sum(1 for t in T if n in t[ri] and t[ri][-1] == n), c))
    assert sum(m for m, _ in counts) == f
    pred = []
    for r in range(1, f + 1):
        pr = 1
        for m, c in counts:
            if m >= r: pr *= c
        pred.append(abs(pr))
    pred = pred[::-1]
    # V3 ranks
    def primes(x):
        x = abs(x); ps = []; d = 2
        while d * d <= x:
            if x % d == 0:
                ps.append(d)
                while x % d == 0: x //= d
            d += 1
        if x > 1: ps.append(x)
        return ps
    ranks = {}; le1 = {}
    for p in (primes(g) if g > 1 else []):
        if p == 2:
            bits = [sum(1 << i for i, v in col.items() if v % 2) for col in Ccols]
            ranks[p] = rank_mod2(bits)
            vg = 0; gg = g
            while gg % 2 == 0: gg //= 2; vg += 1
            if vg >= 2:
                ker = kernel_mod2(bits, f)
                extra = []
                for comb in ker:
                    s = {}
                    j = 0; cm = comb
                    while cm:
                        if cm & 1:
                            for i, v in Ccols[j].items(): s[i] = s.get(i, 0) + v
                        cm >>= 1; j += 1
                    assert all(v % 2 == 0 for v in s.values())
                    extra.append(sum(1 << i for i, v in s.items() if (v // 2) % 2))
                le1[p] = rank_mod2(bits + extra)
        else:
            rows = [[0] * f for _ in range(f)]
            for j, col in enumerate(Ccols):
                for i, v in col.items(): rows[i][j] = v
            ranks[p] = rank_modp(rows, p)
    full = None
    if f <= 300:
        bound = abs(a * b) if a * b != 0 else abs(a + b)
        full = full_snf(Ccols, f, bound)
        conj_fails = (full != pred)
        for p, r in ranks.items():           # consistency: rank_Fp = # entries prime to p
            assert r == sum(1 for x in full if x != 0 and x % p != 0)
    else:
        # lemma-free direction only: fewer unit invariant factors than Conj 7.4 predicts
        conj_fails = True if any(r < pred.count(1) for r in ranks.values()) else None
    out = dict(shape=shape, n=n, f=f, a=a, b=b, fa=fa, fb=fb, q=q, ranks=ranks, le1=le1,
               conj_fails=conj_fails, pred_last=pred[-1], pred_ones=pred.count(1), snf=(compress(full) if full else None), pred=compress(pred))
    ok = (conj_fails == claim["conj_fails"])
    if "ranks" in claim: ok = ok and claim["ranks"] == ranks
    # conj prediction count of ones must be q when g>1 (consistency of criterion)
    if g > 1 and min(abs(a), abs(b)) >= 2 or (g > 1 and 0 in (a, b)):
        ok = ok and out["pred_ones"] == q
    if "bad_entry" in claim:
        x = claim["bad_entry"]
        # x claimed to be the (rho+1)-th invariant factor where rho = min ranks; check via local data:
        # every invariant factor divides |ab| (or |a|+|b| if one is zero) by V2.
        bound = abs(a * b) if a * b != 0 else abs(a + b)
        assert bound % x == 0
        # x is an SNF entry  <=> for each prime l | bound: #(v_l < v_l(x)) <= idx < #(v_l <= v_l(x)) for a common idx
        # here we only certify the case used: x = p^1 * (unit) with rank data
        lo, hi = 0, f
        for l in primes(bound):
            e = 0; y = x
            while y % l == 0: y //= l; e += 1
            if e == 0:
                cnt_le = ranks.get(l, None)
                if cnt_le is None:
                    # l does not divide g: invariant factors have v_l = 0 for the first q indices (block lemma not used:
                    # use rank mod l directly)
                    rows = [[0] * f for _ in range(f)]
                    for j, col in enumerate(Ccols):
                        for i, v in col.items(): rows[i][j] = v
                    cnt_le = rank_modp(rows, l) if l > 2 else rank_mod2([sum(1 << i for i, v in col.items() if v % 2) for col in Ccols])
                hi = min(hi, cnt_le)            # index (0-based) must be < #(v_l = 0)
            elif e == 1:
                lo = max(lo, ranks[l])          # index >= #(v_l = 0)
                hi = min(hi, le1[l] if l in le1 else f)   # index < #(v_l <= 1)
            else:
                ok = False
        is_entry = lo < hi
        # not a product of eigenvalues
        def is_prod(x, a, b):
            x = abs(x)
            if x == 1: return True
            for i in range(0, 64):
                for j in range(0, 64):
                    v = abs(a) ** i * abs(b) ** j if not (abs(a) <= 1 and i > 0) and not (abs(b) <= 1 and j > 0) else None
                    if v is None or v > x: break
                    if v == x: return True
                if abs(a) ** i > x or abs(a) <= 1: break
            return False
        out["bad_entry_is_entry"] = is_entry; out["bad_entry_not_product"] = not is_prod(x, a, b)
        ok = ok and is_entry and not is_prod(x, a, b)
    out["ok"] = ok
    if verbose: print(out, flush=True)
    return ok

INSTANCES = [
    # (shape, claim)
    ((5, 2),        dict(conj_fails=True, ranks={2: 4}, bad_entry=2)),
    ((7, 2),        dict(conj_fails=True, ranks={2: 6, 3: 7}, bad_entry=2)),
    ((8, 2),        dict(conj_fails=False, ranks={7: 8})),
    ((6, 3),        dict(conj_fails=False, ranks={})),          # gcd(a,b)=1: Corollary P
    ((5, 4),        dict(conj_fails=False, ranks={2: 14})),     # d=1 exception
    ((4, 3, 3),     dict(conj_fails=False, ranks={3: 42})),
    ((7, 5),        dict(conj_fails=True, ranks={3: 131})),     # Theorem T, d=2,p=3
    ((2, 2, 1, 1, 1), dict(conj_fails=True, ranks={2: 4}, bad_entry=2)),        # conjugate of (5,2)
    ((2, 2, 1, 1, 1, 1, 1), dict(conj_fails=True, ranks={2: 6, 3: 7}, bad_entry=2)),  # conjugate of (7,2)
    ((9, 6),        dict(conj_fails=True, ranks={2: 572}, bad_entry=2)),   # Theorem T, d=3,p=2; remark fails
]

def main_instances(sel):
    allok = True
    for shape, claim in INSTANCES:
        if sel and ",".join(map(str, shape)) not in sel: continue
        ok = check_instance(shape, claim)
        print("PASS" if ok else "FAIL", shape, flush=True)
        allok &= ok
    print("ALL_PASS" if allok else "SOME_FAIL")

def main_controls():
    """negative controls: each planted defect must be REJECTED."""
    res = []
    # NC1: wrong claim -- (9,6) said to satisfy Conj 7.4
    res.append(("NC1 claim Conj7.4 holds at (9,6)", not check_instance((9, 6), dict(conj_fails=False), False)))
    # NC2: wrong rank claim at (7,5)
    res.append(("NC2 claim rank_F3=132 (full) at (7,5)", not check_instance((7, 5), dict(conj_fails=True, ranks={3: 132}), False)))
    # NC3: claim bad entry 3 at (7,5) (3 = b is an eigenvalue, remark holds there)
    try:
        r = check_instance((7, 5), dict(conj_fails=True, bad_entry=3), False)
    except AssertionError:
        r = False
    res.append(("NC3 claim remark fails at (7,5) via entry 3", not r))
    # NC4: wrong S_n action: use X_{n-1} instead of X_n -> eigen-identity (X-a)(X-b)=0 must fail
    global apply_Xn
    orig = apply_Xn
    def wrongX(vec, n):
        out = {}
        for key, c in vec.items():
            for i in range(n - 2):
                k = list(key); k[i], k[n - 2] = k[n - 2], k[i]; k = tuple(k)
                out[k] = out.get(k, 0) + c
        return {k: v for k, v in out.items() if v}
    apply_Xn = wrongX
    try:
        check_instance((7, 5), dict(conj_fails=True), False); r = True
    except AssertionError:
        r = False
    apply_Xn = orig
    res.append(("NC4 X_{n-1} in place of X_n at (7,5)", not r))
    # NC5: corrupted polytabloid (drop one column-permutation term) -> unitriangularity or identity must fail
    global poly
    origp = poly
    def badpoly(t, n):
        e = origp(t, n)
        if len(e) > 1:
            k = sorted(e)[-1]
            if k != rows_of(t, n): e = dict(e); e[k] += 2
        return e
    poly = badpoly
    try:
        r = check_instance((7, 5), dict(conj_fails=True, ranks={3: 131}), False)
    except AssertionError:
        r = False
    poly = origp
    res.append(("NC5 corrupted polytabloid coefficients at (7,5)", not r))
    # NC6: wrong n outside the theorem's range: (5,4) (d=1, p=2) claimed to fail
    res.append(("NC6 claim Conj7.4 fails at (5,4) [d=1 exception]", not check_instance((5, 4), dict(conj_fails=True), False)))
    # NC7: Corollary P violated claim: (6,3) gcd=1 claimed to fail
    res.append(("NC7 claim Conj7.4 fails at (6,3) [gcd=1]", not check_instance((6, 3), dict(conj_fails=True), False)))
    for name, rejected in res:
        print(("REJECTED " if rejected else "ACCEPTED(!) ") + name, flush=True)
    print("ALL_CONTROLS_REJECTED" if all(r for _, r in res) else "SOME_CONTROL_ACCEPTED")

if __name__ == "__main__":
    if sys.argv[1] == "instances": main_instances(sys.argv[2:])
    else: main_controls()
