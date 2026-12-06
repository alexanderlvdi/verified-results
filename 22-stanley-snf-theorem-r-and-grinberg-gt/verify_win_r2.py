#!/usr/bin/env python3
"""Standalone exact verifier: Z[X_1..X_n] (Jucys-Murphy / Gelfand-Tsetlin Z-subalgebra) is a saturated
(= direct-addend) Z-submodule of Z[S_n], for n = 3..7 (and n=8 if gt_cert_n8.json present).
Independent of gt_sat*.py: own permutation enumeration, LEFT multiplication (value swap), own checks.
Certificate (gt_cert_n*.json): words (monomials X_{k1}...X_{km}, 0-based k), pivot columns S, claimed d.
Proof logic per n:
 (a) G = monomials from words; r = |G| == #SYT(n) = #involutions = dim_Q GZ_Q (Okounkov-Vershik / Jucys);
     for n<=6 additionally exact rank_Q(G ∪ X_k G) == r checked (closure, no theorem needed).
 (b) d = det(G restricted to columns S) != 0  (exact, flint fmpz)  => G is a Q-basis of A_Q.
 (c) every prime p | d is found by trial division (cofactor 1); for each, rank_Fp(G ∪ {X_k g}) == r.
 Then A_Q∩Z^N / Z-span(A) has order supported on primes | d, and for those A/pA -> F_p^N is injective.
"""
import json, sys, time, os, numpy as np, flint
t0=time.time()
HERE=os.path.dirname(os.path.abspath(__file__))
def lexperms(n):
    out=[]
    def rec(pre,rest):
        if not rest: out.append(tuple(pre)); return
        for x in rest: rec(pre+[x],[y for y in rest if y!=x])
    rec([],list(range(n))); return out
class Grp:
    def __init__(s,n):
        s.n=n; s.P=lexperms(n); s.ix={p:i for i,p in enumerate(s.P)}; s.N=len(s.P); s.cache={}
    def tleft(s,a,b):  # index map sigma -> (a b)∘sigma  (swap VALUES a,b in one-line notation)
        key=(a,b)
        if key not in s.cache:
            sw={a:b,b:a}
            s.cache[key]=np.array([s.ix[tuple(sw.get(x,x) for x in p)] for p in s.P])
        return s.cache[key]
    def mulX(s,k,v,gen=None):  # returns X_k * v  (X_k = sum_{a<k} (a k)), or custom generator list
        out=np.zeros(s.N,dtype=object if v.dtype==object else np.int64)
        for (a,b,c) in (gen if gen is not None else [(a,k,1) for a in range(k)]):
            m=s.tleft(a,b); w=np.zeros_like(out); w[m]=v; out=out+c*w
        return out
def involutions(n):
    a,b=1,1
    for m in range(2,n+1): a,b=b,b+(m-1)*a
    return b if n>=1 else 1
def check(n,cert,gens=None,claim_primes=None,label=""):
    """returns (ok, message). gens: dict k-> list of (a,b,coef) defining modified generator Y_k (negative controls)."""
    g=Grp(n); N=g.N
    e=np.zeros(N,dtype=np.int64); e[g.ix[tuple(range(n))]]=1
    Y=lambda k,v: g.mulX(k,v,None if gens is None else gens.get(k))
    memo={():e}
    def mono(w):
        w=tuple(w)
        if w not in memo: memo[w]=Y(w[-1],mono(w[:-1]))
        return memo[w]
    G=[mono(w) for w in cert["words"]]; r=len(G)
    if any(int(np.abs(v).max())>=2**50 for v in G): return False,"overflow"
    if r!=involutions(n): return False,f"r={r} != #involutions {involutions(n)}"
    ext=[Y(k,v) for v in G for k in range(1,n)]
    if n<=6:
        rk=flint.fmpz_mat([[int(x) for x in v] for v in G+ext]).rank()
        if rk!=r: return False,f"exact closure rank {rk} != {r}"
    S=cert["S"]
    d=int(flint.fmpz_mat([[int(v[c]) for c in S] for v in G]).det())
    if d==0: return False,"d=0: G not independent on S"
    if "d" in cert and int(cert["d"])!=d: return False,f"d mismatch {d} vs cert {cert['d']}"
    m=abs(d); ps=[]
    p=2
    while p<10000 and m>1:
        if m%p==0:
            ps.append(p)
            while m%p==0: m//=p
        p+=1
    if m!=1: return False,"d has unfactored cofactor"
    if claim_primes is not None and set(claim_primes)!=set(ps): return False,f"claimed prime set {claim_primes} != true {ps}"
    for p in ps:
        rk=flint.nmod_mat([[int(x)%p for x in v] for v in G+ext],p).rank()
        if rk!=r: return False,f"NOT saturated at p={p}: rank_Fp {rk} < r={r}"
    return True,f"n={n} r={r} d=+-{dict((p,0) for p in ps) and '*'.join(f'{p}^{_v(d,p)}' for p in ps) or 1}  -> Z[X_1..X_n] SATURATED in Z[S_n]"
def _v(d,p):
    c=0
    while d%p==0: d//=p; c+=1
    return c
def load(n): return json.load(open(os.path.join(HERE,f"gt_cert_n{n}.json")))
allok=True
def check8(cert,pcerts,drop_prime=None):
    """n=8: G from words; d=det(G|_S) exact; for each p|d a cert gives r labelled vectors of M and r columns
    whose r x r minor is nonzero mod p (=> rank_Fp(M) >= r)."""
    n=8; g=Grp(n); N=g.N
    e=np.zeros(N,dtype=np.int64); e[g.ix[tuple(range(n))]]=1
    memo={():e}
    def mono(w):
        w=tuple(w)
        if w not in memo: memo[w]=g.mulX(w[-1],mono(w[:-1]))
        return memo[w]
    G=[mono(w) for w in cert["words"]]; r=len(G)
    if r!=involutions(n): return False,f"r={r} != #involutions"
    if any(int(np.abs(v).max())>=2**50 for v in G): return False,"overflow"
    S=cert["S"]; d=int(flint.fmpz_mat([[int(v[c]) for c in S] for v in G]).det())
    if d==0: return False,"d=0"
    m=abs(d); ps=[]; p=2
    while p<10000 and m>1:
        if m%p==0:
            ps.append(p)
            while m%p==0: m//=p
        p+=1
    if m!=1: return False,"unfactored cofactor"
    for p in ps:
        if p==drop_prime or p not in pcerts: return False,f"no rank certificate for prime {p} | d"
        pc=pcerts[p]; cols=pc["cols"]
        if len(set(cols))!=r or len(set(map(tuple,pc["labels"])))!=r: return False,"cert size"
        rows=[]
        for (i,k) in pc["labels"]:
            v=G[i] if k==-1 else g.mulX(k,G[i])
            rows.append([int(v[c])%p for c in cols])
        if flint.nmod_mat(rows,p).det()==0: return False,f"minor singular mod {p}"
    return True,f"n=8 r={r} d=+-{'*'.join(f'{p}^{_v(d,p)}' for p in ps)}  -> Z[X_1..X_8] SATURATED in Z[S_8]"
ns=[3,4,5,6,7]
for n in ns:
    ok,msg=check(n,load(n)); allok&=ok
    print(("PASS " if ok else "FAIL ")+msg+f"   [{time.time()-t0:.1f}s]",flush=True)
pc8={}
if all(os.path.exists(os.path.join(HERE,f"gt_n8_p{p}.json")) for p in (2,3,5)) and os.path.exists(os.path.join(HERE,"gt_cert_n8.json")):
    c8=load(8)
    for p in (2,3,5): pc8[p]=json.load(open(os.path.join(HERE,f"gt_n8_p{p}.json")))
    ok,msg=check8(c8,pc8); allok&=ok
    print(("PASS " if ok else "FAIL ")+msg+f"   [{time.time()-t0:.1f}s]",flush=True)
print("--- negative controls (each must be REJECTED) ---")
nc=[]
c=load(6); c2=dict(c); c2["words"]=c["words"][:-1]
nc.append(("NC1 dropped one monomial from basis (n=6)",check(6,c2)))
c2=dict(c); c2.pop("d",None); gen={k:[(a,k,1) for a in range(k)] for k in range(1,6)}; gen[5]=[(a,5,2) for a in range(5)]
nc.append(("NC2 replace X_6 by 2*X_6 (n=6; cert d removed, genuine mod-p test)",check(6,c2,gens=gen)))
c2=dict(c); w=[list(x) for x in c["words"]]; w[-1][-1]=(w[-1][-1]%5)+1 if w[-1][-1]!=5 else 1; c2["words"]=w
nc.append(("NC3 perturbed last monomial word (n=6)",check(6,c2)))
c7=load(7)
nc.append(("NC4 claim only p=2 divides d (n=7; d also has 5)",check(7,c7,claim_primes=[2])))
gen={k:[(a,k,1) for a in range(k)] for k in range(1,5)}; gen[2]=[(0,2,1),(1,2,3)]
nc.append(("NC5 perturbed coefficient: X_3=(13)+3(23) (n=5)",check(5,load(5),gens=gen)))
gen={k:[(k-1,k,1)] for k in range(1,6)}
nc.append(("NC6 Coxeter generators s_k instead of X_k (n=6)",check(6,c,gens=gen)))
c2=dict(c); c2["d"]=str(int(c["d"])*3) if "d" in c else "1"
nc.append(("NC7 wrong claimed determinant (n=6)",check(6,c2)))
c2=dict(load(5)); c2.pop("d",None); gen={k:[(a,k,1) for a in range(k)] for k in range(1,5)}; gen[4]=[(a,4,3) for a in range(4)]
nc.append(("NC8 sub-baseline algebra Z[X_1..X_4,3X_5] (n=5; cert d removed, genuine mod-p test)",check(5,c2,gens=gen)))
if pc8:
    bad=dict(pc8); b3=dict(pc8[3]); b3["cols"]=list(pc8[3]["cols"]); b3["cols"][0]=b3["cols"][1]; bad[3]=b3
    nc.append(("NC9 n=8 corrupted mod-3 minor (duplicated column)",check8(c8,bad)))
    nc.append(("NC10 n=8 missing rank certificate for p=5 | d",check8(c8,pc8,drop_prime=5)))
for name,(ok,msg) in nc:
    rej=not ok; allok&=rej
    print(("PASS " if rej else "FAIL ")+name+" -> "+("rejected: " if rej else "NOT rejected: ")+msg)
print(f"elapsed {time.time()-t0:.1f}s")
print("VERIFY: ALL CHECKS PASSED" if allok else "VERIFY: FAILURE")
