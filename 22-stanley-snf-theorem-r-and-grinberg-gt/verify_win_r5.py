#!/usr/bin/env python3
"""Standalone verifier, round 5: Corollary G (k=p+1, every odd prime p) and Theorem G21
(3-corner family (m,2,1), m>=p+2, fails Conj 7.4 at k=p+1 on every X_k,S_p-stable lattice).
Pure python + numpy (integer mod-q arithmetic only). Shares no code with explore/ or prior rounds.
Checks:
 (1) eigen-data of X_{p+1} on S^(m,2,1) by brute SYT enumeration vs closed forms
     A=2*C(m+2-p,3), occ(1,1)=(p-1)(m-p+2)+C(p-1,2), t0=m-p+2, C=0, s0=0 (p>=5) / =t0 (p=3);
 (2) Specht lattice: W = X_k on Z-span of standard polytabloids, std-tabloid coordinate matrix Amat
     unitriangular mod p (so rank_Fp W = rank_Fp(Amat^{-1}Bmat)), integrity: W mod q satisfies
     trace = sum c*m_c, prod_c (W-c) = 0, rank(W-c) = f-m_c, commutes with S_{k-1} generators;
     then rank_Fp W <= f - T < f - O  (Conj 7.4 prediction f-O) ;
 (3) closed-form inequality 2C(x,3)>x <=> x>=4 ;
 (4) >=5 negative controls that must be rejected."""
import itertools, time, sys
from math import comb, factorial
import numpy as np
t_start=time.time()
Q=32749  # integrity prime
def syt(lam):
    n=sum(lam); out=[]
    def rec(sh,pos):
        if len(pos)==n: out.append(tuple(pos)); return
        for i in range(len(lam)):
            if sh[i]<lam[i] and (i==0 or sh[i-1]>sh[i]):
                pos.append((i,sh[i])); sh[i]+=1; rec(sh,pos); sh[i]-=1; pos.pop()
    rec([0]*len(lam),[]); return out
def eig(lam,k):
    Ts=syt(lam); m={}; occ={}
    for T in Ts:
        i,j=T[k-1]; c=j-i; m[c]=m.get(c,0)+1; occ[(i,j)]=occ.get((i,j),0)+1
    return Ts,m,occ
def predicted_O(occ,p):
    return max([v for (i,j),v in occ.items() if (j-i)%p==0]+[0])
def closed(m,p):
    # occ(1,1): mu=(p-1,2) [f^(p-1,1)=p-1 times f^{lam/mu}=m-p+2] + mu=(p-2,2,1) [only a partition if p>=5]
    A=2*comb(m+2-p,3); occ11=(p-1)*(m-p+2)+(comb(p-1,2) if p>=5 else 0); t0=m-p+2
    s0=t0 if p==3 else 0
    T=occ11+max(A-t0,0)       # T = B + (A-[L0:triv])^+ + (C-[L0:sgn])^+ with B=occ11, C=0, [L0:triv]=t0
    O=max(A,occ11)
    return A,occ11,t0,s0,T,O
def rank_mod(M,p):
    M=np.array(M,dtype=np.int64)%p; r=0; R,Cn=M.shape
    for c in range(Cn):
        nz=np.nonzero(M[r:,c])[0]
        if len(nz)==0: continue
        piv=r+nz[0]; M[[r,piv]]=M[[piv,r]]
        M[r]=(M[r]*pow(int(M[r,c]),p-2,p))%p
        col=M[:,c].copy(); col[r]=0
        M=(M-np.outer(col,M[r]))%p
        r+=1
        if r==R: break
    return r
def inv_mod(M,p):
    n=len(M); A=np.concatenate([np.array(M,dtype=np.int64)%p,np.eye(n,dtype=np.int64)],axis=1)
    for c in range(n):
        nz=np.nonzero(A[c:,c])[0]; assert len(nz), "singular"
        piv=c+nz[0]; A[[c,piv]]=A[[piv,c]]
        A[c]=(A[c]*pow(int(A[c,c]),p-2,p))%p
        col=A[:,c].copy(); col[c]=0; A=(A-np.outer(col,A[c]))%p
    return A[:,n:]
def matmul(X,Y,p):  # safe mod-p product (entries < 2^15, n<=1000 -> < 2^40)
    return (X@Y)%p
def polytab(T):
    n=len(T); cols={}
    for e,(i,j) in enumerate(T): cols.setdefault(j,[]).append((i,e))
    cl=[sorted(v) for _,v in sorted(cols.items())]
    vec={}
    for perms in itertools.product(*[list(itertools.permutations(range(len(c)))) for c in cl]):
        s=1; row=[0]*n
        for c,pm in zip(cl,perms):
            inv=sum(1 for a in range(len(pm)) for b in range(a+1,len(pm)) if pm[a]>pm[b]); s*=(-1)**inv
            for t,(i,e) in enumerate(c): row[e]=c[pm[t]][0]
        key=tuple(row); vec[key]=vec.get(key,0)+s
    return vec
def act(vec,perm_pairs):  # apply sum of transpositions (a b) to tabloid vector (row-of-entry tuples)
    o={}
    for tab,c in vec.items():
        for (a,b) in perm_pairs:
            l=list(tab); l[a],l[b]=l[b],l[a]; t=tuple(l); o[t]=o.get(t,0)+c
    return o
def specht_W_modq(lam,k,mods):
    """returns {q: W mod q} for X_k on Specht lattice basis of standard polytabloids, plus Amat rank info"""
    Ts=syt(lam); f=len(Ts); n=sum(lam)
    std=[tuple(T[e][0] for e in range(n)) for T in Ts]; idx={s:i for i,s in enumerate(std)}
    E=[polytab(T) for T in Ts]
    Am=np.zeros((f,f),dtype=np.int64); Bm=np.zeros((f,f),dtype=np.int64)
    for j,v in enumerate(E):
        for t,c in v.items():
            if t in idx: Am[idx[t],j]+=c
        for t,c in act(v,[(a,k-1) for a in range(k-1)]).items():
            if t in idx: Bm[idx[t],j]+=c
    gens=[]
    for g in range(k-2):   # S_{k-1} generators (g g+1), in std coords
        G=np.zeros((f,f),dtype=np.int64)
        for j,v in enumerate(E):
            for t,c in act(v,[(g,g+1)]).items():
                if t in idx: G[idx[t],j]+=c
        gens.append(G)
    out={}
    for q in mods:
        Ai=inv_mod(Am,q); W=matmul(Ai,Bm%q,q); Gs=[matmul(Ai,G%q,q) for G in gens]
        out[q]=(W,Gs)
    return Ts,Am,out
def integrity(W,Gs,mult,q,f):
    tr=int(np.trace(W))%q; exp=sum(c*m for c,m in mult.items())%q
    if tr!=exp: return f"trace {tr}!={exp}"
    P=np.eye(f,dtype=np.int64)
    for c in mult: P=matmul(P,(W-c*np.eye(f,dtype=np.int64))%q,q)
    if P.any(): return "minimal polynomial check fails"
    for c,m in mult.items():
        r=rank_mod((W-c*np.eye(f,dtype=np.int64))%q,q)
        if r!=f-m: return f"rank(W-{c})={r}!=f-m={f-m}"
    for G in Gs:
        if (matmul(W,G,q)-matmul(G,W,q))%q is not None and ((matmul(W,G,q)-matmul(G,W,q))%q).any(): return "W does not commute with S_{k-1}"
    return None
ok=True
def report(cond,msg):
    global ok
    print(("PASS " if cond else "FAIL ")+msg); sys.stdout.flush()
    if not cond: ok=False
# (1) closed forms vs enumeration
for p in (3,5,7):
    for m in range(p+1,p+5):
        lam=(m,2,1); k=p+1
        if len(syt(lam))>20000: continue
        Ts,mult,occ=eig(lam,k)
        A,o11,t0,s0,T,O=closed(m,p)
        Aen=occ.get((0,p),0); Cen=occ.get((p,0),0)
        diag={c:v for c,v in occ.items() if c[0]==c[1]}
        # t0: # SYT whose first p+1 entries occupy exactly (p-1,2) with p+1 at (1,1)
        t0en=sum(1 for T in Ts if T[k-1]==(1,1) and sorted(T[:k])==sorted([(0,j) for j in range(p-1)]+[(1,0),(1,1)]))//(p-1)
        P=sorted(c for c in mult if c%p==0)
        good=(Aen==A and Cen==0 and diag=={(1,1):o11} and t0en==t0 and P==sorted([0,p]) and predicted_O(occ,p)==O)
        report(good,f"closed forms (m,2,1)=({m},2,1) p={p} k={k}: A={Aen} occ(1,1)={o11} t0={t0en} P={P} O={O} T={T} -> {'FAIL Conj (T>O)' if T>O else 'criterion silent'}")
# (3) inequality
report(all((2*comb(x,3)>x)==(x>=4) for x in range(0,500)),"2*C(x,3)>x  <=>  x>=4 (x=m+2-p), checked x<500 (and (x-1)(x-2)>3 algebraically)")
report(all((closed(m,p)[4]>closed(m,p)[5])==(m>=p+2) for p in (3,5,7,11,13,17,19,23) for m in range(p+1,p+200)),"T>O <=> m>=p+2 for p<=23, m<p+200 (closed form)")
# (2) Specht lattice instances
cases=[((5,2,1),3),((6,2,1),3),((7,2,1),5),((9,2,1),7),((4,2,1),3),((6,2,1),5)]
for lam,p in cases:
    k=p+1; m=lam[0]; t=time.time()
    Ts,mult,occ=eig(lam,k); f=len(Ts)
    Ts2,Am,out=specht_W_modq(lam,k,[p,Q])
    unimod = rank_mod(Am,p)==f
    err=integrity(out[Q][0],out[Q][1],mult,Q,f)
    rk=rank_mod(out[p][0],p)
    A,o11,t0,s0,T,O=closed(m,p)
    pred=f-O
    if m>=p+2:
        report(unimod and err is None and rk<=f-T<pred,
          f"{lam} k={k} p={p} f={f}: Amat unimodular mod p={unimod}; integrity mod {Q}: {err or 'ok'}; rank_Fp W={rk} <= f-T={f-T} < Conj7.4 predicted f-O={pred}  => Conj 7.4 FAILS  [{time.time()-t:.1f}s]")
    else:
        report(unimod and err is None and rk<=f-T and T<=O,
          f"{lam} k={k} p={p} f={f} (boundary m=p+1, criterion silent T={T}<=O={O}): rank_Fp W={rk}, predicted {pred}, Theorem N bound f-T={f-T} respected  [{time.time()-t:.1f}s]")
# (4) negative controls
print("--- negative controls (each must be REJECTED) ---")
lam,p=(7,2,1),5; k=6
Ts,mult,occ=eig(lam,k); f=len(Ts)
_,_,out=specht_W_modq(lam,k,[p,Q]); W,Gs=out[Q]
W1=W.copy(); W1[3,5]=(W1[3,5]+1)%Q
report(integrity(W1,Gs,mult,Q,f) is not None,"NC1 perturbed W entry (+1) rejected: "+str(integrity(W1,Gs,mult,Q,f)))
W2=W.copy(); W2[0,0]=(W2[0,0]+p)%Q
report(integrity(W2,Gs,mult,Q,f) is not None,"NC2 +p on diagonal (invisible mod p) rejected: "+str(integrity(W2,Gs,mult,Q,f)))
_,_,o7=specht_W_modq(lam,7,[Q]); 
report(integrity(o7[Q][0],o7[Q][1][:4],mult,Q,f) is not None,"NC3 X_7 presented as X_6 rejected: "+str(integrity(o7[Q][0],o7[Q][1][:4],mult,Q,f)))
A,o11,t0,s0,T,O=closed(7,5)
report(closed(7,5)[0]+1!=occ.get((0,5)),f"NC4 tampered A+1={closed(7,5)[0]+1} mismatches SYT enumeration {occ.get((0,5))}")
report(not (closed(6,5)[4]>closed(6,5)[5]),"NC5 boundary m=p+1 ((6,2,1),p=5): criterion correctly silent")
# NC6: wrong prime p=2 (trivial = sign): the Corollary-G mechanism needs triv != sgn; with p=2 at k=3 the
# eigenvalue set and counts differ -> our closed form must NOT match enumeration
Ts3,m3,occ3=eig((7,3,1),6)
report(occ3.get((0,5),0)!=closed(7,5)[0] or occ3.get((1,1),0)!=closed(7,5)[1],f"NC6 wrong shape (7,3,1) fed to (m,2,1) closed forms rejected: enum A={occ3.get((0,5),0)} occ11={occ3.get((1,1),0)} vs {closed(7,5)[:2]}")
# NC7: overclaim 'Conj fails at boundary (6,2,1), p=5' must be rejected by the actual rank (= prediction)
lamb=(6,2,1); Tsb,mb,ob=eig(lamb,6); fb=len(Tsb); _,_,o=specht_W_modq(lamb,6,[5]); rkb=rank_mod(o[5][0],5)
report(not rkb<fb-predicted_O(ob,5),f"NC7 overclaimed failure at boundary (6,2,1),p=5 rejected: rank {rkb} = predicted {fb-predicted_O(ob,5)}")
lam,p=(7,2,1),5; Ts,mult,occ=eig(lam,6); f=len(Ts); _,_,o=specht_W_modq(lam,6,[p]); rk=rank_mod(o[p][0],p)
A,o11,t0,s0,T,O=closed(7,5)
# NC8: dropped trivial correction (claim t0=0) gives T'=B+A which exceeds the true bound -> contradicts actual rank
report(rk>f-(o11+A),f"NC8 dropped composition-factor correction (T'=B+A={o11+A}) rejected: rank {rk} > f-T'={f-(o11+A)}")
print(f"elapsed {time.time()-t_start:.1f}s")
print("VERIFY: ALL CHECKS PASSED" if ok else "VERIFY: FAILURES")
