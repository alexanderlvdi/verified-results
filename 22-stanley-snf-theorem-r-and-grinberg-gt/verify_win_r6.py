#!/usr/bin/env python3
"""Standalone verifier, round 6 (Theorem R: lambda=(m,mu), k=p+1, every odd p).
Written from scratch; shares no code with earlier rounds or explore/.
Part 1: exact skew-SYT DP checks of closed forms and of the simplified criterion  A>t0>=1 => T>O.
Part 2: Specht-lattice ranks over F_p of X_k (standard polytabloids, tabloid action), with
        spectrum integrity check over a large prime.
Part 3: negative controls (each must be REJECTED)."""
import sys, time, itertools
from functools import lru_cache
from math import comb
import numpy as np
T0=time.time(); OK=True
def report(ok,msg):
    global OK
    print(("PASS " if ok else "FAIL ")+msg); OK = OK and ok
# ---------------- combinatorics ----------------
def contains(lam,mu): return all((lam[i] if i<len(lam) else 0)>=mu[i] for i in range(len(mu)))
@lru_cache(None)
def nskew(lam,mu):
    """# SYT of skew shape lam/mu, by removing outer corners."""
    if not contains(lam,mu): return 0
    if sum(lam)==sum(mu): return 1
    s=0
    for i in range(len(lam)):
        if (i+1==len(lam) or lam[i+1]<lam[i]) and lam[i]>(mu[i] if i<len(mu) else 0):
            l2=list(lam); l2[i]-=1; s+=nskew(tuple(x for x in l2 if x),mu)
    return s
def partitions(n,mx=None):
    mx=n if mx is None else mx
    if n==0: yield (); return
    for a in range(min(n,mx),0,-1):
        for t in partitions(n-a,a): yield (a,)+t
def occ_table(lam,k):
    """occ[(i,j)] = # SYT of shape lam with k in cell (i,j) (0-based)."""
    occ={}
    for nu in partitions(k):
        if not contains(lam,nu): continue
        for i in range(len(nu)):
            if i+1==len(nu) or nu[i+1]<nu[i]:
                rho=list(nu); rho[i]-=1
                c=nskew(tuple(x for x in rho if x),())*nskew(lam,nu)
                key=(i,nu[i]-1); occ[key]=occ.get(key,0)+c
    return occ
def criterion(lam,p):
    k=p+1; occ=occ_table(lam,k)
    A=occ.get((0,p),0); C=occ.get((p,0),0)
    diag={key:v for key,v in occ.items() if key[0]==key[1] and key[0]>=1}
    B=sum(diag.values())
    t0=nskew(lam,(p-1,2)); s0=nskew(lam,(2,2)+(1,)*(p-3))
    T=B+max(A-t0,0)+max(C-s0,0)
    O=max([A,C]+list(diag.values()))
    f=nskew(lam,())
    assert sum(occ.values())==f
    return dict(A=A,C=C,B=B,t0=t0,s0=s0,T=T,O=O,f=f,occ=occ)
def y0_of(mu):
    r=sum(mu); fm=nskew(mu,()); fm2=nskew(mu,(2,))
    y=0
    while (y+1)*(y+2)*fm<=r*(r-1)*fm2: y+=1
    return y
# ---------------- Part 1 ----------------
print("=== Part 1: closed forms and criterion (exact DP) ===")
nrows=0; bad=0
for p in (3,5,7,11):
    for r in range(2,7):
        for mu in partitions(r):
            if not (2<=mu[0]<=p-1): continue
            fm=nskew(mu,()); fm2=nskew(mu,(2,)); y0=y0_of(mu)
            if not (y0<=r-1 and (len(mu)==1 or y0<=r-2)): bad+=1; print("y0 bound violated",mu)
            for m in range(max(mu[0],p+1),p+1+y0+12):
                lam=(m,)+mu; y=m-p-1; d=criterion(lam,p); nrows+=1
                if d['A']!=comb(y+r,r)*fm: bad+=1; print("A closed form",p,lam)
                if d['t0']!=comb(y+r,r-2)*fm2: bad+=1; print("t0 closed form",p,lam)
                if d['B']<(p-1)*d['t0'] or d['B']<(p-1)*d['s0']: bad+=1; print("B>=(p-1)t0 fails",p,lam)
                crit = d['A']>d['t0']>=1
                if crit!=(y>=y0): bad+=1; print("threshold",p,lam)
                if crit and not d['T']>d['O']: bad+=1; print("criterion=>T>O fails",p,lam)
report(bad==0,f"closed forms A=C(y+r,r)f^mu, t0=C(y+r,r-2)f^(mu/(2)), B>=(p-1)max(t0,s0), crit<=>y>=y0, crit=>T>O: {nrows} (p,lambda) rows, {bad} errors")
# generic lemma on random-ish shapes: A>t0>=1 => T>O for ALL partitions n<=12, p in {3,5,7}
cnt=0; bad=0
for p in (3,5,7):
    for n in range(p+1,13):
        for lam in partitions(n):
            d=criterion(lam,p)
            for (X,Y) in ((d['A'],d['t0']),(d['C'],d['s0'])):
                if X>Y>=1:
                    cnt+=1
                    if not d['T']>d['O']: bad+=1
report(bad==0,f"Lemma R (A>t0>=1 or C>s0>=1 => T>O) on all partitions n<=12, p=3,5,7: {cnt} instances, {bad} violations")
# ---------------- Part 2: Specht lattice ranks ----------------
QBIG=2147483629
def rank_mod(M,q):
    M=np.array(M,dtype=np.int64)%q; r=0; rows,cols=M.shape
    for c in range(cols):
        piv=np.nonzero(M[r:,c])[0]
        if len(piv)==0: continue
        i=r+piv[0]
        if i!=r: M[[r,i]]=M[[i,r]]
        inv=pow(int(M[r,c]),q-2,q); M[r]=(M[r]*inv)%q
        nz=np.nonzero(M[:,c])[0]; nz=nz[nz!=r]
        if len(nz):
            if q<3037000499:
                M[nz]=(M[nz]-(M[nz,c][:,None]*M[r][None,:])%q)%q if q<46341 else (M[nz]-mulmod(M[nz,c][:,None],M[r][None,:],q))%q
        r+=1
        if r==rows: break
    return r
def mulmod(a,b,q):
    # exact (a*b) mod q for 0<=a,b<q<2^31 via splitting b
    b_lo=b&0xFFFF; b_hi=b>>16
    return ((a*b_hi)%q*65536 + a*b_lo)%q
def syt(lam):
    n=sum(lam); res=[]
    def rec(filled,rowlen,k):
        if k>n: res.append([r[:] for r in filled]); return
        for i in range(len(lam)):
            if rowlen[i]<lam[i] and (i==0 or rowlen[i-1]>rowlen[i]):
                filled[i].append(k); rowlen[i]+=1; rec(filled,rowlen,k+1); rowlen[i]-=1; filled[i].pop()
    rec([[] for _ in lam],[0]*len(lam),1); return res
def specht_data(lam,k,p):
    n=sum(lam); T=syt(lam); f=len(T)
    # tabloid key: tuple rowof[1..n]
    def key(t):
        rw=[0]*(n+1)
        for i,row in enumerate(t):
            for x in row: rw[x]=i
        return tuple(rw[1:])
    stdidx={key(t):i for i,t in enumerate(T)}
    E=np.zeros((f,f),dtype=np.int64); XE=np.zeros((f,f),dtype=np.int64)
    for a,t in enumerate(T):
        cols=[[t[i][j] for i in range(len(lam)) if lam[i]>j] for j in range(lam[0])]
        base=key(t)
        perms=[list(itertools.permutations(range(len(c)))) for c in cols]
        def sgn(pm):
            s=1; pm=list(pm)
            for i in range(len(pm)):
                while pm[i]!=i: j=pm[i]; pm[i],pm[j]=pm[j],pm[i]; s=-s
            return s
        for combo in itertools.product(*perms):
            rw=list(base); s=1
            for c,pm in zip(cols,combo):
                s*=sgn(pm)
                rows_c=[base[x-1] for x in c]
                for idx,x in enumerate(c): rw[x-1]=rows_c[pm[idx]]
            tk=tuple(rw)
            if tk in stdidx: E[a,stdidx[tk]]+=s
            for j in range(1,k):
                r2=list(tk); r2[j-1],r2[k-1]=r2[k-1],r2[j-1]; r2=tuple(r2)
                if r2 in stdidx: XE[a,stdidx[r2]]+=s
    return f,E,XE
def contents_mult(lam,k):
    occ=occ_table(lam,k); mc={}
    for (i,j),v in occ.items(): mc[j-i]=mc.get(j-i,0)+v
    return mc
def integrity(E,XE,lam,k):
    mc=contents_mult(lam,k); f=E.shape[0]
    if rank_mod(E,QBIG)!=f: return False,"E singular mod q"
    for c,mlt in mc.items():
        if rank_mod((XE-c*E)%QBIG,QBIG)!=f-mlt: return False,f"rank(W-{c}) != f-{mlt}"
    return True,"ok"
print("=== Part 2: Specht-lattice ranks (standard polytabloids, std-tabloid coordinates) ===")
CASES=[((6,2,2),3,True),((8,3,1),5,True),((6,2,2,1),3,True),((5,2,2),3,False),((7,3,1),5,False)]
store={}
for lam,p,expect_fail in CASES:
    t=time.time(); k=p+1
    f,E,XE=specht_data(lam,k,p); store[(lam,p)]=(E,XE)
    unim = rank_mod(E,p)==f
    ok_int,why=integrity(E,XE,lam,k)
    rk=rank_mod(XE,p); d=criterion(lam,p); pred=f-d['O']; bound=f-d['T']
    mu=lam[1:]; y=lam[0]-p-1; y0=y0_of(mu)
    if expect_fail:
        good= unim and ok_int and rk<=bound<pred and y>=y0
        report(good,f"{lam} p={p} k={k} f={f}: E unimodular mod p={unim}; spectrum check mod q: {why}; y={y}>=y0={y0}; rank_Fp W={rk} <= f-T={bound} < Conj7.4 predicted f-O={pred} => Conj 7.4 FAILS [{time.time()-t:.1f}s]")
    else:
        good= unim and ok_int and rk<=bound and y<y0 and not d['T']>d['O']
        report(good,f"{lam} p={p} k={k} f={f} boundary y={y}=y0-1: criterion silent (A={d['A']},t0={d['t0']},T={d['T']},O={d['O']}); rank_Fp W={rk}, Conj7.4 predicted {pred}, bound f-T={bound} respected [{time.time()-t:.1f}s]")
# ---------------- Part 3: negative controls ----------------
print("--- negative controls (each must be REJECTED) ---")
lam,p=(8,3,1),5; E,XE=store[(lam,p)]
X1=XE.copy(); X1[3,5]+=1
ok,why=integrity(E,X1,lam,p+1); report(not ok,f"NC1 perturbed X_k entry (+1) rejected: {why}")
ok,why=integrity(E,(XE+p*E),lam,p+1); report(not ok,f"NC2 X_k+pI (invisible mod p) rejected: {why}")
_,E2,XE2=specht_data(lam,p,p); ok,why=integrity(E2,XE2,lam,p+1); report(not ok,f"NC3 X_{p} presented as X_{p+1} rejected: {why}")
d=criterion((8,3,1),5); claimedA=comb(2+4,4)*3+1
report(claimedA!=d['A'],f"NC4 tampered closed form A+1={claimedA} rejected vs DP A={d['A']}")
# NC5: hypothesis mu_1<=p-1 is needed: mu=(3,1) at p=3 -> t0 closed form wrong
lam5=(7,3,1); d5=criterion(lam5,3); cf=comb(7-4+4,2)*nskew((3,1),(2,))
report(cf!=d5['t0'],f"NC5 hypothesis violated (mu_1=3>p-1=2): closed-form t0={cf} != DP t0={d5['t0']} -> rejected")
# NC6: claimed threshold y0-1 is wrong for every mu (criterion silent there)
badc=0; tot=0
for p6 in (3,5,7):
    for r in range(2,7):
        for mu in partitions(r):
            if not 2<=mu[0]<=p6-1: continue
            y0=y0_of(mu)
            if y0==0: continue
            tot+=1; d6=criterion((p6+y0,)+mu,p6)
            if d6['A']>d6['t0']>=1: badc+=1
report(badc==0 and tot>0,f"NC6 understated threshold y0-1 rejected for all {tot} (p,mu) (criterion A>t0 false there)")
# NC7: overclaimed failure at boundary (7,3,1), p=5 (criterion silent AND conjecture holds there on Specht)
E7,X7=store[((7,3,1),5)]; f7=E7.shape[0]; r7=rank_mod(X7,5); pr7=f7-criterion((7,3,1),5)['O']
report(r7>=pr7,f"NC7 overclaimed failure at (7,3,1),p=5 rejected: rank {r7} >= predicted {pr7}")
# NC8: dropping the Peel trivial-factor correction (T'=A+B) is contradicted by the true rank
d8=criterion((8,3,1),5); f8=d8['f']; r8=rank_mod(XE,5); Tp=d8['A']+d8['B']
report(r8>f8-Tp,f"NC8 naive bound T'=A+B={Tp} rejected: true rank {r8} > f-T'={f8-Tp}")
print(f"elapsed {time.time()-T0:.1f}s")
print("VERIFY: ALL CHECKS PASSED" if OK else "VERIFY: FAILURES")
sys.exit(0 if OK else 1)
