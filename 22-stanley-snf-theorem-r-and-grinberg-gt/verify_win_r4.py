#!/usr/bin/env python3
"""Standalone verifier for Theorem N (round 4). Pure python (fractions), no code shared with explore/.
Theorem N: M any Z_(p)-lattice in S^lambda_Q stable under X_k and S_{k-1}; P = eigenvalues c of X_k with p|c.
  rank_Fp(X_k on M) <= f - sum_D dim D * max_{c in P} [Lbar_c : D]   (D irreducible F_p S_{k-1}-modules)
Conj 7.4 predicts rank_Fp = f - O, O = max occupancy of a cell with p | content. Bound < prediction => Conj fails on M.
Checks: (1) decomposition tables vs Gram-rank dims of D^nu; (2) exact W on Specht lattice, eigen-data by SYT
enumeration, p-saturated eigenlattices, dim sum Lbar_c >= table bound, rank_Fp W <= f - bound < prediction;
(3) closed-form families; (4) negative controls."""
import itertools, sys, time
from fractions import Fraction
from math import comb
t0=time.time()
def partitions(n,m=None):
    m=n if m is None else m
    if n==0: yield (); return
    for a in range(min(n,m),0,-1):
        for r in partitions(n-a,a): yield (a,)+r
def syt(lam):
    n=sum(lam); res=[]
    def go(sh,pos):
        m=sum(sh)
        if m==n: res.append(tuple(pos)); return
        for i in range(len(lam)):
            if sh[i]<lam[i] and (i==0 or sh[i-1]>sh[i]):
                sh[i]+=1; pos.append((i,sh[i]-1)); go(sh,pos); pos.pop(); sh[i]-=1
    go([0]*len(lam),[]); return res   # T = tuple of cell of entry 1..n
def shape_of(cells):
    r={}
    for (i,j) in cells: r[i]=r.get(i,0)+1
    return tuple(r[i] for i in sorted(r))
def sgn(p):
    s=1; seen=[False]*len(p)
    for i in range(len(p)):
        if not seen[i]:
            j=i; L=0
            while not seen[j]: seen[j]=True; j=p[j]; L+=1
            s*= -1 if L%2==0 else 1
    return s
def polytabloid(T,lam):
    n=len(T); cols={}
    for e,(i,j) in enumerate(T): cols.setdefault(j,[]).append((i,e))
    colsl=[sorted(v) for _,v in sorted(cols.items())]
    vec={}
    for perms in itertools.product(*[list(itertools.permutations(range(len(c)))) for c in colsl]):
        s=1; row=[0]*n
        for c,pm in zip(colsl,perms):
            s*=sgn(pm)
            for t,(i,e) in enumerate(c): row[e]=c[pm[t]][0]
        key=tuple(row); vec[key]=vec.get(key,0)+s
    return vec
def rank_mod(rows,p):
    A=[[x%p for x in r] for r in rows]; rk=0; ncol=len(A[0]) if A else 0
    for c in range(ncol):
        piv=next((i for i in range(rk,len(A)) if A[i][c]),None)
        if piv is None: continue
        A[rk],A[piv]=A[piv],A[rk]; inv=pow(A[rk][c],p-2,p); A[rk]=[x*inv%p for x in A[rk]]
        for i in range(len(A)):
            if i!=rk and A[i][c]:
                m=A[i][c]; A[i]=[(x-m*y)%p for x,y in zip(A[i],A[rk])]
        rk+=1
    return rk
def solve_frac(A,B):  # A f x f, B f x m -> X with A X = B
    f=len(A); M=[[Fraction(x) for x in A[i]]+[Fraction(x) for x in B[i]] for i in range(f)]
    for c in range(f):
        piv=next(i for i in range(c,f) if M[i][c]!=0); M[c],M[piv]=M[piv],M[c]
        iv=1/M[c][c]; M[c]=[x*iv for x in M[c]]
        for i in range(f):
            if i!=c and M[i][c]!=0:
                m=M[i][c]; M[i]=[x-m*y for x,y in zip(M[i],M[c])]
    return [row[f:] for row in M]
def build_W(lam,k):
    Ts=syt(lam); f=len(Ts); n=sum(lam)
    E=[polytabloid(T,lam) for T in Ts]
    std=[tuple(T[e][0] for e in range(n)) for T in Ts]
    XE=[]
    for v in E:
        o={}
        for tab,c in v.items():
            for a in range(k-1):
                l=list(tab); l[a],l[k-1]=l[k-1],l[a]; t=tuple(l); o[t]=o.get(t,0)+c
        XE.append({t:c for t,c in o.items() if c})
    A=[[E[j].get(std[i],0) for j in range(f)] for i in range(f)]
    B=[[XE[j].get(std[i],0) for j in range(f)] for i in range(f)]
    Wf=solve_frac(A,B)
    assert all(x.denominator==1 for r in Wf for x in r), "W not integral"
    W=[[int(x) for x in r] for r in Wf]
    # exact identity on ALL tabloid coordinates: X_k e_j == sum_i W_ij e_i
    for j in range(f):
        acc={}
        for i in range(f):
            if W[i][j]:
                for t,c in E[i].items(): acc[t]=acc.get(t,0)+W[i][j]*c
        acc={t:c for t,c in acc.items() if c}
        assert acc==XE[j], "tabloid identity fails"
    return Ts,W
def eigdata(lam,k,Ts=None):
    """content c -> (m_c, {mu: multiplicity of S^mu in V_c}, {cell: occupancy})"""
    Ts=Ts or syt(lam); cnt={}; occ={}; fmu={}
    for T in Ts:
        i,j=T[k-1]; c=j-i; mu=shape_of(T[:k-1])
        cnt.setdefault(c,{}); cnt[c][mu]=cnt[c].get(mu,0)+1
        occ.setdefault(c,{}); occ[c][(i,j)]=occ[c].get((i,j),0)+1
    out={}
    for c in cnt:
        mus={}
        for mu,x in cnt[c].items():
            fm=fmu.setdefault(mu,len(syt(mu))); assert x%fm==0; mus[mu]=x//fm
        out[c]=(sum(cnt[c].values()),mus,occ[c])
    return out
# Decomposition matrices (James, LNM 682, Appendix): rows mu |-> multiplicities of D^nu (nu p-regular)
DEC={
 (3,2):([(3,),(2,1)],{(3,):[1,0],(2,1):[0,1],(1,1,1):[1,0]}),
 (3,3):([(3,),(2,1)],{(3,):[1,0],(2,1):[1,1],(1,1,1):[0,1]}),
 (4,2):([(4,),(3,1)],{(4,):[1,0],(3,1):[1,1],(2,2):[0,1],(2,1,1):[1,1],(1,1,1,1):[1,0]}),
 (4,3):([(4,),(3,1),(2,2),(2,1,1)],{(4,):[1,0,0,0],(3,1):[0,1,0,0],(2,2):[1,0,1,0],(2,1,1):[0,0,0,1],(1,1,1,1):[0,0,1,0]}),
 (5,5):([(5,),(4,1),(3,2),(3,1,1),(2,2,1),(2,1,1,1)],{(5,):[1,0,0,0,0,0],(4,1):[1,1,0,0,0,0],(3,2):[0,0,1,0,0,0],(3,1,1):[0,1,0,1,0,0],(2,2,1):[0,0,0,0,1,0],(2,1,1,1):[0,0,0,1,0,1],(1,1,1,1,1):[0,0,0,0,0,1]}),
}
def gram_rank(nu,p):
    Ts=syt(nu); E=[polytabloid(T,nu) for T in Ts]
    G=[[sum(c*E[j].get(t,0) for t,c in E[i].items()) for j in range(len(Ts))] for i in range(len(Ts))]
    return rank_mod(G,p)
DIMD={}
def check_tables():
    msgs=[]
    for (m,p),(cols,rows) in DEC.items():
        dims=[gram_rank(nu,p) for nu in cols]   # dim D^nu = rank_Fp of Gram matrix of S^nu (James 4.9/11.5)
        DIMD[(m,p)]=dims
        assert set(rows)==set(partitions(m))
        for mu,r in rows.items():
            assert sum(a*b for a,b in zip(r,dims))==len(syt(mu)), f"dim mismatch {mu} p={p}"
            if mu in cols: assert r[cols.index(mu)]==1     # unitriangularity diag
            for t,nu in enumerate(cols):                    # d_{mu,nu}=0 unless nu dominates mu
                if r[t]:
                    a=b=0
                    for q in range(m):
                        a+=nu[q] if q<len(nu) else 0; b+=mu[q] if q<len(mu) else 0
                        assert a>=b, f"dominance violated {mu},{nu}"
        msgs.append(f"S_{m} p={p}: dims D = {dims}; rows sum to f^mu; unitriangular & dominance-consistent")
    return msgs
def bound(lam,k,p,ED):
    P=[c for c in ED if c%p==0]
    cols,rows=DEC[(k-1,p)]; dims=DIMD[(k-1,p)]
    mult={c:[sum(x*rows[mu][t] for mu,x in ED[c][1].items()) for t in range(len(cols))] for c in P}
    lb=sum(dims[t]*max(mult[c][t] for c in P) for t in range(len(cols)))
    O=max(o for c in P for o in ED[c][2].values())
    return P,lb,O
def kernel_int(Mx):  # integer basis (as columns list) of rational kernel of square int matrix
    f=len(Mx); R=[[Fraction(x) for x in r] for r in Mx]; piv=[]; rk=0
    for c in range(f):
        pv=next((i for i in range(rk,f) if R[i][c]!=0),None)
        if pv is None: continue
        R[rk],R[pv]=R[pv],R[rk]; iv=1/R[rk][c]; R[rk]=[x*iv for x in R[rk]]
        for i in range(f):
            if i!=rk and R[i][c]!=0: m=R[i][c]; R[i]=[x-m*y for x,y in zip(R[i],R[rk])]
        piv.append(c); rk+=1
    free=[c for c in range(f) if c not in piv]; basis=[]
    for fc in free:
        v=[Fraction(0)]*f; v[fc]=Fraction(1)
        for r,pc in enumerate(piv): v[pc]=-R[r][fc]
        from math import lcm
        L=1
        for x in v: L=lcm(L,x.denominator)
        basis.append([int(x*L) for x in v])
    return basis
def psat(B,p):   # p-saturate the Z-span of vectors B
    B=[list(b) for b in B]
    while True:
        m=len(B); f=len(B[0])
        # find F_p relation among B: eliminate on augmented [B | I]
        A=[[x%p for x in B[i]]+[1 if t==i else 0 for t in range(m)] for i in range(m)]; rk=0
        rel=None
        for c in range(f):
            pv=next((i for i in range(rk,m) if A[i][c]),None)
            if pv is None: continue
            A[rk],A[pv]=A[pv],A[rk]; iv=pow(A[rk][c],p-2,p); A[rk]=[x*iv%p for x in A[rk]]
            for i in range(m):
                if i!=rk and A[i][c]: q=A[i][c]; A[i]=[(x-q*y)%p for x,y in zip(A[i],A[rk])]
            rk+=1
        if rk==m: return B
        lam_=A[rk][f:]; j=next(t for t in range(m) if lam_[t])
        v=[sum(lam_[t]*B[t][s] for t in range(m)) for s in range(f)]
        assert all(x%p==0 for x in v); B[j]=[x//p for x in v]
def check_case(lam,k,p,W=None,Ts=None,quiet=False):
    if W is None: Ts,W=build_W(lam,k)
    f=len(W); ED=eigdata(lam,k,Ts)
    # exact eigen-structure check: prod_c (W - c) == 0 and multiplicities via traces of W
    assert sum(c*ED[c][0] for c in ED)==sum(W[i][i] for i in range(f)), "trace mismatch"
    W2=[[sum(W[i][t]*W[t][j] for t in range(f)) for j in range(f)] for i in range(f)]
    assert sum(c*c*ED[c][0] for c in ED)==sum(W2[i][i] for i in range(f)), "trace W^2 mismatch"
    P,lb,O=bound(lam,k,p,ED); pred=f-O
    rk=rank_mod(W,p)
    Lb=[]
    for c in P:
        Kc=kernel_int([[W[i][j]-(c if i==j else 0) for j in range(f)] for i in range(f)])
        assert len(Kc)==ED[c][0], f"eigenspace dim {len(Kc)} != m_c {ED[c][0]}"
        Lb+=psat(Kc,p)
    dimsum=rank_mod(Lb,p)
    ok = rk<=f-dimsum and dimsum>=lb and f-lb<pred and rk<pred
    msg=(f"{lam} k={k} p={p} f={f}: P={sorted(P)} m={[ED[c][0] for c in sorted(P)]}; table bound sum_D dimD*max[L_c:D]={lb}; "
         f"Specht-lattice dim(sum Lbar_c)={dimsum}; rank_Fp W={rk} <= f-bound={f-lb} < Conj7.4 predicted {pred}")
    return ok,msg,(rk,lb,pred,dimsum)
def skewf(lam,nu):
    lam=tuple(lam); nu=tuple(nu)+(0,)*(len(lam)-len(nu))
    if len(nu)>len(lam) or any(a<b for a,b in zip(lam,nu)): return 0
    memo={}
    def go(sh):
        if sh==nu: return 1
        if sh in memo: return memo[sh]
        s=0
        for i in range(len(sh)):
            if sh[i]>nu[i] and (i+1==len(sh) or sh[i]-1>=sh[i+1]):
                l=list(sh); l[i]-=1; s+=go(tuple(l))
        memo[sh]=s; return s
    return go(lam)
def k4p3_ABC(lam):
    return skewf(lam,(4,)),skewf(lam,(2,2)),skewf(lam,(1,1,1,1))
def k4p3_covered(lam):
    A,B,C=k4p3_ABC(lam)   # m_3=A, m_0=2B (one cell (2,2)), m_-3=C; [L_3]=A*D(3); [L_0]=B*(D(3)+D(21)); [L_-3]=C*D(21)
    return max(A,B)+max(B,C) > max(A,2*B,C)

def build_ops(lam,gens):
    """matrices (Specht polytabloid basis) of a list of permutations given as transposition pairs; + Gram"""
    Ts=syt(lam); f=len(Ts); n=sum(lam); E=[polytabloid(T,lam) for T in Ts]
    std=[tuple(T[e][0] for e in range(n)) for T in Ts]
    A=[[E[j].get(std[i],0) for j in range(f)] for i in range(f)]
    mats=[]
    for (a,b) in gens:
        GE=[]
        for v in E:
            o={}
            for tab,c in v.items():
                l=list(tab); l[a],l[b]=l[b],l[a]; t=tuple(l); o[t]=o.get(t,0)+c
            GE.append(o)
        B=[[GE[j].get(std[i],0) for j in range(f)] for i in range(f)]
        X=solve_frac(A,B); assert all(x.denominator==1 for r in X for x in r); mats.append([[int(x) for x in r] for r in X])
    G=[[sum(c*E[j].get(t,0) for t,c in E[i].items()) for j in range(f)] for i in range(f)]
    return mats,G
def rref_mod(rows,p):
    A=[[x%p for x in r] for r in rows]; rk=0; piv=[]
    ncol=len(A[0]) if A else 0
    for c in range(ncol):
        pv=next((i for i in range(rk,len(A)) if A[i][c]),None)
        if pv is None: continue
        A[rk],A[pv]=A[pv],A[rk]; iv=pow(A[rk][c],p-2,p); A[rk]=[x*iv%p for x in A[rk]]
        for i in range(len(A)):
            if i!=rk and A[i][c]: q=A[i][c]; A[i]=[(x-q*y)%p for x,y in zip(A[i],A[rk])]
        piv.append(c); rk+=1
    return A[:rk],piv
def second_lattice(lam,k,p,W):
    """L'' = p Z^f + span(Rad_p(Gram)) (= p*(L + Rad/p)); check S_n-invariance + X_k-stability, return rank_Fp of W on L''"""
    n=sum(lam); f=len(W)
    mats,G=build_ops(lam,[(i,i+1) for i in range(n-1)])
    # normalise the (S_n-invariant) Gram form by its content gcd, then radical mod p -> kernel vectors
    from math import gcd
    g=0
    for r in G:
        for x in r: g=gcd(g,x)
    G=[[x//g for x in r] for r in G]
    R,piv=rref_mod(G,p); free=[c for c in range(f) if c not in piv]
    rad=[]
    for fc in free:
        v=[0]*f; v[fc]=1
        for r,pc in enumerate(piv): v[pc]=(-R[r][fc])%p
        rad.append(v)
    if not rad or len(rad)==f: return None
    Rr,rp=rref_mod(rad,p)
    basis=[list(r) for r in Rr]+[[p if t==i else 0 for t in range(f)] for i in range(f) if i not in rp]
    Bc=[[basis[j][i] for j in range(f)] for i in range(f)]   # columns = basis vectors
    def on_L(Mx):
        MB=[[sum(Mx[i][t]*Bc[t][j] for t in range(f)) for j in range(f)] for i in range(f)]
        X=solve_frac(Bc,MB)
        return [[int(x) for x in r] for r in X] if all(x.denominator==1 for r in X for x in r) else None
    for Sm in mats: assert on_L(Sm) is not None, "second lattice not S_n-invariant"
    Wp=on_L(W); assert Wp is not None, "second lattice not X_k-stable"
    return len(rad),rank_mod(Wp,p)

def build_W_modp(lam,k,p):
    """W mod p on the Specht lattice (A unitriangular => invertible mod p); full tabloid identity checked mod p"""
    Ts=syt(lam); f=len(Ts); n=sum(lam)
    E=[polytabloid(T,lam) for T in Ts]; std=[tuple(T[e][0] for e in range(n)) for T in Ts]
    XE=[]
    for v in E:
        o={}
        for tab,c in v.items():
            for a in range(k-1):
                l=list(tab); l[a],l[k-1]=l[k-1],l[a]; t=tuple(l); o[t]=o.get(t,0)+c
        XE.append(o)
    M=[[E[j].get(std[i],0)%p for j in range(f)]+[XE[j].get(std[i],0)%p for j in range(f)] for i in range(f)]
    for c in range(f):
        pv=next(i for i in range(c,f) if M[i][c]); M[c],M[pv]=M[pv],M[c]
        iv=pow(M[c][c],p-2,p); M[c]=[x*iv%p for x in M[c]]
        for i in range(f):
            if i!=c and M[i][c]: q=M[i][c]; M[i]=[(x-q*y)%p for x,y in zip(M[i],M[c])]
    W=[r[f:] for r in M]
    for j in range(f):
        acc={}
        for i in range(f):
            if W[i][j]:
                for t,c in E[i].items(): acc[t]=(acc.get(t,0)+W[i][j]*c)%p
        acc={t:c for t,c in acc.items() if c}
        assert acc=={t:c%p for t,c in XE[j].items() if c%p}, "mod-p tabloid identity fails"
    return Ts,W
def hook_AC(a,b,p):
    lam=(a,)+(1,)*b
    return skewf(lam,(p+1,)), skewf(lam,(1,)*(p+1))
if __name__=="__main__":
    allok=True
    def rep(ok,msg):
        global allok
        allok&=ok; print(("PASS " if ok else "FAIL ")+msg,flush=True)
    for m in check_tables(): rep(True,m)
    CASES=[((4,1,1,1),4,3),((5,2),4,3),((5,2,1),4,3),((5,1,1,1),5,3),((4,2,1),5,2),((6,2),5,2),((5,2,1),5,2),((4,1,1,1,1),4,3)]
    cache={}
    for lam,k,p in CASES:
        Ts,W=build_W(lam,k); cache[(lam,k)]=(Ts,W)
        ok,msg,_=check_case(lam,k,p,W,Ts); rep(ok,msg+f"  => Conj 7.4 FAILS on every X_k,S_{k-1}-stable lattice  [{time.time()-t0:.1f}s]")
    for lam,k,p in [((4,1,1,1),4,3),((6,2),5,2),((4,1,1,1,1),4,3)]:
        Ts,W=cache[(lam,k)]; ok,msg,(rk,lb,pred,ds)=check_case(lam,k,p,W,Ts)
        sl=second_lattice(lam,k,p,W)
        if sl is None: rep(True,f"{lam}: Gram form nondegenerate mod {p}; no second lattice of this type"); continue
        d,rk2=sl; rep(rk2<=len(W)-lb<pred,f"{lam} k={k} p={p}: second lattice L'=L+(1/p)Rad_p (dim Rad={d}) exactly S_n-invariant & X_k-stable; rank_Fp W'={rk2} <= {len(W)-lb} < predicted {pred}  [{time.time()-t0:.1f}s]")
    # closed-form families, k=4, p=3
    hooks=all(k4p3_covered((a,)+(1,)*b) for a in range(4,40) for b in range(3,40))
    rep(hooks,"family hooks (a,1^b), a>=4, b>=3 (2 corners, intermediate k=4, p=3, three 3-divisible eigenvalues 3,0,-3): covered for all a,b<40 [closed form: A=C(a+b-4,b), B=0, C=C(a+b-4,a-1)>0 => A+C>max(A,C)]")
    fam=all(k4p3_covered((n-3,2,1)) for n in range(8,80)) and not k4p3_covered((4,2,1))
    rep(fam,"family (n-3,2,1) [3 corners], k=4, p=3: covered for 8<=n<80 (A=2C(n-4,3)>B=n-4>0); n=7 not covered")
    fam2=all(k4p3_covered((n-5,2,1,1,1)) for n in range(9,60)) and all(k4p3_covered((n-4,2,1,1)) for n in range(9,60)) and not k4p3_covered((4,2,1,1))
    rep(fam2,"families (n-4,2,1,1) n>=9 (n=8 not covered) and (n-5,2,1,1,1) n>=9 [3 corners, >=4 rows, p divides 3 eigenvalues; outside Theorem L]: covered for n<60")
    # closed-form sanity of A,B,C for hooks vs formula
    rep(all(k4p3_ABC((a,)+(1,)*b)==(comb(a+b-4,b),0,comb(a+b-4,a-1)) for a in range(4,25) for b in range(3,25)),"hook closed forms A=C(a+b-4,b), B=0, C=C(a+b-4,a-1) verified a,b<25")
    # Corollary H: hooks (a,1^b), k=p+1, any odd p: P={p,-p}, V_p=(triv)^A, V_-p=(sign)^C, triv != sign mod p
    okH=True
    for p in [3,5,7,11,13]:
        for a in range(p+1,p+8):
            for b in range(p,p+8):
                A,C=hook_AC(a,b,p)
                ED=None
                okH&= A==comb(a+b-p-1,b) and C==comb(a+b-p-1,a-1) and A>0 and C>0 and A+C>max(A,C)
        okH&= hook_AC(p,p,p)[0]==0 and hook_AC(p+1,p-1,p)[1]==0   # boundary: a=p or b=p-1 -> criterion silent
    rep(okH,"Corollary H closed forms: A=f^{lam/(p+1)}=C(a+b-p-1,b), C=f^{lam/(1^{p+1})}=C(a+b-p-1,a-1) >0 for a>=p+1,b>=p (p in 3..13), boundary a=p / b=p-1 gives 0")
    for lam,k,p in [((6,1,1,1,1,1),6,5),((4,1,1,1),4,3)]:
        Ts,Wm=build_W_modp(lam,k,p); ED=eigdata(lam,k,Ts); f=len(Ts)
        P=sorted(c for c in ED if c%p==0); A=ED[p][0]; C=ED[-p][0]
        mu_ok= ED[p][1]=={(p,):A} and ED[-p][1]=={(1,)*p:C}
        O=max(o for c in P for o in ED[c][2].values()); rk=rank_mod(Wm,p)
        rep(P==[-p,p] and mu_ok and rk<=f-A-C<f-O,f"Corollary H instance {lam} k={k} p={p} f={f}: P={P}, V_p=(S^({p}))^{A}, V_-p=(S^(1^{p}))^{C}; rank_F{p} W={rk} <= f-A-C={f-A-C} < Conj7.4 predicted {f-O}  [{time.time()-t0:.1f}s]")
    print("--- negative controls (each must be REJECTED / detected) ---")
    # NC1: perturbed W entry
    Ts,W=cache[((5,2),4)]; W1=[r[:] for r in W]; W1[0][1]+=1
    try: check_case((5,2),4,3,W1,Ts); r=False
    except AssertionError: r=True
    rep(r,"NC1 perturbed W entry (+1) -> trace/eigen check rejects")
    # NC2: perturbed by +3 on diagonal (invisible mod 3)
    W2=[r[:] for r in W]; W2[0][0]+=3
    try: check_case((5,2),4,3,W2,Ts); r=False
    except AssertionError: r=True
    rep(r,"NC2 +3 on diagonal (invisible mod 3) -> exact trace check rejects")
    # NC3: wrong decomposition table (S_3 p=3 row (2,1) -> [0,1]) -> dimension check rejects
    old=DEC[(3,3)][1][(2,1)]; DEC[(3,3)][1][(2,1)]=[0,1]
    try: check_tables(); r=False
    except AssertionError: r=True
    DEC[(3,3)][1][(2,1)]=old; check_tables()
    rep(r,"NC3 corrupted decomposition matrix S_3 p=3 -> dim/consistency check rejects")
    # NC4: baseline where Conj holds: (4,2) k=4 p=3 -> criterion must NOT claim failure
    ok,msg,(rk,lb,pred,ds)=check_case((4,2),4,3)
    rep((not ok) and rk==pred and f"{lb}" is not None and len(syt((4,2)))-lb>=pred,"NC4 (4,2),k=4,p=3 (Conj holds, rank=pred=%d): criterion not triggered"%pred)
    # NC5: (4,2,1) k=4 p=3 (A=B) not covered by closed form
    rep(not k4p3_covered((4,2,1)),"NC5 (4,2,1),k=4,p=3 has A=B=2 -> closed-form criterion correctly NOT triggered")
    # NC6: wrong k (X_5 matrix presented as X_4) -> trace check rejects
    Ts5,W5=build_W((5,2),5)
    try: check_case((5,2),4,3,W5,Ts5); r=False
    except AssertionError: r=True
    rep(r,"NC6 X_5 matrix presented as X_4 -> eigen-data mismatch rejects")
    # NC7: wrong prime p=2 at k=4 for (4,1,1,1): D(21) projective at p=2 -> no failure forced
    ok,msg,_=check_case((4,1,1,1),4,2)
    rep(not ok,"NC7 (4,1,1,1),k=4 with p=2 -> bound not below prediction (criterion silent): "+msg)
    # NC8: drop one eigenvalue from P (claim using only c=3 for (4,1,1,1)) -> bound collapses to trivial
    ED=eigdata((4,1,1,1),4); f=20
    cols,rows=DEC[(3,3)]; dims=DIMD[(3,3)]
    lb3=sum(dims[t]*sum(x*rows[mu][t] for mu,x in ED[3][1].items()) for t in range(2))
    rep(f-lb3>=f-max(o for c in ED if c%3==0 for o in ED[c][2].values()),"NC8 dropped term (only c=3) -> no contradiction with prediction")
    # NC9: fake 'lattice' L + (1/p) e_0 must fail S_n-invariance
    mats,G=build_ops((4,1,1,1),[(i,i+1) for i in range(6)]); f=20; p=3
    basis=[[1 if t==0 else 0 for t in range(f)]]+[[p if t==i else 0 for t in range(f)] for i in range(1,f)]
    Bc=[[basis[j][i] for j in range(f)] for i in range(f)]
    bad=False
    for Sm in mats:
        MB=[[sum(Sm[i][t]*Bc[t][j] for t in range(f)) for j in range(f)] for i in range(f)]
        X=solve_frac(Bc,MB)
        if not all(x.denominator==1 for r in X for x in r): bad=True
    rep(bad,"NC9 fake lattice L+(1/3)e_0 for (4,1,1,1) -> S_7-invariance check rejects")
    # NC10: p=2 analogue of Corollary H (triv == sign mod 2): criterion must be silent for hook (3,1,1), k=3
    ED=eigdata((3,1,1),3); cols,rows=DEC[(2,2)] if (2,2) in DEC else ([(2,),],{(2,):[1],(1,1):[1]}); 
    multA=ED[2][1].get((2,),0); multC=ED[-2][1].get((1,1),0)
    rep(max(multA,multC)<=max(o for c in ED if c%2==0 for o in ED[c][2].values()),"NC10 p=2 (trivial=sign mod 2) hook (3,1,1),k=3: H-type bound collapses to max(A,C) -> no claim (k=3 is clank-lab's regime)")
    print(f"elapsed {time.time()-t0:.1f}s"); print("VERIFY: ALL CHECKS PASSED" if allok else "VERIFY: FAILURES"); sys.exit(0 if allok else 1)
