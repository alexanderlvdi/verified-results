#!/usr/bin/env python3
"""verify_win.py (round 7) -- standalone exact verifier, written from scratch, imports no solver code.
Certificate: file with header 'N n' then N rows of n=3m chars; row r <-> T gate on parity r.v, v=(x|y|z) in F2^{3m}.
Claim: prod_r T(r.v)^{+-1} == diag((-1)^{z.(x*y mod P)}) * (Clifford diagonal: S^a_i, CZ_ij), global phase +1.
Checks:
 A) exact F2 signature tensor: for all i<=j<=k, sum_r r_i r_j r_k == T_ijk (T = multiplier tensor, 0 off x-y-z triples)
 B) exhaustive integer phase evaluation over all 2^{3m} basis states: phi(v)=sum_r (r.v mod 2) mod 8;
    residual D=phi-4*f mod 8 must equal 2*L(v)+4*Q(v) (L in Z4-linear, Q F2-quadratic) on EVERY state, D(0)=0.
 C) independent F2 irreducibility check of P; D) strict T < SOTA.
usage: verify_win.py cert m P sota   |  verify_win.py --all  (main + negative controls)"""
import sys, os, hashlib, itertools, time, numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__))

def read_cert(fn):
    L=[l.split() for l in open(fn) if l.strip() and not l.startswith('#')]
    N,n=int(L[0][0]),int(L[0][1]); R=[l[0] for l in L[1:]]
    assert len(R)==N and all(len(r)==n for r in R), 'malformed'
    return np.array([[int(c) for c in r] for r in R],dtype=np.int64)

def irreducible(P,m):
    if P>>m!=1: return False
    for d in range(1,m//2+1):           # trial division by every polynomial of degree d
        for q in range(1<<d,1<<(d+1)):
            a=P
            while a.bit_length()>=q.bit_length(): a^=q<<(a.bit_length()-q.bit_length())
            if a==0: return False
    return True

def polymulmod(a,b,P,m):
    r=0
    for i in range(m):
        if (b>>i)&1: r^=a<<i
    for i in range(2*m-2,m-1,-1):
        if (r>>i)&1: r^=P<<(i-m)
    return r

def check(R,m,P,sota):
    n=3*m
    if R.shape[1]!=n: return False,'width'
    if not irreducible(P,m): return False,'P not irreducible'
    T=np.zeros((n,n,n),dtype=np.int64)
    for i in range(m):
        for j in range(m):
            w=polymulmod(1<<i,1<<j,P,m)
            for k in range(m):
                if (w>>k)&1:
                    for p in itertools.permutations((i,m+j,2*m+k)): T[p]=1
    S=np.einsum('ri,rj,rk->ijk',R,R,R)%2        # includes repeated indices (S1,S2 parts)
    if not np.array_equal(S,T): return False,'signature mismatch'
    # B) exhaustive phase
    N=1<<n; v=np.arange(N,dtype=np.int64)
    phi=np.zeros(N,dtype=np.int64)
    for r in R:
        mask=int(sum(int(b)<<i for i,b in enumerate(r)))
        w=v&mask; par=np.zeros(N,dtype=np.int64)
        while True:
            nz=w!=0
            if not nz.any(): break
            par^=(w&1); w>>=1
        phi+=par
    X=v&((1<<m)-1); Y=(v>>m)&((1<<m)-1); Z=v>>(2*m)
    # x*y mod P for all states via shift-and-add on arrays
    prod=np.zeros(N,dtype=np.int64); a=X.copy()
    for i in range(m):
        prod^=np.where((Y>>i)&1==1,a,0)
        a<<=1; a=np.where((a>>m)&1==1,a^P,a)
    f=np.zeros(N,dtype=np.int64); t=prod&Z
    for i in range(m): f^=(t>>i)&1
    D=(phi-4*f)%8
    if D[0]!=0: return False,'global phase'
    if (D%2).any(): return False,'odd residual (non-Clifford, T-type)'
    a1=[int(D[1<<i]) for i in range(n)]
    B=np.zeros((n,n),dtype=np.int64)
    for i in range(n):
        for j in range(i+1,n):
            q=(int(D[(1<<i)|(1<<j)])-a1[i]-a1[j])%8
            if q%4: return False,'CS-type residual (non-Clifford)'
            B[i,j]=q//4
    model=np.zeros(N,dtype=np.int64)
    for i in range(n): model+=a1[i]*((v>>i)&1)
    for i in range(n):
        for j in range(i+1,n):
            if B[i,j]: model+=4*(((v>>i)&(v>>j))&1)
    if not np.array_equal(model%8,D): return False,'residual not Clifford on some state'
    if not len(R)<sota: return False,f'T={len(R)} not < sota {sota}'
    return True,f'T={len(R)} < sota {sota}; signature exact; residual Clifford on all {N} states'

def run(tag,R,m,P,sota,expect):
    t0=time.time(); ok,msg=check(R,m,P,sota)
    res='ACCEPT' if ok else 'REJECT'
    print(f'{tag:28s} m={m} P={hex(P)} T={len(R)} {res}  {msg}  [{"PASS" if ok==expect else "FAIL"}] {time.time()-t0:.1f}s',flush=True)
    return ok==expect

if __name__=='__main__':
    sums_path = os.path.join(ROOT, 'SHA256SUMS')
    if os.path.exists(sums_path):
        for line in open(sums_path):
            line = line.strip()
            if not line: continue
            digest, rel = line.split(None, 1)
            got = hashlib.sha256(open(os.path.join(ROOT, rel), 'rb').read()).hexdigest()
            assert got == digest, f'SHA256 mismatch on {rel}'
        print('[PASS] SHA256SUMS verified', flush=True)
    if len(sys.argv) == 1:
        sys.argv = [sys.argv[0], '--all', os.path.join(ROOT, 'gf2_6_T71.txt') + ':6:0x43:77']
    if sys.argv[1]!='--all':
        R=read_cert(sys.argv[1]); ok=run('MAIN',R,int(sys.argv[2]),int(sys.argv[3],0),int(sys.argv[4]),True); sys.exit(0 if ok else 1)
    t0=time.time(); allok=True
    mains=[a.split(':') for a in sys.argv[2:]]   # fn:m:P:sota
    for fn,m,P,s in mains:
        m=int(m); P=int(P,0); s=int(s); R=read_cert(fn)
        allok&=run('MAIN '+os.path.basename(fn),R,m,P,s,True)
    fn,m,P,s=mains[0]; m=int(m); P=int(P,0); s=int(s); R=read_cert(fn); rng=np.random.default_rng(1)
    X=R.copy(); X[3,2]^=1;                         allok&=run('NC1 parity bitflip',X,m,P,s,False)
    X=R[1:].copy();                                allok&=run('NC2 dropped T row',X,m,P,s,False)
    X=np.vstack([R,R[5:6]]);                       allok&=run('NC3 duplicated row',X,m,P,s,False)
    Pw=next(q for q in range((1<<m)+1,1<<(m+1),2) if q!=P and irreducible(q,m))
    allok&=run(f'NC4 wrong irreducible {hex(Pw)}',R,m,Pw,s,False)
    allok&=run('NC5 sub-SOTA threshold',R,m,P,len(R),False)
    X=R.copy(); X[:,[0,2*m]]=X[:,[2*m,0]];          allok&=run('NC6 x0<->z0 swap (tensor)',X,m,P,s,False)
    X=R.copy(); X[7]=0; X[7,0]=1; X[7,1]=1          # replace row: residue no longer Clifford/matching
    allok&=run('NC7 replaced row',X,m,P,s,False)
    X=np.vstack([R,np.eye(3*m,dtype=np.int64)[0:1]]); allok&=run('NC8 extra T on qubit0',X,m,P,s+5,False)
    print('ALL_CONTROLS_AS_EXPECTED' if allok else 'SOME_CHECK_UNEXPECTED', f'total {time.time()-t0:.1f}s')
    sys.exit(0 if allok else 1)
