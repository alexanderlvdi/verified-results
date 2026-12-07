#!/usr/bin/env python3
# Round-11 standalone exact verifier (imports no solver code).
# Target: U|x,y,z> = (-1)^{z.(x*y mod P)} |x,y,z> on 3m qubits (x,y,z in polynomial basis, bit k = coeff of t^k).
# Certificate: r rows over 3m bits (string position j <-> qubit j); each row = one T gate on that parity.
# Checks: (1) P irreducible; (2) exact F2 signature: N_a, N_ab even, N_abc == coefficient of target cubic;
# (3) EXHAUSTIVE mod-8 phase on ALL 2^(3m) basis states: sum_rows T-phase - 4 f(v) == S/CZ Clifford phase
#     sum_a N_a v_a - 2 sum_{a<b} N_ab v_a v_b (mod 8), with value 0 at v=0 (global phase +1); (4) strict T < SOTA.
import os, sys, time, hashlib, itertools, numpy as np
ROOT=os.path.dirname(os.path.abspath(__file__))
def check_sha256sums():
    sf=os.path.join(ROOT,'SHA256SUMS')
    assert os.path.exists(sf), 'Missing SHA256SUMS'
    cnt=0
    for line in open(sf):
        line=line.strip()
        if not line: continue
        h,rel=line.split(None,1); rel=rel.lstrip('*./')
        assert hashlib.sha256(open(os.path.join(ROOT,rel),'rb').read()).hexdigest()==h, f'SHA256 mismatch {rel}'
        cnt+=1
    print(f'SHA256SUMS OK ({cnt} files)',flush=True)
def irreducible(P):
    m=P.bit_length()-1
    def pmod(a,b):
        while a and a.bit_length()>=b.bit_length(): a^=b<<(a.bit_length()-b.bit_length())
        return a
    return m>=1 and all(pmod(P,d)!=0 for d in range(2,1<<(m//2+1)))
def cubic(m,P):
    f={}
    for i in range(m):
        for j in range(m):
            v=1<<(i+j)
            for s in range(2*m-2,m-1,-1):
                if v>>s&1: v^=P<<(s-m)
            for k in range(m):
                if v>>k&1: f[(i,m+j,2*m+k)]=1
    return f
def par(a):
    a=a^(a>>16); a^=a>>8; a^=a>>4; a^=a>>2; a^=a>>1; return a&1
def check(R,m,P,sota,exhaustive=True):
    n=3*m
    if R.shape[1]!=n: return 'REJECT width'
    if not irreducible(P): return 'REJECT P reducible'
    Ri=R.astype(np.int64); N1=Ri.sum(0); N2=Ri.T@Ri
    if (N1%2).any(): return 'REJECT signature mismatch (deg1)'
    if (N2[np.triu_indices(n,1)]%2).any(): return 'REJECT signature mismatch (deg2)'
    N3=np.einsum('ra,rb,rc->abc',Ri,Ri,Ri)%2; f=cubic(m,P)
    for a,b,c in itertools.combinations(range(n),3):
        if N3[a,b,c]!=f.get((a,b,c),0): return 'REJECT signature mismatch (deg3)'
    if exhaustive:
        masks=[int(''.join(map(str,r[::-1])),2) for r in R]  # bit j of mask = position j
        M=(1<<m)-1; CH=1<<22
        for lo in range(0,1<<n,CH):
            v=np.arange(lo,min(lo+CH,1<<n),dtype=np.uint32)
            ph=np.zeros(len(v),dtype=np.int64)
            for mk in masks: ph+=par(v&np.uint32(mk))
            x=v&M; y=(v>>m)&M; z=v>>(2*m); pr=np.zeros(len(v),dtype=np.uint32)
            for i in range(m): pr^=np.where((x>>i)&1==1,y<<i,0).astype(np.uint32)
            for s in range(2*m-2,m-1,-1): pr^=np.where((pr>>s)&1==1,np.uint32(P<<(s-m)),np.uint32(0))
            fv=par(pr&z).astype(np.int64)
            res=(ph-4*fv)%8
            pred=np.zeros(len(v),dtype=np.int64); bits=[((v>>a)&1).astype(np.int64) for a in range(n)]
            for a in range(n): pred+=N1[a]*bits[a]
            for a in range(n):
                for b in range(a+1,n):
                    if N2[a,b]%8: pred-=2*N2[a,b]*(bits[a]&bits[b])
            if ((pred-res)%8).any(): return 'REJECT exhaustive phase != S/CZ Clifford'
            if lo==0 and res[0]!=0: return 'REJECT global phase'
    T=len(R)
    if not T<sota: return f'REJECT T={T} not < sota {sota}'
    return f'ACCEPT T={T} < sota {sota}; signature exact;'+(f' exhaustive phase on all {1<<n} states = S/CZ Clifford, global phase +1' if exhaustive else '')
def load(fn):
    L=open(fn).read().split(); r,n=int(L[0]),int(L[1])
    R=np.array([[int(ch) for ch in s] for s in L[2:2+r]],dtype=np.uint8); assert R.shape==(r,n); return R
if __name__=='__main__':
    t0=time.time(); allok=True
    check_sha256sums()
    main=sys.argv[1] if len(sys.argv)>1 else os.path.join(ROOT,'gf2_8_T107.txt'); SOTA=113  # min(published 123 [2603.29894v2 Tab.1], prior 113)
    R=load(main); P=0x11b
    sym_path=os.path.join(ROOT,'gf2_8_T108_sym.txt')
    if os.path.exists(sym_path):
        Rs=load(sym_path)
        sout=check(Rs,8,P,SOTA,exhaustive=False)
        assert sout.startswith('ACCEPT'), f'T108_sym failed: {sout}'
        print(f'{"SYM  gf2_8_T108_sym.txt vs SOTA 113":42s} T={len(Rs)} P={hex(P)} {sout} [PASS]',flush=True)
    def flip(R): R=R.copy(); R[5,7]^=1; return R
    def swap(R): R=R.copy(); R[:,[0,16]]=R[:,[16,0]]; return R
    def repl(R):
        R=R.copy(); S={r.tobytes() for r in R}; v=R[3].copy(); i=0
        while v.tobytes() in S: v=R[3].copy(); v[i%24]^=1; v[(i*7+3)%24]^=1; i+=1
        R[3]=v; return R
    tests=[(f'MAIN {main} vs SOTA {SOTA}',R,P,SOTA,'ACCEPT',True),
           ('NC1 parity bitflip',flip(R),P,999,'REJECT',True),
           ('NC2 dropped T row',R[:-1],P,999,'REJECT',True),
           ('NC3 duplicated row',np.vstack([R,R[:1]]),P,999,'REJECT',True),
           ('NC4 wrong irreducible 0x11d',R,0x11d,999,'REJECT',True),
           ('NC5 reducible P 0x101',R,0x101,999,'REJECT',True),
           ('NC6 x0<->z0 swap',swap(R),P,999,'REJECT',True),
           ('NC7 replaced row',repl(R),P,999,'REJECT',True),
           (f'NC8 sub-SOTA threshold T vs {len(R)}',R,P,len(R),'REJECT',False)]
    for name,RR,PP,s,exp,ex in tests:
        t1=time.time(); out=check(RR,8,PP,s,ex); ok=out.startswith(exp); allok&=ok
        print(f'{name:42s} T={len(RR)} P={hex(PP)} {out} [{"PASS" if ok else "FAIL"}] {time.time()-t1:.1f}s',flush=True)
    print('ALL_CONTROLS_AS_EXPECTED' if allok else 'CONTROL_FAILURE', f'total {time.time()-t0:.1f}s')
    assert allok, 'One or more verification checks failed!'
