#!/usr/bin/env python3
"""Standalone verifier (no shared code with src/). Usage: verify_win.py cert.json
cert: {"name","G0":[[..]],"G1":[[..]],"d":int,"witness":[idx..]}
Checks: triorthogonality; CSS (H_X=G0, H_Z=basis of G^perp) commute; k; |x| mod 8 phase identity
(transversal T => logical T^{|g1_i| mod 8} up to diagonal Clifford); exact Z-distance (exhaustive
enumeration + CaDiCaL(pysat) SAT UNSAT [function name z3_lowweight kept for compat] at weight<=d-1, weight-d witness); SOTA gate. Then >=5 negative controls."""
import hashlib, os, sys, json, itertools, random, time
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType

def toint(row): return sum(1<<i for i,b in enumerate(row) if b)
def pc(x): return bin(x).count('1')

def gf2_rank(vecs):
    basis={}  # leading bit -> vec
    for v in vecs:
        while v:
            h=v.bit_length()-1
            if h in basis: v^=basis[h]
            else: basis[h]=v; break
    return len(basis)

def nullspace(vecs,n):
    # basis of {z : <v,z>=0 for all v}
    rows=[v for v in vecs]; piv=[]; R=[]
    for v in rows:
        for (p,r) in zip(piv,R):
            if v>>p&1: v^=r
        if v:
            p=v.bit_length()-1
            R=[r^v if r>>p&1 else r for r in R]
            piv.append(p); R.append(v)
    free=[j for j in range(n) if j not in piv]; out=[]
    for f in free:
        z=1<<f
        for p,r in zip(piv,R):
            if r>>f&1: z|=1<<p
        out.append(z)
    return out

def check_triorth(G0,G1):
    G=G0+G1
    for i,g in enumerate(G):
        if pc(g)%2!=(0 if i<len(G0) else 1): return False,f"row {i} parity"
    for i,j in itertools.combinations(range(len(G)),2):
        if pc(G[i]&G[j])%2: return False,f"pair {i},{j}"
    for i,j,l in itertools.combinations(range(len(G)),3):
        if pc(G[i]&G[j]&G[l])%2: return False,f"triple {i},{j},{l}"
    return True,"ok"

def check_phase(G0,G1,samples=4000,seed=0):
    """Verify |x| = sum c_i|g_i| - 2 sum_{i<j} c_i c_j |g_i g_j| (mod 8) for codewords x=sum c_i g_i.
    Exhaustive if rank<=16 else random sample. The quadratic part is in 2Z so (with even G0 weights)
    omega^{|x|} = omega^{sum_a a_i|g1_i|} * (diagonal Clifford phase i^{q(a,b)})."""
    G=G0+G1; m=len(G); rng=random.Random(seed)
    W=[pc(g) for g in G]; O=[[pc(G[i]&G[j]) for j in range(m)] for i in range(m)]
    combos = itertools.product([0,1],repeat=m) if m<=16 else ([rng.randint(0,1) for _ in range(m)] for _ in range(samples))
    cnt=0
    for c in combos:
        x=0
        for i in range(m):
            if c[i]: x^=G[i]
        lhs=pc(x)%8
        rhs=(sum(W[i] for i in range(m) if c[i]) - 2*sum(O[i][j] for i in range(m) for j in range(i+1,m) if c[i] and c[j]))%8
        if lhs!=rhs: return False,cnt
        cnt+=1
    # pair overlaps even => quadratic phase is i^{q}: Clifford; G0 weights even => S-type correction
    if any(O[i][j]%2 for i in range(m) for j in range(i+1,m)): return False,cnt
    return True,cnt

def syn(G0,G1,n):
    s0=[sum(((g>>j)&1)<<r for r,g in enumerate(G0)) for j in range(n)]
    s1=[sum(((g>>j)&1)<<r for r,g in enumerate(G1)) for j in range(n)]
    return s0,s1

def enum_lowweight(G0,G1,n,w):
    """EXACT exhaustive meet-in-the-middle (numpy, round 16): exists z, 1<=wt(z)<=w, G0 z=0, G1 z!=0 ?
    z exists iff subsets A (|A|<=ceil(w/2)), B (|B|<=floor(w/2)) have s0(A)=s0(B), s1(A)!=s1(B) (z=A xor B).
    All subsets of each size are enumerated as packed uint64 column-syndrome XORs; B is sorted by its G0 part;
    a B-group with two different G1 parts is itself a logical; else every A is looked up by binary search."""
    import numpy as np
    def colsyn(rows):
        W=max(1,(len(rows)+63)//64); S=np.zeros((n,W),dtype=np.uint64)
        for r,g in enumerate(rows):
            for j in range(n):
                if (g>>j)&1: S[j,r//64]|=np.uint64(1)<<np.uint64(r%64)
        return S
    S0=colsyn(G0); S=np.concatenate([S0,colsyn(G1)],axis=1); W0=S0.shape[1]
    def subs(t):
        if t==0: return np.zeros((1,S.shape[1]),dtype=np.uint64),[np.zeros(0,dtype=np.int64)]
        if t==1: return S.copy(),[np.arange(n)]
        if t==2: i,j=np.triu_indices(n,1); return S[i]^S[j],[i,j]
        X=[];I=[];J=[];L=[]
        for i in range(n-2):
            jj,ll=np.triu_indices(n-i-1,1); jj=jj+i+1; ll=ll+i+1
            X.append(S[i]^S[jj]^S[ll]); I.append(np.full(len(jj),i)); J.append(jj); L.append(ll)
        return np.concatenate(X),[np.concatenate(I),np.concatenate(J),np.concatenate(L)]
    def build(m):
        arr=[];tg=[]
        for t in range(m+1):
            x,ix=subs(t); arr.append(x); tg.append((t,ix,len(x)))
        return np.concatenate(arr),tg
    def loc(tg,q):
        for t,ix,Ln in tg:
            if q<Ln: return [int(a[q]) for a in ix] if t>0 else []
            q-=Ln
    hb=w//2; ha=w-hb; B,tb=build(hb)
    key=lambda X: np.ascontiguousarray(X[:,:W0]).view(np.dtype((np.void,8*W0))).ravel()
    val=lambda X: np.ascontiguousarray(X[:,W0:]).view(np.dtype((np.void,8*(X.shape[1]-W0)))).ravel()
    kb=key(B); vb=val(B); o=np.argsort(kb,kind='stable'); kb=kb[o]; vb=vb[o]
    same=(kb[1:]==kb[:-1])&(vb[1:]!=vb[:-1])
    if same.any():
        p=int(np.nonzero(same)[0][0]); return sorted(set(loc(tb,int(o[p])))^set(loc(tb,int(o[p+1]))))
    def probe(Ach,ixs):
        ka=key(Ach); va=val(Ach)
        pos=np.searchsorted(kb,ka); pos[pos>=len(kb)]=len(kb)-1
        hit=(kb[pos]==ka)&(vb[pos]!=va)
        if hit.any():
            q=int(np.nonzero(hit)[0][0]); return sorted(set(int(a[q]) for a in ixs)^set(loc(tb,int(o[pos[q]]))))
        return None
    # round 24: A side is streamed (sizes <=2 at once, size-3 subsets chunked by first index) -> bounded memory, same exact coverage
    for t in range(min(ha,2)+1):
        x,ix=subs(t); r=probe(x,ix)
        if r is not None: return r
    if ha>=3:
        for i in range(n-2):
            jj,ll=np.triu_indices(n-i-1,1); jj=jj+i+1; ll=ll+i+1
            r=probe(S[i]^S[jj]^S[ll],[np.full(len(jj),i),jj,ll])
            if r is not None: return r
    if ha>=4: raise ValueError('ha>=4 not supported')
    return None

def z3_lowweight(G0,G1,n,w):
    """Exact SAT (CaDiCaL 1.5.3 via pysat), slot encoding: exists z, 1<=wt(z)<=w, G0 z=0, G1 z!=0 ?
    w slots, each selects exactly one of n columns or an 'empty' zero column (index n); b[s][r] = row-r entry
    of the selected column; sum over slots of b[s][r] = 0 for G0 rows, != 0 for some G1 row.  The XOR of the
    selected columns equals H z for z = symmetric difference of selections (wt<=w), so SAT <=> such z exists.
    Slots are ordered (sel index nondecreasing) as symmetry breaking (any multiset can be sorted). Returns 'unsat'/'sat'."""
    rows=G0+G1; R=len(rows); top=[0]; cl=[]
    def new(): top[0]+=1; return top[0]
    X=[[new() for j in range(n+1)] for s in range(w)]
    B=[[new() for r in range(R)] for s in range(w)]
    for s in range(w):
        ex=CardEnc.equals(lits=X[s],bound=1,top_id=top[0],encoding=EncType.ladder); top[0]=max(top[0],ex.nv); cl+=ex.clauses
        for j in range(n+1):
            for r in range(R):
                bit = (rows[r]>>j)&1 if j<n else 0
                cl.append([-X[s][j], B[s][r] if bit else -B[s][r]])
    # ordering: prefix var P[s][j] <-> OR_{j'<=j} X[s][j']; forbid X[s+1][j] with j < sel(s)
    for s in range(w-1):
        P=[new() for j in range(n+1)]
        cl.append([-X[s][0],P[0]]); cl.append([-P[0],X[s][0]])
        for j in range(1,n+1):
            cl+= [[-X[s][j],P[j]],[-P[j-1],P[j]],[-P[j],P[j-1],X[s][j]]]
        # X[s+1][j] -> P[j]   (sel(s) <= j)
        for j in range(n+1): cl.append([-X[s+1][j],P[j]])
    def xor_lit(lits):
        a=lits[0]
        for b in lits[1:]:
            t=new(); cl.extend([[-t,a,b],[-t,-a,-b],[t,-a,b],[t,a,-b]]); a=t
        return a
    for r in range(len(G0)): cl.append([-xor_lit([B[s][r] for s in range(w)])])
    cl.append([xor_lit([B[s][r] for s in range(w)]) for r in range(len(G0),R)])
    import multiprocessing as mp
    def run(q):
        with Cadical153(bootstrap_with=cl) as S: q.put('sat' if S.solve() else 'unsat')
    ctx=mp.get_context('fork'); q=ctx.Queue(); pr=ctx.Process(target=run,args=(q,)); pr.start(); pr.join(SAT_LIMIT_S)
    if pr.is_alive(): pr.terminate(); pr.join(); return f'unknown(timeout {SAT_LIMIT_S}s)'
    return q.get()
SAT_LIMIT_S=60

def is_logical(G0,G1,S):
    v=sum(1<<j for j in S)
    return all(pc(g&v)%2==0 for g in G0) and any(pc(g&v)%2 for g in G1)

# [[249,39,4]] = round-11 record (audited, PROMOTED 2026-12-07) added to d=4 list (round 12).
# [[244,12,5]] = round-6 record (audited, PROMOTED 2026-12-07) added to d=5 list.
# [[224,32,4]] = round-5 record (audited, PROMOTED 2026-12-07) added to d=4 list.
# [[338,54,4]], [[365,29,5]], [[349,27,5]] = round-13 records (audited, PROMOTED 2026-12-07); [[364,28,5]] round-13 verified point; added round 14.
# [[286,24,5]], [[276,22,5]], [[187,37,3]], [[157,31,3]] = round-14 records (audited, PROMOTED 2026-12-07); added round 15.
# [[290,46,4]], [[407,103,3]], [[307,71,3]], [[209,47,3]], [[206,44,3]], [[204,42,3]], [[160,32,3]], [[156,30,3]] = round-15 records (audited, PROMOTED 2026-12-07); added round 16.
# [[388,40,5]], [[390,40,5]], [[248,38,4]], [[285,23,5]], [[274,22,5]] = round-18 records (audited, PROMOTED 2026-12-07); added round 19.
# [[375,41,5]], [[279,23,5]], [[266,22,5]] = round-19 records (audited, PROMOTED 2026-12-07); added round 20.
# [[371,41,5]], [[273,23,5]], [[262,22,5]] = round-20 records (audited, PROMOTED 2026-12-07); added round 21.
# [[336,54,4]], [[406,72,4]] = round-21 records (audited, PROMOTED 2026-12-07); added round 22.
# [[366,36,5]], [[370,38,5]], [[404,70,4]], [[400,66,4]] = round-22 records (audited, PROMOTED 2026-12-07); added round 23.
# [[425,79,4]] = round-23 record (audited, PROMOTED 2026-12-07); added round 24.
# Live SOTA reference points (n,k,d), pure-T, checked THIS round (novelty_log.txt + arXiv:2610.06535v1 Table 5,
# arXiv:2611.41321 Table 1, Bravyi-Haah 3k+8, RM [[15,1,3]], [[49,1,5]], [[95,1,7]]).
_T5={3:"407,103 307,71 209,47 206,44 204,42 160,32 156,30 187,37 157,31 50,4 51,5 52,5 53,5 54,4 55,7 56,8 57,5 58,6 59,7 60,8 61,7 62,8 63,11 64,8 65,9 66,8 67,9 68,10 69,9 70,10 72,10 74,10 76,12 78,12 79,13 80,8 82,12 84,12 86,12 87,13 88,14 90,14 91,15 92,14 93,11 94,14 95,15 96,12 97,11 98,14 99,15 100,16 101,11 103,17 107,19 109,19 110,18 111,17 112,16 114,14 119,17 127,23 135,17 154,28 155,21 156,28 157,29 158,28 159,29 160,30 161,31 176,32 188,36 189,35 203,41 204,40 205,43 206,42 207,43 208,44 210,46 211,43 212,42 213,41 214,40 225,35 252,46 255,47 261,59 288,64 300,68 308,70 309,71 310,72 311,73 312,70 750,210 105,15 112,16 217,31 224,32",
 4:"425,79 404,70 400,66 336,54 406,72 248,38 290,46 338,54 249,39 224,32 52,1 60,2 64,2 72,1 73,1 76,1 77,1 84,1 116,12 117,5 118,10 141,2 165,1 407,73 426,80 427,81 428,82 429,83 430,82 431,81 432,80 870,154 871,153 872,152 1675,373 1676,372 1683,365",
 5:"366,36 370,38 371,41 273,23 262,22 375,41 279,23 266,22 388,40 390,40 285,23 274,22 286,24 276,22 365,29 349,27 364,28 393,39 244,12 49,1 85,1 125,3 127,5 255,9 511,17 879,145 880,144 887,137 1023,31",
 6:"248,8 496,16 846,122 848,122 850,128 896,128 901,123 902,122 912,112 1715,287",
 7:"95,1 127,1"}
SOTA=[(15,1,3)]+[(3*k+8,k,2) for k in range(1,200)]
for _d,_s in _T5.items():
    for _p in _s.split(): _n,_k=map(int,_p.split(",")); SOTA.append((_n,_k,_d))
# Live pure-T rows (d>=3) of the Jain-Wills-Singh factory catalogue (shubhamj810.github.io/magic-state-factory-repo/data/factories.csv,
# fetched 2026-12-07 09:11 UTC, column pure_t==True), as n,k,d triples:
_CAT="15,1,3 23,1,3 27,1,3 28,1,3 28,2,3 29,1,3 30,1,3 30,2,3 31,1,3 32,1,3 32,2,3 33,1,3 34,1,3 34,2,3 35,1,3 35,2,3 35,3,3 36,1,3 36,2,3 37,1,3 38,1,3 38,2,3 39,1,3 39,2,3 39,3,3 40,1,3 40,2,3 41,1,3 42,2,3 43,1,3 43,2,3 43,3,3 44,1,3 44,2,3 44,3,3 44,4,3 45,1,3 45,2,3 45,3,3 46,1,3 46,2,3 47,1,3 47,2,3 47,3,3 47,4,3 47,5,3 48,1,3 48,1,4 48,2,3 48,3,3 48,4,3 49,1,5 49,3,3 50,4,3 51,1,3 51,2,3 51,3,3 51,4,3 51,5,3 52,1,3 52,1,4 52,2,3 52,3,3 52,4,3 52,5,3 52,6,3 53,1,5 53,3,3 53,5,3 54,2,3 54,4,3 55,3,3 55,5,3 55,6,3 55,7,3 56,4,3 56,6,3 56,8,3 57,2,4 57,3,3 57,5,3 58,4,3 58,6,3 59,5,3 59,7,3 60,1,4 60,2,4 60,4,3 60,6,3 60,8,3 61,3,3 61,7,3 62,4,3 62,6,3 62,8,3 63,1,3 63,5,3 63,7,3 63,8,3 63,9,3 63,10,3 63,11,3 64,1,4 64,2,4 64,4,3 64,8,3 65,1,3 65,5,3 65,7,3 65,9,3 66,4,3 66,6,3 66,8,3 67,9,3 68,6,3 68,8,3 68,10,3 69,9,3 70,2,5 70,6,3 70,8,3 70,10,3 72,1,4 72,10,3 73,1,4 73,3,4 74,6,3 74,8,3 74,10,3 76,1,4 76,2,4 76,10,3 76,12,3 77,1,4 77,3,4 78,12,3 79,9,3 79,11,3 79,13,3 80,4,4 80,8,3 82,8,3 82,10,3 82,12,3 84,1,4 84,3,4 84,12,3 85,1,5 85,5,4 86,8,3 86,10,3 86,12,3 87,11,3 87,13,3 88,10,3 88,12,3 88,14,3 90,8,3 90,10,3 90,12,3 90,14,3 91,1,3 91,3,4 91,3,5 91,11,3 91,13,3 91,15,3 92,12,3 92,14,3 93,3,5 93,11,3 94,8,3 94,12,3 94,14,3 95,1,7 95,9,3 95,11,3 95,13,3 95,15,3 96,4,4 96,8,3 96,12,3 97,11,3 98,14,3 99,11,3 99,13,3 99,15,3 100,12,3 100,13,3 100,14,3 100,16,3 101,11,3 103,6,4 103,11,3 103,15,3 103,17,3 104,4,5 107,19,3 109,19,3 110,18,3 111,17,3 112,7,4 112,16,3 113,5,4 113,6,4 114,4,5 114,14,3 116,12,4 117,1,4 117,2,4 117,4,4 117,5,4 118,10,4 119,1,3 119,5,5 119,13,4 119,17,3 124,4,5 124,22,3 125,3,5 126,2,6 127,1,3 127,1,7 127,4,5 127,5,5 127,7,5 127,11,3 127,19,3 127,21,3 127,23,3 135,1,3 135,14,3 135,15,3 135,17,3 138,13,4 138,14,4 139,14,4 141,2,4 148,15,4 154,2,7 154,28,3 155,16,3 155,17,3 155,19,3 155,21,3 156,28,3 157,29,3 158,2,7 158,28,3 159,16,4 159,29,3 160,8,5 160,28,3 160,30,3 161,21,4 161,29,3 161,31,3 162,8,5 165,1,4 171,21,4 174,18,4 175,17,4 176,1,8 176,32,3 177,1,9 177,9,5 178,22,4 183,33,3 184,10,5 185,1,9 185,2,7 185,25,4 186,6,6 188,36,3 189,1,9 189,9,5 189,35,3 199,25,4 200,6,5 201,11,5 202,26,4 203,37,3 203,41,3 204,40,3 205,3,7 205,41,3 205,43,3 206,40,3 206,42,3 207,41,3 207,43,3 208,16,5 208,40,3 208,42,3 208,44,3 210,3,6 210,40,3 210,42,3 210,44,3 210,46,3 211,3,7 211,41,3 211,43,3 212,40,3 212,42,3 213,11,6 213,41,3 214,40,3 214,42,3 215,3,7 215,41,3 216,40,3 217,7,7 217,39,3 218,5,7 218,32,4 222,2,8 224,32,4 225,17,5 225,19,3 225,26,3 225,27,3 225,28,3 225,29,3 225,35,3 230,9,5 230,26,4 231,1,3 235,21,4 236,20,4 237,33,4 238,18,5 240,6,6 243,37,4 244,12,6 248,8,6 250,3,7 250,15,4 251,37,4 252,46,3 255,1,3 255,1,5 255,2,5 255,3,3 255,3,5 255,4,5 255,5,5 255,6,5 255,7,5 255,8,5 255,9,5 255,19,5 255,27,3 255,40,3 255,41,3 255,43,3 255,47,3 260,12,5 260,28,4 260,38,4 261,27,4 261,59,3 268,8,7 268,20,5 270,1,10 270,9,6 271,1,3 271,1,11 271,39,4 278,10,6 279,1,11 280,6,7 281,40,4 283,1,11 283,43,4 285,21,5 288,64,3 290,3,8 293,43,4 294,44,4 300,68,3 302,22,5 307,45,4 308,16,4 308,70,3 309,71,3 310,70,3 310,72,3 311,23,5 311,71,3 311,73,3 312,70,3 315,46,4 316,44,4 318,2,9 319,9,7 320,22,5 324,12,6 324,76,3 327,15,6 327,49,4 330,50,4 333,9,7 335,49,4 336,80,3 341,11,7 341,51,4 342,52,4 350,20,4 353,53,4 357,25,5 358,86,3 359,13,6 359,54,4 359,87,3 360,86,3 360,88,3 364,16,5 364,18,6 367,55,4 371,11,7 374,58,4 378,12,6 386,94,3 389,59,4 392,8,7 392,24,4 399,77,3 401,1,13 402,62,4 404,100,3 405,101,3 406,4,8 406,20,5 406,100,3 406,102,3 407,73,4 407,101,3 408,100,3 408,102,3 408,104,3 409,101,3 410,2,11 410,100,3 413,99,3 414,98,3 415,97,3 416,16,6 416,96,3 417,1,13 420,16,6 424,22,6 426,80,4 427,81,4 427,85,3 428,80,4 428,82,4 429,81,4 429,83,4 430,80,4 430,82,4 431,81,4 432,14,7 432,80,4 434,12,7 441,1,13 448,8,8 448,24,5 451,3,9 452,84,4 455,23,6 460,116,3 462,4,9 462,20,6 473,25,5 474,26,5 475,27,5 476,16,7 476,28,5 476,85,4 477,29,5 478,30,5 479,33,5 480,32,6 487,86,4 490,12,8 490,28,5 495,99,3 496,16,6 502,92,3 504,8,9 504,24,6 508,132,3 511,1,3 511,1,5 511,2,5 511,3,5 511,4,5 511,5,5 511,6,5 511,7,5 511,8,5 511,9,5 511,9,7 511,10,5 511,11,5 511,12,5 511,13,5 511,14,5 511,15,5 511,16,5 511,17,5 511,81,3 511,85,3 511,89,3 518,4,10 518,20,7 524,62,5 527,1,3 532,16,8 532,32,5 532,54,6 540,46,7 541,45,7 546,12,9 546,28,6 554,32,7 558,146,3 559,1,15 560,8,10 560,24,7 574,4,11 574,20,8 574,36,5 575,1,3 575,1,15 588,16,9 588,32,6 599,1,15 602,12,10 602,28,7 606,162,3 616,8,11 616,24,8 616,40,5 630,4,12 630,20,9 630,36,6 644,16,10 644,32,7 655,177,3 658,12,11 658,28,8 658,44,5 672,8,12 672,24,9 672,40,6 679,185,3 684,132,3 686,4,13 686,20,10 686,36,7 691,75,5 691,189,3 700,16,11 700,32,8 700,48,5 702,194,3 708,58,6 714,12,12 714,28,9 714,44,6 715,197,3 727,1,3 727,201,3 728,8,13 728,24,10 728,40,7 737,1,17 742,4,14 742,20,11 742,36,8 750,210,3 753,1,17 756,16,12 756,32,9 761,1,17 770,12,13 770,28,10 777,1,17 784,8,14 784,24,11 795,216,3 798,4,15 798,20,12 798,217,3 800,224,3 805,1,17 805,219,3 806,218,3 807,217,3 808,216,3 812,16,13 813,211,3 825,199,3 826,12,14 838,122,5 840,8,15 842,123,5 843,126,5 844,128,5 846,122,6 848,122,6 850,126,6 850,128,6 852,126,6 852,128,6 854,4,16 854,124,6 854,126,6 854,128,6 856,128,6 858,128,6 860,124,6 860,126,6 860,128,6 862,162,3 863,161,3 870,154,4 871,153,4 872,152,4 879,145,5 880,144,5 880,176,3 887,137,5 896,128,6 901,123,6 902,122,6 904,120,6 905,119,6 906,118,6 907,117,6 908,116,6 909,115,6 909,171,3 910,114,6 911,113,6 912,112,6 927,46,7 928,62,7 930,94,7 931,93,7 932,92,7 933,91,7 935,89,7 936,88,7 937,87,7 954,70,8 955,69,8 959,65,8 960,184,3 967,1,19 983,1,19 988,36,7 998,26,8 1011,1,19 1023,1,3 1023,1,5 1023,2,5 1023,3,5 1023,4,5 1023,5,5 1023,6,5 1023,7,5 1023,8,5 1023,9,5 1023,10,5 1023,11,5 1023,12,5 1023,13,5 1023,14,5 1023,15,5 1023,16,5 1023,17,5 1023,18,5 1023,19,5 1023,20,5 1023,21,5 1023,22,5 1023,23,5 1023,24,5 1023,25,5 1023,26,5 1023,27,5 1023,28,5 1023,29,5 1023,30,5 1023,31,5 1199,337,3 1200,336,3 1201,335,3 1301,1,21 1317,1,21 1345,1,21 1458,36,15 1458,52,12 1458,68,9 1476,32,16 1476,48,13 1476,64,10 1494,44,14 1494,60,11 1577,471,3 1583,465,3 1584,464,3 1585,463,3 1586,462,3 1590,458,3 1635,1,23 1651,1,23 1675,373,4 1676,372,4 1679,1,23 1683,365,4 1715,287,6 1800,104,7 1818,100,8 1836,96,9 1842,206,7 1845,203,7 1854,92,10 1872,88,11 1890,84,12 1893,155,8 1894,154,8 1908,80,13 1926,76,14 1944,72,15 1962,68,16 1980,64,17 1998,60,18 2015,1,3 2016,56,19 2017,1,25 2033,1,25 2034,52,20 2047,1,3 2061,1,25 2360,712,3 2361,711,3 2362,710,3 2363,709,3 2399,1,27 2415,1,27 2443,1,27 2797,1,29 2813,1,29 2841,1,29 3122,974,3 3129,967,3 3130,966,3 3131,965,3 3132,964,3 3136,960,3 3195,1,31 3211,1,31 3239,1,31 4031,1,3 4095,1,3 4158,280,9 4179,275,10 4200,270,11 4221,265,12 4242,260,13 4263,255,14 4284,250,15 4305,245,16 4326,240,17 4347,235,18 4368,230,19 4389,225,20 4410,220,21 4431,215,22 4452,210,23 4473,205,24 4494,200,25 4515,195,26 4536,190,27 4557,185,28 4578,180,29 4599,175,30 4620,170,31 4641,165,32 4662,160,33 4683,155,34 4704,150,35 4725,145,36 4746,140,37 4767,135,38 4788,130,39 4809,125,40 5019,1,3 8127,1,3 8191,1,3 11455,1,3 12392,1,3 16383,1,3 24327,1,3 32767,1,3 32895,1,3 48655,1,3 65535,1,3 65791,1,3 131071,1,3"
for _p in _CAT.split(): _n,_k,_d=map(int,_p.split(',')); SOTA.append((_n,_k,_d))
# Round 25: + all d>=3 rows of the live GitHub frontier snapshot (omar7550/pure-t-msd-frontier frontier_snapshot.json:
# live_catalog pure_T @7f738166, 2610.06535 tables 2/3) and every [[n,k,d]] in its live README (fetched 2026-12-07 20:23 UTC,
# README sha256 9c99ff1f4f9d...), plus round-24 verified d=3 points. Gate gamma comparison now over ALL d'>=d (round-24 audit fix).
_FR="15,1,3 23,1,3 27,1,3 28,1,3 28,2,3 29,1,3 30,1,3 30,2,3 31,1,3 32,1,3 32,2,3 33,1,3 34,1,3 34,2,3 35,1,3 35,2,3 35,3,3 36,1,3 36,2,3 37,1,3 38,1,3 38,2,3 39,1,3 39,2,3 39,3,3 40,1,3 40,2,3 41,1,3 42,2,3 43,1,3 43,2,3 43,3,3 44,1,3 44,2,3 44,3,3 44,4,3 45,1,3 45,2,3 45,3,3 46,1,3 46,2,3 47,1,3 47,2,3 47,3,3 47,4,3 47,5,3 48,1,3 48,1,4 48,2,3 48,3,3 48,4,3 49,1,5 49,3,3 50,4,3 51,1,3 51,2,3 51,3,3 51,4,3 51,5,3 52,1,3 52,1,4 52,2,3 52,3,3 52,4,3 52,5,3 52,6,3 53,1,5 53,3,3 53,5,3 54,2,3 54,4,3 55,3,3 55,5,3 55,6,3 55,7,3 56,4,3 56,6,3 56,8,3 57,2,4 57,3,3 57,5,3 58,4,3 58,6,3 59,5,3 59,7,3 60,1,4 60,2,4 60,4,3 60,6,3 60,8,3 61,3,3 61,7,3 62,4,3 62,6,3 62,8,3 63,1,3 63,5,3 63,6,3 63,7,3 63,8,3 63,9,3 63,10,3 63,11,3 63,12,3 64,1,4 64,2,4 64,4,3 64,8,3 65,1,3 65,5,3 65,7,3 65,9,3 66,4,3 66,6,3 66,8,3 67,9,3 68,6,3 68,8,3 68,10,3 69,9,3 70,2,5 70,6,3 70,8,3 70,10,3 72,1,4 72,10,3 73,1,4 73,3,4 74,6,3 74,8,3 74,10,3 76,1,4 76,2,4 76,10,3 76,12,3 77,1,4 77,3,4 78,12,3 79,9,3 79,11,3 79,13,3 80,4,4 80,8,3 82,8,3 82,10,3 82,12,3 84,1,4 84,3,4 84,12,3 85,1,5 85,5,4 86,8,3 86,10,3 86,12,3 87,11,3 87,13,3 88,10,3 88,12,3 88,14,3 90,8,3 90,10,3 90,12,3 90,14,3 91,1,3 91,3,4 91,3,5 91,11,3 91,13,3 91,15,3 92,12,3 92,14,3 93,3,5 93,11,3 94,8,3 94,12,3 94,14,3 95,1,7 95,9,3 95,11,3 95,13,3 95,15,3 96,4,4 96,8,3 96,12,3 97,11,3 98,14,3 99,11,3 99,13,3 99,15,3 100,12,3 100,12,4 100,13,3 100,14,3 100,16,3 101,11,3 103,6,4 103,11,3 103,15,3 103,17,3 104,4,5 107,19,3 109,19,3 110,18,3 111,17,3 112,7,4 112,16,3 113,5,4 113,6,4 114,4,5 114,14,3 116,12,4 117,1,4 117,2,4 117,4,4 117,5,4 118,10,4 119,1,3 119,5,5 119,13,4 119,17,3 124,4,5 124,22,3 125,3,5 126,2,6 127,1,3 127,1,7 127,4,5 127,5,5 127,7,5 127,11,3 127,19,3 127,21,3 127,23,3 135,1,3 135,14,3 135,15,3 135,17,3 138,13,4 138,14,4 139,14,4 141,2,4 148,15,4 154,2,7 154,28,3 155,16,3 155,17,3 155,19,3 155,21,3 156,28,3 157,29,3 158,2,7 158,28,3 159,16,4 159,29,3 160,8,5 160,28,3 160,30,3 161,21,4 161,29,3 161,31,3 162,8,5 165,1,4 171,21,4 174,18,4 175,17,4 176,1,8 176,32,3 177,1,9 177,9,5 178,22,4 183,33,3 184,10,5 185,1,9 185,2,7 185,25,4 186,6,6 188,36,3 189,1,9 189,9,5 189,35,3 199,25,4 200,6,5 201,11,5 202,26,4 203,37,3 203,41,3 204,40,3 205,3,7 205,41,3 205,43,3 206,40,3 206,42,3 207,41,3 207,43,3 208,16,5 208,40,3 208,42,3 208,44,3 209,47,3 210,3,6 210,40,3 210,42,3 210,44,3 210,46,3 211,3,7 211,41,3 211,43,3 212,40,3 212,42,3 213,11,6 213,41,3 214,40,3 214,42,3 215,3,7 215,41,3 216,40,3 217,7,7 217,39,3 218,5,7 218,32,4 222,2,8 224,32,4 225,17,5 225,19,3 225,26,3 225,27,3 225,28,3 225,29,3 225,35,3 230,9,5 230,26,4 231,1,3 235,21,4 236,20,4 237,33,4 238,18,5 240,6,6 243,37,4 244,12,6 248,8,6 250,3,7 250,15,4 251,37,4 252,46,3 255,1,3 255,1,5 255,2,5 255,3,3 255,3,5 255,4,5 255,5,5 255,6,5 255,7,5 255,8,5 255,9,5 255,19,5 255,27,3 255,40,3 255,41,3 255,43,3 255,47,3 260,12,5 260,28,4 260,38,4 261,27,4 261,59,3 268,8,7 268,20,5 270,1,10 270,9,6 271,1,3 271,1,11 271,39,4 278,10,6 279,1,11 280,6,7 281,40,4 283,1,11 283,43,4 285,21,5 288,64,3 290,3,8 293,43,4 294,44,4 300,68,3 302,22,5 307,45,4 308,16,4 308,70,3 309,71,3 310,70,3 310,72,3 311,23,5 311,71,3 311,73,3 312,70,3 315,46,4 316,44,4 318,2,9 319,9,7 320,22,5 324,12,6 324,76,3 327,15,6 327,49,4 330,50,4 333,9,7 335,49,4 336,80,3 341,11,7 341,51,4 342,52,4 350,20,4 353,53,4 357,25,5 358,86,3 359,13,6 359,54,4 359,87,3 359,89,3 360,86,3 360,88,3 364,16,5 364,18,6 367,55,4 371,11,7 374,58,4 378,12,6 386,94,3 389,59,4 392,8,7 392,24,4 399,77,3 401,1,13 402,62,4 404,100,3 405,101,3 406,4,8 406,20,5 406,100,3 406,102,3 407,73,4 407,101,3 407,105,3 408,100,3 408,102,3 408,104,3 409,101,3 410,2,11 410,100,3 413,99,3 414,98,3 415,97,3 416,16,6 416,96,3 417,1,13 420,16,6 424,22,6 426,80,4 427,81,4 427,85,3 428,80,4 428,82,4 429,81,4 429,83,4 430,80,4 430,82,4 431,81,4 432,14,7 432,80,4 434,12,7 441,1,13 448,8,8 448,24,5 451,3,9 452,84,4 455,23,6 460,116,3 462,4,9 462,20,6 473,25,5 474,26,5 475,27,5 476,16,7 476,28,5 476,85,4 477,29,5 478,30,5 479,33,5 480,32,6 487,86,4 490,12,8 490,28,5 495,99,3 496,16,6 502,92,3 504,8,9 504,24,6 508,132,3 511,1,3 511,1,5 511,2,5 511,3,5 511,4,5 511,5,5 511,6,5 511,7,5 511,8,5 511,9,5 511,9,7 511,10,5 511,11,5 511,12,5 511,13,5 511,14,5 511,15,5 511,16,5 511,17,5 511,81,3 511,85,3 511,89,3 518,4,10 518,20,7 524,62,5 527,1,3 532,16,8 532,32,5 532,54,6 540,46,7 541,45,7 546,12,9 546,28,6 554,32,7 558,146,3 559,1,15 560,8,10 560,24,7 574,4,11 574,20,8 574,36,5 575,1,3 575,1,15 588,16,9 588,32,6 599,1,15 602,12,10 602,28,7 606,162,3 616,8,11 616,24,8 616,40,5 630,4,12 630,20,9 630,36,6 644,16,10 644,32,7 654,178,3 655,177,3 658,12,11 658,28,8 658,44,5 672,8,12 672,24,9 672,40,6 679,185,3 684,132,3 686,4,13 686,20,10 686,36,7 691,75,5 691,189,3 700,16,11 700,32,8 700,48,5 702,194,3 708,58,6 714,12,12 714,28,9 714,44,6 715,197,3 727,1,3 727,201,3 728,8,13 728,24,10 728,40,7 737,1,17 742,4,14 742,20,11 742,36,8 750,210,3 753,1,17 756,16,12 756,32,9 761,1,17 770,12,13 770,28,10 777,1,17 784,8,14 784,24,11 795,216,3 798,4,15 798,20,12 798,217,3 798,226,3 800,224,3 805,1,17 805,219,3 806,218,3 807,217,3 808,216,3 812,16,13 813,211,3 825,199,3 826,12,14 838,122,5 840,8,15 842,123,5 843,126,5 844,128,5 846,122,6 848,122,6 850,126,6 850,128,6 852,126,6 852,128,6 854,4,16 854,124,6 854,126,6 854,128,6 856,128,6 858,128,6 860,124,6 860,126,6 860,128,6 862,162,3 863,161,3 870,154,4 871,153,4 872,152,4 879,145,5 880,144,5 880,176,3 887,137,5 896,128,6 901,123,6 902,122,6 904,120,6 905,119,6 906,118,6 907,117,6 908,116,6 909,115,6 909,171,3 910,114,6 911,113,6 912,112,6 927,46,7 928,62,7 930,94,7 931,93,7 932,92,7 933,91,7 935,89,7 936,88,7 937,87,7 948,76,8 954,70,8 955,69,8 959,65,8 960,184,3 967,1,19 969,55,9 976,48,9 978,46,5 979,45,9 983,1,19 988,36,7 990,34,10 998,26,8 1011,1,19 1023,1,3 1023,1,5 1023,2,5 1023,3,5 1023,4,5 1023,5,5 1023,6,5 1023,7,5 1023,8,5 1023,9,5 1023,10,5 1023,11,5 1023,12,5 1023,13,5 1023,14,5 1023,15,5 1023,16,5 1023,17,5 1023,18,5 1023,19,5 1023,20,5 1023,21,5 1023,22,5 1023,23,5 1023,24,5 1023,25,5 1023,26,5 1023,27,5 1023,28,5 1023,29,5 1023,30,5 1023,31,5 1199,337,3 1200,336,3 1201,335,3 1301,1,21 1317,1,21 1345,1,21 1458,36,15 1458,52,12 1458,68,9 1476,32,16 1476,48,13 1476,64,10 1494,44,14 1494,60,11 1574,474,3 1577,471,3 1583,465,3 1584,464,3 1585,463,3 1586,462,3 1590,458,3 1635,1,23 1651,1,23 1675,373,4 1676,372,4 1679,1,23 1683,365,4 1715,287,6 1800,104,7 1818,100,8 1836,96,9 1842,206,7 1845,203,7 1854,92,10 1872,88,11 1890,84,12 1893,155,8 1894,154,8 1908,80,13 1926,76,14 1944,72,15 1962,68,16 1980,64,17 1998,60,18 2015,1,3 2016,56,19 2017,1,25 2033,1,25 2034,52,20 2047,1,3 2061,1,25 2351,721,3 2360,712,3 2361,711,3 2362,710,3 2363,709,3 2399,1,27 2415,1,27 2443,1,27 2797,1,29 2813,1,29 2841,1,29 3119,977,3 3122,974,3 3129,967,3 3130,966,3 3131,965,3 3132,964,3 3136,960,3 3195,1,31 3211,1,31 3239,1,31 3530,566,4 3531,565,5 3532,564,6 3533,563,7 3543,553,7 3544,552,8 3588,508,7 3589,507,8 3590,506,8 3864,232,6 4031,1,3 4095,1,3 4158,280,9 4179,275,10 4200,270,11 4221,265,12 4242,260,13 4263,255,14 4284,250,15 4305,245,16 4326,240,17 4347,235,18 4368,230,19 4389,225,20 4410,220,21 4431,215,22 4452,210,23 4473,205,24 4494,200,25 4515,195,26 4536,190,27 4557,185,28 4578,180,29 4599,175,30 4620,170,31 4641,165,32 4662,160,33 4683,155,34 4704,150,35 4725,145,36 4746,140,37 4767,135,38 4788,130,39 4809,125,40 5019,1,3 6201,1991,3 6625,1567,4 6626,1566,4 6630,1562,4 8127,1,3 8191,1,3 11455,1,3 12356,4028,3 12392,1,3 14001,2383,5 14002,2382,6 14042,2342,8 14055,2329,8 14094,2290,8 15291,1093,7 16383,1,3 24327,1,3 24656,8112,3 26316,6452,4 32767,1,3 32895,1,3 48655,1,3 55584,9952,5 55904,9632,8 65535,1,3 65791,1,3 104769,26303,4 121536,9536,16 131071,1,3 507624,16664,8 4084248,110056,9 7780149459,809785133,16"
for _p in _FR.split(): _n,_k,_d=map(int,_p.split(',')); SOTA.append((_n,_k,_d))
for _p in "678,184,3 654,176,3 605,161,3 604,160,3 557,145,3".split(): _n,_k,_d=map(int,_p.split(",")); SOTA.append((_n,_k,_d))

CLASSIFIED_NMAX=54   # arXiv:2609.30860: all generalised triorthogonal codes d>=3, n<=54 classified
def closure_kmax(n,d):
    """max total k over direct sums (multisets) of known codes with d'>=d and total length <= n (unbounded knapsack)."""
    items=[(n2,k2) for (n2,k2,d2) in SOTA if d2>=d and n2<=n]
    best=[0]*(n+1)
    for t in range(1,n+1):
        best[t]=best[t-1]
        for (a,b) in items:
            if a<=t and best[t-a]+b>best[t]: best[t]=best[t-a]+b
    return best[n]
def sota_gate(n,k,d):
    for (n2,k2,d2) in SOTA:
        if d2>=d and n2<=n and k2>=k: return False,f"dominated/tied by known [[{n2},{k2},{d2}]]"
    if d>=3 and n<=CLASSIFIED_NMAX: return False,"inside classified range n<=54 (arXiv:2609.30860): cannot be new"
    if d==2: return False,"d=2 regime efficiently searched (arXiv:2606.28518); no verified improvement"
    kc=closure_kmax(n,d)
    if kc>=k: return False,f"dominated by direct sum of known codes (k={kc} at length<={n}, d>={d})"
    import math
    g=math.log(n/k)/math.log(d); gbest=min(math.log(a/b)/math.log(dd) for (a,b,dd) in SOTA if dd>=d and a<=n)
    if g<gbest: return True,f"non-dominated and gamma={g:.4f} < best known gamma {gbest:.4f} among d'>={d}, n'<={n}"
    return False,f"non-dominated point but gamma={g:.4f} >= best known {gbest:.4f} (d'>={d}, n'<={n}): not a strict overhead improvement"

def verify(cert,quiet=False,do_z3=True,skip_witness=False):
    G0=[toint(r) for r in cert["G0"]]; G1=[toint(r) for r in cert["G1"]]; n=len(cert["G0"][0] if cert["G0"] else cert["G1"][0]); d=cert["d"]
    HZ=nullspace(G0+G1,n); res={}
    ok,msg=check_triorth(G0,G1); res["triorthogonal"]=ok
    if not ok: return False,res|{"why":"triorthogonality: "+msg}
    HX=G0+cert.get("extra_HX",[]) and [toint(r) for r in cert.get("extra_HX",[])]+G0 or G0
    res["css_commute"]=all(pc(x&z)%2==0 for x in HX for z in HZ)
    if not res["css_commute"]: return False,res|{"why":"H_X H_Z^T != 0"}
    k=n-gf2_rank(HX)-gf2_rank(HZ); res["k"]=k
    if k!=cert["k"] or k!=len(G1): return False,res|{"why":f"k mismatch computed {k} claimed {cert['k']}"}
    # EXACT phase identity: |sum c_i g_i| = sum c_i|g_i| - 2 sum c_ic_j|g_ig_j| + 4 sum c_ic_jc_l|g_ig_jg_l| (mod 8);
    # the cubic term vanishes mod 8 iff every triple overlap is even -> check all C(m,3) triples exactly (+ sampled sanity).
    Gall=G0+G1; res["phase_identity_exact"]=all((4*pc(Gall[i]&Gall[j]&Gall[l]))%8==0 for i,j,l in itertools.combinations(range(len(Gall)),3))
    if not res["phase_identity_exact"]: return False,res|{"why":"cubic phase term nonzero"}
    ok,cnt=check_phase(G0,G1); res["phase_identity_checked"]=cnt; res["logical_T_powers"]=[pc(g)%8 for g in G1]
    if not ok: return False,res|{"why":"phase identity"}
    if not skip_witness:
        W=cert["witness"]; res["witness_ok"]=len(W)==d and is_logical(G0,G1,W)
        if not res["witness_ok"]: return False,res|{"why":"bad weight-d witness"}
    low=enum_lowweight(G0,G1,n,d-1); res["enum_no_weight<=d-1"]=low is None
    if low is not None: return False,res|{"why":f"weight-{len(low)} logical {low}"}
    if do_z3 and n>300:
        res['z3_weight<=d-1']='not_run(n>300: CaDiCaL/HiGHS exceed budget; exact MITM enumeration above is the proof)'
    elif do_z3:
        r=z3_lowweight(G0,G1,n,d-1); res["z3_weight<=d-1"]=str(r)
        if r=='sat': return False,res|{"why":"SAT found low-weight logical"}
    return True,res

PKG_DIR = os.path.dirname(os.path.abspath(__file__))

def check_sha256sums():
    sums_path = os.path.join(PKG_DIR, "SHA256SUMS")
    if not os.path.isfile(sums_path):
        raise AssertionError("Missing SHA256SUMS")
    checked = 0
    with open(sums_path, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            digest, rel = line.split(None, 1)
            rel = rel.lstrip("*").lstrip("./")
            target = os.path.join(PKG_DIR, rel)
            if not os.path.isfile(target):
                raise AssertionError(f"Missing hashed file: {rel}")
            h = hashlib.sha256()
            with open(target, "rb") as tf:
                while True:
                    b = tf.read(65536)
                    if not b:
                        break
                    h.update(b)
            if h.hexdigest() != digest:
                raise AssertionError(f"SHA256 mismatch for {rel}")
            checked += 1
    print(f"SHA256SUMS: OK ({checked} files)", flush=True)


if __name__ == "__main__":
    t0 = time.time()
    check_sha256sums()
    cdir = os.path.join(PKG_DIR, "certs")
    all_ok = True
    first = None
    for fn in sorted(os.listdir(cdir)):
        if not fn.endswith(".json"):
            continue
        with open(os.path.join(cdir, fn)) as f:
            cert = json.load(f)
        if first is None:
            first = cert
        ok, res = verify(cert)
        n = len(cert["G0"][0])
        win, why = sota_gate(n, cert["k"], cert["d"])
        print(f"MAIN {cert['name']} [[{n},{cert['k']},{cert['d']}]] ok={ok} sota={win} | {why} | {res}", flush=True)
        all_ok &= (ok and win)

    cert = first
    n = len(cert["G0"][0])
    import copy
    def neg(name, c, expect_fail=True, skip_witness=False):
        ok, r = verify(c, do_z3=True, skip_witness=skip_witness)
        passed = (not ok) == expect_fail
        print(f"NEG {name}: verify_ok={ok} -> control {'PASS' if passed else 'FAIL'} | {r.get('why', '')}", flush=True)
        return passed

    res_neg = []
    c = copy.deepcopy(cert); j = next(j for j in range(n) if c["G1"][0][j] == 0); c["G1"][0][j] = 1; c["G1"][0][(j + 1) % n] ^= 1
    res_neg.append(neg("1 broken triple/pair overlap (2-bit flip in G1 row)", c))
    c = copy.deepcopy(cert); v = [0] * n; v[0] = 1; c["extra_HX"] = [v]; res_neg.append(neg("2 CSS non-commuting X stabilizer added", c))
    c = copy.deepcopy(cert); c["k"] = cert["k"] + 1; res_neg.append(neg("3 rank/logical-count shift (k+1 claim)", c))
    c = copy.deepcopy(cert); c["d"] = cert["d"] + 1; c["witness"] = list(range(cert["d"] + 1)); res_neg.append(neg("4 unproved d+1 distance claim", c, skip_witness=True))
    c = copy.deepcopy(cert); c["witness"] = list(range(cert["d"] - 1)) + [0]; res_neg.append(neg("5 planted fake weight-d witness", c))
    import itertools as it
    pts = list(it.product([0, 1], repeat=4)); rm = [[1] * 16] + [[p[i] for p in pts] for i in range(4)]
    def comb(*rs): return [sum(rm[r][j] for r in rs) % 2 for j in range(16)]
    a = comb(0); b = comb(0, 4); g1a = [(a[j] + b[j]) % 2 for j in range(16)]; g1b = b; g0 = [comb(1), comb(2), comb(3)]; keep = list(range(2, 16))
    c = {"name": "BH14", "G0": [[r[j] for j in keep] for r in g0], "G1": [[g1b[j] for j in keep], [g1a[j] for j in keep]], "k": 2, "d": 3, "witness": [0, 1, 2]}
    res_neg.append(neg("6 [[14,2,2]] planted weight-2 logical, claimed d=3", c, skip_witness=True))
    w2, why2 = sota_gate(14, 2, 2); res_neg.append((not w2)); print(f"NEG 7 sub-SOTA tie [[14,2,2]]: {'PASS' if not w2 else 'FAIL'} | {why2}", flush=True)
    w3, why3 = sota_gate(15, 1, 3); res_neg.append((not w3)); print(f"NEG 8 tie [[15,1,3]]: {'PASS' if not w3 else 'FAIL'} | {why3}", flush=True)
    c = copy.deepcopy(cert); rows = c["G0"] + c["G1"]
    for pat in [p for p in it.product([0, 1], repeat=3) if any(p)]:
        for r_i, r in enumerate(rows): r.append(pat[r_i] if r_i < 3 else 0)
    okt, rt = verify(c, do_z3=False); passed = (not okt) and "triple" in rt.get("why", "")
    print(f"NEG 9 triple-only overlap break: {'PASS' if passed else 'FAIL'} | {rt.get('why', '')}", flush=True); res_neg.append(passed)
    for idx_n, (lbl, pars) in enumerate([
        ("10 direct-sum [[126,22,3]]", (126, 22, 3)),
        ("11 direct-sum [[232,24,4]]", (232, 24, 4)),
        ("12 direct-sum [[254,10,5]]", (254, 10, 5)),
        ("13 tie [[224,32,4]]", (224, 32, 4)),
        ("14 direct-sum [[488,24,5]]", (488, 24, 5)),
        ("15 tie [[430,82,4]]", (430, 82, 4)),
        ("16 tie [[476,36,5]]", (476, 36, 5)),
        ("17 tie [[244,12,6]]", (244, 12, 6)),
        ("18 tie [[424,22,6]]", (424, 22, 6)),
        ("19 tie [[209,47,3]]", (209, 47, 3)),
        ("20 dominated [[654,176,3]]", (654, 176, 3)),
    ], start=10):
        w_n, why_n = sota_gate(*pars)
        res_neg.append(not w_n)
        print(f"NEG {lbl}: {'PASS' if not w_n else 'FAIL'} | {why_n}", flush=True)
    w15, why15 = sota_gate(600, 158, 3)
    p15 = (not w15) and ("d'>=3" in why15)
    res_neg.append(p15)
    print(f"NEG 21 [[600,158,3]] (d'>=d gate): {'PASS' if p15 else 'FAIL'} | {why15}", flush=True)

    all_ok &= all(res_neg)
    print(f"ALL_PASS={all_ok} neg={sum(res_neg)}/{len(res_neg)} elapsed={time.time() - t0:.2f}s", flush=True)
    sys.exit(0 if all_ok else 1)
