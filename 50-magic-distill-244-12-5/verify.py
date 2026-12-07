#!/usr/bin/env python3
"""Standalone verifier (no shared code with src/). Usage: verify_win.py cert.json
cert: {"name","G0":[[..]],"G1":[[..]],"d":int,"witness":[idx..]}
Checks: triorthogonality; CSS (H_X=G0, H_Z=basis of G^perp) commute; k; |x| mod 8 phase identity
(transversal T => logical T^{|g1_i| mod 8} up to diagonal Clifford); exact Z-distance (exhaustive
enumeration + CaDiCaL(pysat) SAT UNSAT [function name z3_lowweight kept for compat] at weight<=d-1, weight-d witness); SOTA gate. Then >=5 negative controls."""
import sys, os, json, hashlib, itertools, random, time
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
    """EXACT exhaustive (meet-in-the-middle): exists z, 1<=wt(z)<=w, G0 z=0, G1 z!=0 ?
    z exists iff there are subsets A (|A|<=ceil(w/2)), B (|B|<=floor(w/2)) with s0(A)=s0(B), s1(A)!=s1(B)
    (then z=A xor B has wt<=w, G0 z=0, G1 z!=0; conversely split any such z). Returns a witness list or None."""
    s0,s1=syn(G0,G1,n); hb=w//2; ha=w-hb; tab={}
    for t in range(0,hb+1):
        for S in itertools.combinations(range(n),t):
            a=b=0
            for j in S: a^=s0[j]; b^=s1[j]
            tab.setdefault(a,{}).setdefault(b,S)
    for t in range(0,ha+1):
        for S in itertools.combinations(range(n),t):
            a=b=0
            for j in S: a^=s0[j]; b^=s1[j]
            D=tab.get(a)
            if D is None: continue
            for bb,T in D.items():
                if bb!=b: return sorted(set(S)^set(T))
    return None

def z3_lowweight(G0,G1,n,w):
    """Exact SAT (CaDiCaL 1.5.3 via pysat): exists z, wt(z)<=w, G0 z=0, G1 z!=0 ?  returns 'unsat'/'sat'."""
    top=[n]; cl=[]
    def new(): top[0]+=1; return top[0]
    def xor_lit(lits):  # Tseitin chain, returns var t <-> XOR(lits)
        if not lits: f=new(); cl.append([-f]); return f
        a=lits[0]
        for b in lits[1:]:
            t=new(); cl.extend([[-t,a,b],[-t,-a,-b],[t,-a,b],[t,a,-b]]); a=t
        return a
    for g in G0:
        cl.append([-xor_lit([j+1 for j in range(n) if g>>j&1])])
    cl.append([xor_lit([j+1 for j in range(n) if g>>j&1]) for g in G1])
    card=CardEnc.atmost(lits=list(range(1,n+1)),bound=w,top_id=top[0],encoding=EncType.totalizer)
    with Cadical153(bootstrap_with=cl+card.clauses) as S:
        return 'sat' if S.solve() else 'unsat'

def is_logical(G0,G1,S):
    v=sum(1<<j for j in S)
    return all(pc(g&v)%2==0 for g in G0) and any(pc(g&v)%2 for g in G1)

# [[224,32,4]] = round-5 record (audited, PROMOTED 2026-12-07) added to d=4 list.
# Live SOTA reference points (n,k,d), pure-T, checked THIS round (novelty_log.txt + arXiv:2610.06535v1 Table 5,
# arXiv:2611.41321 Table 1, Bravyi-Haah 3k+8, RM [[15,1,3]], [[49,1,5]], [[95,1,7]]).
_T5={3:"50,4 51,5 52,5 53,5 54,4 55,7 56,8 57,5 58,6 59,7 60,8 61,7 62,8 63,11 64,8 65,9 66,8 67,9 68,10 69,9 70,10 72,10 74,10 76,12 78,12 79,13 80,8 82,12 84,12 86,12 87,13 88,14 90,14 91,15 92,14 93,11 94,14 95,15 96,12 97,11 98,14 99,15 100,16 101,11 103,17 107,19 109,19 110,18 111,17 112,16 114,14 119,17 127,23 135,17 154,28 155,21 156,28 157,29 158,28 159,29 160,30 161,31 176,32 188,36 189,35 203,41 204,40 205,43 206,42 207,43 208,44 210,46 211,43 212,42 213,41 214,40 225,35 252,46 255,47 261,59 288,64 300,68 308,70 309,71 310,72 311,73 312,70 750,210 105,15 112,16 217,31 224,32",
 4:"224,32 52,1 60,2 64,2 72,1 73,1 76,1 77,1 84,1 116,12 117,5 118,10 141,2 165,1 407,73 426,80 427,81 428,82 429,83 430,82 431,81 432,80 870,154 871,153 872,152 1675,373 1676,372 1683,365",
 5:"49,1 85,1 125,3 127,5 255,9 511,17 879,145 880,144 887,137 1023,31",
 6:"248,8 496,16 846,122 848,122 850,128 896,128 901,123 902,122 912,112 1715,287",
 7:"95,1 127,1"}
SOTA=[(15,1,3)]+[(3*k+8,k,2) for k in range(1,200)]
for _d,_s in _T5.items():
    for _p in _s.split(): _n,_k=map(int,_p.split(",")); SOTA.append((_n,_k,_d))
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
    g=math.log(n/k)/math.log(d); gbest=min(math.log(a/b)/math.log(dd) for (a,b,dd) in SOTA if dd==d and a<=n)
    if g<gbest: return True,f"non-dominated and gamma={g:.4f} < best known gamma {gbest:.4f} among d={d}, n'<={n}"
    return False,f"non-dominated point but gamma={g:.4f} >= best known {gbest:.4f} (d={d}, n'<={n}): not a strict overhead improvement"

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
    if do_z3:
        r=z3_lowweight(G0,G1,n,d-1); res["z3_weight<=d-1"]=str(r)
        if r!='unsat': return False,res|{"why":"z3 not unsat"}
    return True,res

def check_sha256sums():
    root = os.path.dirname(os.path.abspath(__file__))
    sf = os.path.join(root, "SHA256SUMS")
    assert os.path.exists(sf), "Missing SHA256SUMS"
    cnt = 0
    for line in open(sf):
        line = line.strip()
        if not line:
            continue
        digest, rel = line.split(None, 1)
        rel = rel.lstrip("*./")
        got = hashlib.sha256(open(os.path.join(root, rel), "rb").read()).hexdigest()
        assert got == digest, f"SHA256 mismatch on {rel}"
        cnt += 1
    print(f"SHA256SUMS OK ({cnt} files)")

if __name__=="__main__":
    t0=time.time()
    root=os.path.dirname(os.path.abspath(__file__))
    check_sha256sums()
    cert_path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(root, "cert_m8_d5_k12.json")
    cert=json.load(open(cert_path))
    ok,res=verify(cert); n=len(cert["G0"][0]); print("MAIN",cert["name"],f"[[{n},{cert['k']},{cert['d']}]]","exact_checks_pass=",ok,res)
    assert ok, f"Main certificate verification failed: {res}"
    win,why=sota_gate(n,cert["k"],cert["d"]); print("SOTA_GATE strict_improvement=",win,"|",why)
    assert win, f"SOTA gate failed: {why}"
    # ---- negative controls ----
    import copy
    def neg(name,c,expect_fail=True,skip_witness=False):
        ok,r=verify(c,do_z3=True,skip_witness=skip_witness); passed=(not ok)==expect_fail
        print(f"NEG {name}: verify_ok={ok} -> control {'PASS' if passed else 'FAIL'} | {r.get('why','')}"); return passed
    res_neg=[]
    c=copy.deepcopy(cert); j=next(j for j in range(n) if c["G1"][0][j]==0); c["G1"][0][j]=1; c["G1"][0][(j+1)%n]^=1
    res_neg.append(neg("1 broken triple/pair overlap (2-bit flip in G1 row)",c))
    c=copy.deepcopy(cert); v=[0]*n; v[0]=1; c["extra_HX"]=[v]; res_neg.append(neg("2 CSS non-commuting X stabilizer added",c))
    c=copy.deepcopy(cert); c["k"]=cert["k"]+1; res_neg.append(neg("3 rank/logical-count shift (k+1 claim)",c))
    c=copy.deepcopy(cert); c["d"]=cert["d"]+1; c["witness"]=list(range(cert["d"]+1)); res_neg.append(neg("4 unproved d+1 distance claim (witness check skipped; distance search must reject)",c,skip_witness=True))
    c=copy.deepcopy(cert); c["witness"]=list(range(cert["d"]-1))+[0] ; res_neg.append(neg("5 planted fake weight-d witness",c))
    # 6: planted low-weight logical: puncture RM(1,4) at 2 coords -> [[14,2,2]] claimed d=3
    import itertools as it
    pts=list(it.product([0,1],repeat=4)); rm=[[1]*16]+[[p[i] for p in pts] for i in range(4)]
    # basis with identity on coords 0? use coords 15 (1111) and 14 (1110): rows 1, x3 -> combine
    def comb(*rs): return [sum(rm[r][j] for r in rs)%2 for j in range(16)]
    full=[comb(0,1,2,3,4)]  # placeholder replaced below
    # explicit construction: G rows vanishing at coords {0,1} vs identity there (coords 0=(0000),1=(0001))
    a=comb(0); b=comb(0,4)  # 1 ; 1+x4 : at coord0 (0000): 1,1 ; coord1 (0001): 1,0
    g1a=[ (a[j]+b[j])%2 for j in range(16)]  # x4 : (0,1)
    g1b=b                                      # (1,0)
    g0=[comb(1),comb(2),comb(3)]               # x1,x2,x3 vanish at coords 0,1
    keep=list(range(2,16))
    c={"name":"BH14","G0":[[r[j] for j in keep] for r in g0],"G1":[[g1b[j] for j in keep],[g1a[j] for j in keep]],"k":2,"d":3,"witness":[0,1,2]}
    res_neg.append(neg("6 [[14,2,2]] planted weight-2 logical, claimed d=3 (witness check skipped)",c,skip_witness=True))
    c["d"]=2; c["witness"]=[0,1]; ok,r=verify(c); print("POS-CONTROL [[14,2,2]] d=2 exact verify:",ok, r.get('why',''))
    w2,why2=sota_gate(14,2,2); res_neg.append((not w2)); print(f"NEG 7 sub-SOTA tie [[14,2,2]] rejected by SOTA gate: {'PASS' if not w2 else 'FAIL'} | {why2}")
    w3,why3=sota_gate(15,1,3); res_neg.append((not w3)); print(f"NEG 8 tie [[15,1,3]] rejected: {'PASS' if not w3 else 'FAIL'} | {why3}")
    # 9: TRIPLE-ONLY break: append the 7 nonzero patterns on rows {0,1,2} as new columns -> weights & pairs stay even, triple(0,1,2) odd
    c=copy.deepcopy(cert); rows=c["G0"]+c["G1"]
    for pat in [p for p in it.product([0,1],repeat=3) if any(p)]:
        for r_i,r in enumerate(rows): r.append(pat[r_i] if r_i<3 else 0)
    okt,rt=verify(c,do_z3=False); passed=(not okt) and 'triple' in rt.get('why','')
    print(f"NEG 9 triple-only overlap break (pairs/weights intact): verify_ok={okt} -> control {'PASS' if passed else 'FAIL'} | {rt.get('why','')}"); res_neg.append(passed)
    w4,why4=sota_gate(126,22,3); res_neg.append(not w4); print(f"NEG 10 direct-sum [[126,22,3]]=2x[[63,11,3]] rejected: {'PASS' if not w4 else 'FAIL'} | {why4}")
    w5,why5=sota_gate(232,24,4); res_neg.append(not w5); print(f"NEG 11 direct-sum [[232,24,4]]=2x[[116,12,4]] rejected: {'PASS' if not w5 else 'FAIL'} | {why5}")
    w6,why6=sota_gate(254,10,5); res_neg.append(not w6); print(f"NEG 12 direct-sum [[254,10,5]]=2x[[127,5,5]] rejected: {'PASS' if not w6 else 'FAIL'} | {why6}")
    w7,why7=sota_gate(224,32,4); res_neg.append(not w7); print(f"NEG 13 tie with round-5 record [[224,32,4]] rejected: {'PASS' if not w7 else 'FAIL'} | {why7}")
    print(f"NEG_CONTROLS passed {sum(res_neg)}/{len(res_neg)}")
    assert sum(res_neg) == len(res_neg), "Some negative controls failed!"
    print(f"ALL_PASS TOTAL_RUNTIME_S {time.time()-t0:.2f}")
