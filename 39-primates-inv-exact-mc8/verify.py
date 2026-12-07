#!/usr/bin/env python3
"""Standalone verifier (round 4). Shares no code with work/.
Claim: MC(PRIMATEs^{-1}) = 8.  Published (ePrint 2023/1721, Table 9): MC(PRIMATEs^{-1}) in [7,8].
 (1) upper bound: explicit XOR/AND/NOT circuit primateinv_8AND.json, exhaustively checked on all 32 inputs;
 (2) lower bound: embedded BFS over linear spans (written from scratch, different design from work/mcspan.cpp)
     proves no circuit with 7 ANDs exists.
Plus planted negative controls."""
import json, sys, os, subprocess, tempfile, time, copy, hashlib
ROOT = os.path.dirname(os.path.abspath(__file__))
T0=time.time()
# PRIMATEs v1.02 spec, Table 3 (decimal)
PRIM=[1,0,25,26,17,29,21,27,20,5,4,23,14,18,2,28,15,8,6,3,13,7,24,16,30,9,31,10,22,12,11,19]
assert sorted(PRIM)==list(range(32))
PINV=[0]*32
for x,y in enumerate(PRIM): PINV[y]=x
PUB_LOWER, PUB_UPPER = 7, 8

def check_circuit(c, spec, claim_and):
    n=c['n_inputs']; gates=c['gates']; outs=c['outputs']
    if n!=5 or len(outs)!=5: raise ValueError('bad shape')
    defined={f'in_{i}' for i in range(n)}; depth={f'in_{i}':0 for i in range(n)}
    val={f'in_{i}': sum(((x>>i)&1)<<x for x in range(32)) for i in range(n)}
    na=nx=nn=0; F=(1<<32)-1
    for k,g in enumerate(gates):
        op=g[0]; args=g[1:]; name=f'g{k}'
        if op in ('AND','XOR'):
            if len(args)!=2: raise ValueError('arity')
        elif op=='NOT':
            if len(args)!=1: raise ValueError('arity')
        else: raise ValueError('unknown op '+str(op))
        for a in args:
            if a not in defined: raise ValueError(f'undefined/forward wire {a} at {name} (cycle or dangling)')
        if op=='AND': val[name]=val[args[0]]&val[args[1]]; depth[name]=1+max(depth[a] for a in args); na+=1
        elif op=='XOR': val[name]=val[args[0]]^val[args[1]]; depth[name]=max(depth[a] for a in args); nx+=1
        else: val[name]=val[args[0]]^F; depth[name]=depth[args[0]]; nn+=1
        defined.add(name)
    for o in outs:
        if o not in defined: raise ValueError('dangling output')
    for x in range(32):
        y=sum(((val[outs[j]]>>x)&1)<<j for j in range(5))
        if y!=spec[x]: raise ValueError(f'wrong function at input {x}')
    if na!=claim_and: raise ValueError(f'AND count {na} != claimed {claim_and}')
    return dict(ANDs=na,XORs=nx,NOTs=nn,AND_depth=max(depth[o] for o in outs))

BFS_SRC=r'''
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <vector>
#include <unordered_set>
#include <algorithm>
typedef uint32_t W; typedef std::vector<W> B;
struct Hh{ size_t operator()(const B& b) const { size_t h=0x9e3779b97f4a7c15ull; for(W x:b){ h^=x+0x9e3779b9+(h<<6)+(h>>2);} return h; } };
static W ins(B& b, W x){ // b: fully reduced echelon rows (distinct top bits), kept sorted -> canonical
  for(W r: b) if(x & (1u<<(31-__builtin_clz(r)))) x^=r;
  if(!x) return 0; W t=1u<<(31-__builtin_clz(x));
  for(W& r: b) if(r & t) r^=x; b.push_back(x); std::sort(b.begin(),b.end()); return x; }
static W rd(const B& b, W x){ for(W r: b) if(x & (1u<<(31-__builtin_clz(r)))) x^=r; return x; }
int main(int c,char**v){ int K=atoi(v[1]); W O[5]; for(int j=0;j<5;j++) O[j]=(W)strtoul(v[2+j],0,16);
  B s0; ins(s0,0xFFFFFFFFu); for(int i=0;i<5;i++){ W t=0; for(int x=0;x<32;x++) if(x>>i&1) t|=1u<<x; ins(s0,t); }
  auto res=[&](const B& b){ B t=b; int r=0; for(int j=0;j<5;j++) if(ins(t,O[j])) r++; return r; };
  std::unordered_set<B,Hh> L; L.insert(s0); long long tot=0;
  for(int s=0;s<K;s++){
    std::unordered_set<B,Hh> N; int rem=K-s; // gates still to place, incl. this one
    long long kept=0;
    for(const B& b: L){ int r=res(b); if(r==0){ printf("FEASIBLE K=%d level=%d\n",K,s); return 0; }
      if(r>rem) continue;               // each AND lowers residual by <=1
      bool tight=(r==rem);              // then the new product must lie in span(b+O)\span(b)
      B bo=b; for(int j=0;j<5;j++) ins(bo,O[j]);
      int m=b.size(); std::vector<W> e(1u<<m); e[0]=0;
      for(unsigned x=1;x<(1u<<m);x++) e[x]=e[x&(x-1)]^b[__builtin_ctz(x)];
      std::unordered_set<W> seen;
      for(unsigned i=1;i<e.size();i++) for(unsigned j=i+1;j<e.size();j++){ W p=e[i]&e[j]; W q=rd(b,p); if(!q) continue;
        if(tight && rd(bo,p)) continue; if(!seen.insert(q).second) continue;
        B nb=b; ins(nb,q);
        if(s==K-1){ if(res(nb)==0){ printf("FEASIBLE K=%d level=%d\n",K,s+1); return 0; } continue; }
        N.insert(nb); kept++; } }
    printf("level %d spans=%zu next=%zu\n",s,L.size(),N.size()); fflush(stdout); tot+=L.size();
    L.swap(N); }
  printf("INFEASIBLE K=%d total_spans=%lld\n",K,tot); return 0; }
'''
_bin=None
def bfs_feasible(spec, K):
    global _bin
    if _bin is None:
        d=tempfile.mkdtemp(prefix='vw_'); src=os.path.join(d,'b.cpp'); _bin=os.path.join(d,'b')
        open(src,'w').write(BFS_SRC); subprocess.run(['g++','-O3','-o',_bin,src],check=True)
    O=[sum(((spec[x]>>j)&1)<<x for x in range(32)) for j in range(5)]
    out=subprocess.run([_bin,str(K)]+['%08x'%o for o in O],capture_output=True,text=True,timeout=110).stdout
    print('   bfs:',' | '.join(out.strip().splitlines()))
    if 'FEASIBLE K' in out and 'INFEASIBLE' not in out: return True
    if 'INFEASIBLE' in out: return False
    raise RuntimeError('bfs failed')

def main_claim(c, spec, lbK):
    st=check_circuit(c, spec, 8)
    lb_ok = not bfs_feasible(spec, lbK)   # no circuit with lbK ANDs  => MC >= lbK+1
    mc_lower = lbK+1 if lb_ok else None
    if not lb_ok: raise ValueError('lower bound failed')
    if not (mc_lower > PUB_LOWER and st['ANDs'] <= PUB_UPPER): raise ValueError(f'not an improvement over published [{PUB_LOWER},{PUB_UPPER}]')
    if mc_lower!=st['ANDs']: raise ValueError('bounds do not meet')
    return dict(st, MC_exact=st['ANDs'])

results=[]
def run(name, fn, expect_ok):
    try: r=fn(); ok=True
    except Exception as e: r=str(e); ok=False
    passed=(ok==expect_ok)
    results.append(passed); print(f"[{'PASS' if passed else 'FAIL'}] {name}: {'ACCEPT' if ok else 'REJECT'} -> {r}",flush=True)

sums_path = os.path.join(ROOT, 'SHA256SUMS')
if os.path.exists(sums_path):
    for line in open(sums_path):
        line = line.strip()
        if not line: continue
        digest, rel = line.split(None, 1)
        got = hashlib.sha256(open(os.path.join(ROOT, rel), 'rb').read()).hexdigest()
        assert got == digest, f'SHA256 mismatch on {rel}'
    print('[PASS] SHA256SUMS verified', flush=True)

C=json.load(open(sys.argv[1] if len(sys.argv)>1 else os.path.join(ROOT, 'primateinv_8AND.json')))
C_paar=json.load(open(os.path.join(ROOT, 'primateinv_8AND_paar.json')))
C_fwd=json.load(open(os.path.join(ROOT, 'primate_7AND_ctl.json')))
run('MAIN MC(PRIMATEs^-1)=8 (circuit + BFS lower bound K=7)', lambda: main_claim(C,PINV,7), True)
run('PAAR primateinv_8AND_paar.json (8 AND, 40 XOR)', lambda: check_circuit(C_paar,PINV,8), True)
run('FWD_CTL primate_7AND_ctl.json (forward PRIMATEs, 7 AND)', lambda: check_circuit(C_fwd,PRIM,7), True)
# negative controls
idxA=[i for i,g in enumerate(C['gates']) if g[0]=='AND']; idxX=[i for i,g in enumerate(C['gates']) if g[0]=='XOR']
c1=copy.deepcopy(C); c1['gates'][idxA[3]][0]='XOR'
run('NEG1 AND->XOR', lambda: check_circuit(c1,PINV,8), False)
c2=copy.deepcopy(C); c2['gates'][idxX[5]][0]='AND'
run('NEG2 XOR->AND', lambda: check_circuit(c2,PINV,8), False)
sp=list(PINV); sp[13]^=4
run('NEG3 spec bitflip on 1 of 32 inputs', lambda: check_circuit(C,sp,8), False)
c4=copy.deepcopy(C); g=c4['gates'][idxA[0]]; g[1]=f"g{len(c4['gates'])-1}"
run('NEG4 cycle/forward edge', lambda: check_circuit(c4,PINV,8), False)
c5=copy.deepcopy(C); c5['gates'].append(['AND','in_0','in_1'])
run('NEG5 hidden extra AND (count 9 vs claim 8)', lambda: check_circuit(c5,PINV,8), False)
run('NEG6 understated AND claim (7)', lambda: check_circuit(C,PINV,7), False)
c7=copy.deepcopy(C); c7['gates'][0][0]='OR'
run('NEG7 unknown op', lambda: check_circuit(c7,PINV,8), False)
run('NEG8 circuit vs forward PRIMATEs spec', lambda: check_circuit(C,PRIM,8), False)
def neg9():  # lower-bound engine must not be trivially UNSAT: Keccak chi (5-bit) has a 5-AND circuit
    chi=[sum(((((x>>i)&1)^((1^((x>>((i+1)%5))&1))&((x>>((i+2)%5))&1)))<<i) for i in range(5)) for x in range(32)]
    if bfs_feasible(chi,5): raise ValueError('feasible (correct: engine finds known 5-AND chi circuit)')
    return 'claimed infeasible'
run('NEG9 BFS sanity: Keccak chi K=5 must be FEASIBLE', neg9, False)
def neg10(): # weaker bound K=6 only gives MC>=7 = published lower bound: must be rejected as non-improving
    return main_claim(C,PINV,6)
run('NEG10 sub-SOTA lower bound (MC>=7 only)', neg10, False)
dt=time.time()-T0
print(('ALL_PASS' if all(results) else 'SOME_FAIL')+f' checks={len(results)} time={dt:.1f}s')
if not all(results): sys.exit(1)
