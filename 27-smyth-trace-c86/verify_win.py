#!/usr/bin/env python3
"""C86 lower bound (round 5: continued smooth tent-basis joint LP; polynomial columns priced against LP dual) > live SOTA 1.80222466706 [FS2026] and > round-4 claim 1.802224679.
Layer A (written here): exact certificate checks (parsing, primitivity, irreducibility,
real-rootedness, root brackets, masses, SOTA comparison).
Layer B: rigorous Arb interval proof of F(x) >= target on (0,inf), run with the
vendored FS2026 Arb engine cert/fs_engine.py (NOT written here; disclosed).
Negative controls run in parallel; each must FAIL."""
import sys, json, hashlib, subprocess, time, os, copy
from fractions import Fraction as Fr
from math import gcd
from flint import fmpz_poly
HERE=os.path.dirname(os.path.abspath(__file__)); CD=os.path.join(HERE,'cert')
SOTA=Fr(90111233353,50000000000)
R1=Fr(1802224679,1000000000)  # round-4 claim
def die(m): raise ValueError(m)
def peval(co,x):
    v=0
    for c in co: v=v*x+c
    return v
def check_poly(co):
    if not all(type(c) is int for c in co) or len(co)<2 or co[0]<=0: die('bad coeffs')
    g=0
    for c in co: g=gcd(g,c)
    if g!=1: die('non-primitive %s'%co)
    f=fmpz_poly(co[::-1]); fac=f.factor()[1]
    if not(len(fac)==1 and fac[0][1]==1): die('reducible %s'%co)
    nreal=sum(1 for z,m in f.complex_roots() if z.imag.is_zero())
    if nreal!=len(co)-1: die('not totally real %s'%co)
    for z,m in f.complex_roots():
        if (z.real<0) or not (z.real<8): die('root outside [0,8) %s'%co)
def layerA(base_text,spec):
    t=base_text.split(); p=0
    def nx():
        nonlocal p
        if p>=len(t): die('truncated')
        p+=1; return t[p-1]
    if nx()!='SSSH1': die('marker')
    bt=Fr(nx()); left=Fr(nx()); right=Fr(nx())
    if right!=8: die('right')
    polys=[]
    for _ in range(int(nx())):
        w=Fr(nx()); d=int(nx()); co=[int(nx()) for _ in range(d+1)]
        if w<=0: die('weight<=0')
        check_poly(co); prev=None
        for _ in range(d):
            lo,hi=Fr(nx()),Fr(nx())
            if not(0<=lo<=hi<8 and (prev is None or lo>prev)): die('root order')
            if not((lo==hi and peval(co,lo)==0) or peval(co,lo)*peval(co,hi)<0): die('root bracket')
            prev=hi
        polys.append((w,tuple(co)))
    n=int(nx()); s=Fr(nx()); nodes=[Fr(nx()) for _ in range(n)]; m=[Fr(nx()) for _ in range(n-2)]
    if p!=len(t): die('trailing')
    if not all(b>a for a,b in zip(nodes,nodes[1:])) or nodes[0]<=left: die('nodes')
    if min(m)<0 or sum(m)!=s or s<=0: die('mass')
    T=Fr(spec['target'])
    if not T>SOTA: die('target %s does not beat SOTA %s'%(T,SOTA))
    seen={co for w,co in polys}
    for q in spec['added']:
        co=list(q['coefficients']); w=Fr(q['weight'])
        if w<=0: die('extra weight<=0')
        check_poly(co)
        if tuple(co) in seen: die('repeat')
        seen.add(tuple(co))
    B=2*s+sum(w*(len(co)-1) for w,co in polys)+sum(Fr(q['weight'])*(len(q['coefficients'])-1) for q in spec['added'])
    if not B<8: die('tail exponent')
    return T,len(polys),len(spec['added']),n
def write(tag,base_text,spec):
    d=os.path.join(HERE,'nc'); os.makedirs(d,exist_ok=True)
    b=os.path.join(d,tag+'.cert'); j=os.path.join(d,tag+'.json')
    open(b,'w').write(base_text); json.dump(spec,open(j,'w')); return b,j
def engine(b,j):
    return subprocess.Popen([sys.executable,'-B',os.path.join(CD,'run_engine.py'),b,j],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
NC1T=open(os.path.join(CD,'nc1_target.txt')).read().strip()
def main():
    t0=time.time()
    base=open(os.path.join(CD,'final.cert')).read(); spec=json.load(open(os.path.join(CD,'final.json')))
    print('sha256 final.cert',hashlib.sha256(base.encode()).hexdigest())
    print('sha256 final.json',hashlib.sha256(open(os.path.join(CD,'final.json'),'rb').read()).hexdigest())
    T,np_,ne,n=layerA(base,spec)
    print('target - round4 claim =',float(T-R1)); assert T>R1, 'does not beat round 4'
    print(f'LAYER A PASS: {np_} base polys, {ne} extra polys, {n} nodes; target {T} = {float(T):.12f} > SOTA {SOTA} by {float(T-SOTA):.3e}')
    # negative controls
    ctrls={}
    s1=copy.deepcopy(spec); s1['target']=NC1T; ctrls['NC1 target raised to '+NC1T+' (interval)']=('I',base,s1)
    r3s=json.load(open(os.path.join(CD,'r4_final.json'))); r3s['target']=spec['target']; ctrls['NC2 round-4 certificate at the NEW target (interval)']=('I',open(os.path.join(CD,'r4_final.cert')).read(),r3s)
    s3=copy.deepcopy(spec); s3['added'][1]['weight']='-'+s3['added'][1]['weight']; ctrls['NC3 negative weight']=('A',base,s3)
    s4=copy.deepcopy(spec); s4['added'][1]['coefficients']=[2,-12,16,-2]; ctrls['NC4 non-primitive extra']=('A',base,s4)
    s5=copy.deepcopy(spec); s5['target']='90111233353/50000000000'; ctrls['NC5 sub/equal-SOTA target']=('A',base,s5)
    lines=base.split('\n'); lines[6]='3/2 5/2'; ctrls['NC6 corrupted root bracket']=('A','\n'.join(lines),spec)
    lines=base.split('\n'); lines[-2]='1/1000'; ctrls['NC7 tampered hat mass']=('A','\n'.join(lines),spec)
    s8=copy.deepcopy(spec); s8['added'][2]['coefficients']=[2,-9,10,-2,0][:4]; s8['added'][2]['coefficients']=[1,-5,6]; ctrls['NC8 reducible extra (x-2)(x-3)']=('A',base,s8)
    procs={'MAIN':engine(os.path.join(CD,'final.cert'),os.path.join(CD,'final.json'))}
    results={}
    for k,(kind,b,sp) in ctrls.items():
        try:
            layerA(b,sp)
            if kind=='A': results[k]='LAYER A ACCEPTED (unexpected)'
            else:
                bp,jp=write(k.split()[0],b,sp); procs[k]=engine(bp,jp)
        except Exception as e: results[k]='REJECTED: '+str(e)[:90]
    for k,pr in procs.items():
        try: out,_=pr.communicate(timeout=110-(time.time()-t0))
        except subprocess.TimeoutExpired:
            pr.kill(); out='TIMEOUT'
        last=[l for l in out.strip().split('\n') if l][-1]
        if k=='MAIN':
            print('\n'.join(out.strip().split('\n')[-4:]))
            main_ok=(pr.returncode==0 and last.startswith('PASS'))
        else:
            results[k]=('ACCEPTED (unexpected): ' if pr.returncode==0 else 'REJECTED: ')+last[-110:]
    ok=main_ok
    for k in ctrls:
        r=results[k]; good=r.startswith('REJECTED'); ok&=good
        print(('NEG-CONTROL FAILS LOUDLY (good)' if good else 'NEG-CONTROL NOT REJECTED (BAD)'),'|',k,'|',r)
    print(f'total {time.time()-t0:.1f}s')
    print('VERDICT: PASS' if ok else 'VERDICT: FAIL'); sys.exit(0 if ok else 1)
main()
