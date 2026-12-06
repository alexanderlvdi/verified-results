#!/usr/bin/env python3
"""verify_dual.py CERTFILE [tamper] : independent exact check (Python ints, from the definition of a hit; no solver code)
of dual certificates dumped by search_lpbug CERTDUMP=n.  A certificate = partial assignment (speeds w_i or -1), a list of
excluded (runner, speed) pairs, and integer weights on taus.  Checked:
  (1) the weighted taus are exactly the taus in 1..351 not hit by an assigned runner and not vacuous
      (vacuous = hit by some runner under all 19 lifts);   (2) all weights > 0;
  (3) sum_i max_{allowed speed w of unassigned runner i} weight(taus hit by w)  <  total weight.
(3) proves: no completion using only allowed speeds covers all weighted taus.  'tamper': halves the largest weights -> must fail."""
import sys
K,P,L=18,37,19; M=P*L; NT=M//2
hit=lambda w,tau: (K+1)*min(w*tau%M, M-w*tau%M) < M
H={(i,a): frozenset(t for t in range(1,NT+1) if hit(i+a*P,t)) for i in range(1,K+1) for a in range(L)}
vac=set(t for t in range(1,NT+1) if any(all(t in H[i,a] for a in range(L)) for i in range(1,K+1)))
ok=bad=0
for line in open(sys.argv[1]):
    if not line.startswith("CERT"): continue
    f=line.split(); ia,ifb,iw=f.index("asg"),f.index("forb"),f.index("wts")
    asg=list(map(int,f[ia+1:ifb])); forb=set(tuple(map(int,x.split(":"))) for x in f[ifb+1:iw]); wt=dict(tuple(map(int,x.split(":"))) for x in f[iw+1:])
    assert len(asg)==K
    if len(sys.argv)>2:
        top=sorted(wt,key=lambda t:-wt[t])[:len(wt)//3]
        for t in top: wt[t]=max(1,wt[t]//8)
    un=set(range(1,NT+1))-vac
    good=True
    for i in range(1,K+1):
        if asg[i-1]>=0:
            if asg[i-1]%P!=i: good=False
            un-=H[i,(asg[i-1]-i)//P]
    if un!=set(wt) or min(wt.values())<=0: good=False
    cap=0
    for i in range(1,K+1):
        if asg[i-1]<0:
            al=[a for a in range(L) if (i,i+a*P) not in forb]
            cap+=max([sum(wt[t] for t in H[i,a] if t in wt) for a in al],default=0)
    if not cap<sum(wt.values()): good=False
    ok+=good; bad+=(not good)
print("dual certificates checked: %d ; valid: %d ; INVALID: %d -> %s"%(ok+bad,ok,bad,"VERIFY_DUAL PASS" if bad==0 and ok>0 else "VERIFY_DUAL FAIL"))
sys.exit(0 if bad==0 and ok>0 else 1)
