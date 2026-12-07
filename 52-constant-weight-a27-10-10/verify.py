#!/usr/bin/env python3
"""Standalone verifier (no shared code with search). Usage: verify_win.py cert.txt d n w live_LB
cert: one codeword per line as 0/1 string of length n."""
import sys, os, hashlib, time
import numpy as np
ROOT = os.path.dirname(os.path.abspath(__file__))
def check_sha256sums():
    sf = os.path.join(ROOT, "SHA256SUMS")
    assert os.path.exists(sf), "Missing SHA256SUMS"
    cnt = 0
    for line in open(sf):
        line = line.strip()
        if not line: continue
        h, rel = line.split(None, 1)
        rel = rel.lstrip("*./")
        assert hashlib.sha256(open(os.path.join(ROOT, rel), "rb").read()).hexdigest() == h, f"SHA256 mismatch on {rel}"
        cnt += 1
    print(f"SHA256SUMS OK ({cnt} files)", flush=True)
def check(words, n, d, w, lb):
    if any(len(s)!=n or set(s)-set('01') for s in words): return False,'bad format/length'
    if len(words)<2: return False,'too few words'
    if len(set(words))!=len(words): return False,'duplicate codeword'
    if any(s.count('1')!=w for s in words): return False,'wrong weight'
    A=np.array([[c=='1' for c in s] for s in words],dtype=np.int32)
    # pairwise distance via inner products: dist = 2w - 2<x,y>
    G=A@A.T; D=2*w-2*G
    np.fill_diagonal(D,n+1)
    md=int(D.min()) if len(words)>1 else n+1
    if md<d: return False,f'min distance {md} < {d}'
    # independent pure-python cross-check of all pairs
    ints=[int(x,2) for x in words]
    md2=min(bin(a^b).count('1') for i,a in enumerate(ints) for b in ints[i+1:])
    if md2!=md: return False,f'cross-check mismatch {md2} vs {md}'
    if len(words)<=lb: return False,f'size {len(words)} not > LB {lb}'
    return True,f'OK M={len(words)} > LB={lb}, min dist {md}'
def main():
    t=time.time()
    check_sha256sums()
    if len(sys.argv) >= 6:
        fn,d,n,w,lb=sys.argv[1],*map(int,sys.argv[2:6])
    else:
        fn,d,n,w,lb=os.path.join(ROOT,"cert/A_27_10_10_169.txt"),10,27,10,162
    if len(sys.argv)>6:  # re-derive live LB from saved Brouwer HTML
        import re
        h=open(sys.argv[6],encoding='utf-8',errors='replace').read()
        sec=h[h.index('name="d%d"'%d):]; sec=sec[:sec.find('<h1>',10)]
        hdr=[int(x) for x in re.findall(r'<th>(\d+)</th>',sec.split('</tr>')[0])]
        row=re.search(r'<tr>\s*<th>%d</th>(.*?)</tr>'%n,sec,re.S).group(1)
        cell=re.findall(r'<td[^>]*>(.*?)</td>',row,re.S)[hdr.index(w)]
        live=int(re.findall(r'\d+',re.sub(r'<[^>]+>','',re.sub(r'<sup>.*?</sup>','',cell)))[0])
        print('LIVE_LB_FROM_HTML',live,'| cell:',cell.strip()); assert live==lb, 'LB mismatch'
    words=[l.strip() for l in open(fn) if l.strip()]
    ok,msg=check(words,n,d,w,lb); print('MAIN:',ok,msg)
    # negative controls
    import random; random.seed(0)
    neg=[]
    W=list(words)
    # 1 bitflip pair-swap preserving weight that makes a close pair: copy word0 into word1 with one swap
    x=list(W[0]); i=x.index('1'); j=x.index('0'); x[i],x[j]='0','1'; W1=W[:]; W1[1]=''.join(x)
    neg.append(('close pair (dist 2)',W1))
    x=list(W[0]); j=x.index('0'); x[j]='1'; W2=W[:]; W2[0]=''.join(x); neg.append(('wrong weight',W2))
    neg.append(('duplicate codeword',W+[W[0]]))
    neg.append(('sub-SOTA tie (M=LB)',W[:lb]))
    neg.append(('truncated length',[s[:-1] for s in W]))
    x=list(W[3]); x[x.index('1')]='0'; W6=W[:]; W6[3]=''.join(x); neg.append(('single bitflip weight w-1',W6))
    allrej=True
    for name,ws in neg:
        r,m=check(ws,n,d,w,lb); print(f'NEG {name}: rejected={not r} ({m})'); allrej&= (not r)
    print('NEG_ALL_REJECTED:',allrej); print(f'time {time.time()-t:.2f}s')
    print('VERDICT:', 'PASS' if ok and allrej else 'FAIL')
    assert ok and allrej, 'Verification failed!'
main()
