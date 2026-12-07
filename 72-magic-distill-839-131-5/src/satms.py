# Exact SAT proof (CaDiCaL 1.5.3 via pysat): no Z-logical of weight <= W, i.e. no x with 1<=|x|<=W, G0 x = 0, G1 x != 0.
# Cube-and-conquer over "class multisets": class(j) = bits of rows 0..t-1 of G0 at column j.  If G0 x = 0 then the
# multiset of classes of supp(x) XORs to 0.  For every multiset M (size m<=W) of classes with XOR 0, one SAT instance:
# m slots, slot s picks exactly one column of class M[s] (one-hot selectors), slots of equal class pick strictly
# increasing columns (so supports are sets of size m, each enumerated once), sum of chosen G0 columns = 0, and
# sum of chosen G1 columns != 0.  Every x with |x|<=W, G0x=0 is a model of exactly one instance -> all UNSAT => d_Z > W.
import json, sys, itertools, time
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
cert, W, t = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
part, nparts = int(sys.argv[4]), int(sys.argv[5])
c = json.load(open(cert)); G0, G1 = c['G0'], c['G1']; n = c['n']
t0 = time.time()
# class functionals: t vectors in rowspace(G0) (random combinations, seed fixed), chosen to balance class sizes
import random
rng = random.Random(int(sys.argv[6]) if len(sys.argv) > 6 else 1)
best = None
for trial in range(300):
    combs = [[rng.randint(0, 1) for _ in G0] for _ in range(t)]
    fun = [[sum(cb[i] * G0[i][j] for i in range(len(G0))) % 2 for j in range(n)] for cb in combs]
    cl_ = [sum(fun[r][j] << r for r in range(t)) for j in range(n)]
    cnt = [cl_.count(a) for a in range(1 << t)]
    sc = sum(x ** 3 for x in cnt)
    if best is None or sc < best[0]: best = (sc, cl_, combs)
cls = best[1]
C = 1 << t
members = [[j for j in range(n) if cls[j] == a] for a in range(C)]
rows = G0 + G1; nr0 = len(G0)
colbits = [sum(rows[r][j] << r for r in range(len(rows))) for j in range(n)]
ms_all = []
for m in range(1, W + 1):
    for ms in itertools.combinations_with_replacement(range(C), m):
        x = 0
        for a in ms: x ^= a
        if x == 0 and all(len(members[a]) >= ms.count(a) for a in set(ms)): ms_all.append(ms)
mine = ms_all[part::nparts]
if len(sys.argv) > 7:  # SAT control: only the class multiset of the given support (e.g. the weight-d witness), W=|support|
    wit = list(map(int, sys.argv[7].split(',')))
    target = tuple(sorted(cls[j] for j in wit)); mine = [ms for ms in ms_all if ms == target]
    print('CONTROL support', wit, 'classes', target, 'instances', len(mine), flush=True)
print(f'cert {cert} n={n} W={W} t={t} classsizes min/max={min(map(len,members))}/{max(map(len,members))} multisets_total={len(ms_all)} part={part}/{nparts} here={len(mine)}', flush=True)
nsat = 0; ncl = 0
for ms in mine:
    nv = 0; cl = []
    def new():
        global nv; nv += 1; return nv
    sel = []
    for s, a in enumerate(ms):
        v = [new() for _ in members[a]]; sel.append(v)
    for v in sel:
        e = CardEnc.equals(lits=v, bound=1, top_id=nv, encoding=EncType.seqcounter); nv = max(nv, e.nv); cl += e.clauses
    for s in range(1, len(ms)):
        if ms[s] == ms[s - 1]:
            L = len(members[ms[s]])
            for i in range(L):
                for k2 in range(i + 1):
                    cl.append([-sel[s - 1][i], -sel[s][k2]])
    qs = []
    for r in range(len(rows)):
        lits = []; const = 0
        for s, a in enumerate(ms):
            ones = [sel[s][i] for i, j in enumerate(members[a]) if (colbits[j] >> r) & 1]
            if len(ones) == 0: continue
            if len(ones) == len(members[a]): const ^= 1; continue
            b = new(); cl += [[-o, b] for o in ones]; cl.append([-b] + ones); lits.append(b)
        if r < nr0:
            # XOR(lits) == const
            if not lits:
                if const: cl.append([])  # chosen columns can never cancel this row -> instance trivially UNSAT
                continue
            target = const
        else:
            if not lits:
                if const: qs.append(None)  # always nonzero -> satisfied
                continue
            q = new(); lits = lits + [q]; target = const  # XOR(lits)+q == const  => q = const ^ XOR(lits)
        for bits in itertools.product([0, 1], repeat=len(lits)):
            if sum(bits) % 2 != target:
                cl.append([(-l if bb else l) for l, bb in zip(lits, bits)])
        if r >= nr0: qs.append(q)
    if None not in qs: cl.append(qs)
    else: pass
    ncl += len(cl)
    if [] in cl: continue
    with Cadical153(bootstrap_with=cl) as S:
        if S.solve():
            mdl = set(l for l in S.get_model() if l > 0)
            sup = sorted(members[a][i] for s, a in enumerate(ms) for i, v in enumerate(sel[s]) if v in mdl)
            print('SAT multiset', ms, 'support', sup, flush=True); nsat += 1
print(f'RESULT part {part}/{nparts}: {len(mine)} instances, {nsat} SAT, {len(mine)-nsat} UNSAT, clauses {ncl}, time {time.time()-t0:.1f}s', flush=True)
