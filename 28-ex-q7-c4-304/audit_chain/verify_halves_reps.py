# Independent check of m132.txt, halves.pkl, reps.pkl, and the 45,388-instance list.
import collections
import itertools
import numpy as np
import pickle

L = [list(map(int, l.split())) for l in open('../sweep/m132.txt')]
assert len(L) == 122
G = [set(tuple(sorted((a[2 * k], a[2 * k + 1]))) for k in range(len(a) // 2)) for a in L]
assert all(len(g) == 132 for g in G)

for idx, g in enumerate(G):
    for u, v in g:
        assert 0 <= u < 64 and 0 <= v < 64 and bin(u ^ v).count('1') == 1
    for v in range(64):
        for d1 in range(6):
            for d2 in range(d1 + 1, 6):
                if (v >> d1 & 1) or (v >> d2 & 1):
                    continue
                cyc = [(v, v | (1 << d1)), (v | (1 << d1), v | (1 << d1) | (1 << d2)),
                       (v | (1 << d2), v | (1 << d1) | (1 << d2)), (v, v | (1 << d2))]
                assert not all(tuple(sorted(e)) in g for e in cyc), f'C4 in m132[{idx}]'

halves, auts = pickle.load(open('../sweep/halves.pkl', 'rb'))
reps = pickle.load(open('../sweep/reps.pkl', 'rb'))
assert len(auts) == 3840
assert len(halves) == 122 * 12
assert sum(len(r) for r in reps) == 1027

F = [[sum(((x >> k) & 1) << p[k] for k in range(5)) ^ t for x in range(32)] for p, t in auts]
def comp(x, j):
    return (x & ((1 << j) - 1)) | ((x >> (j + 1)) << j)
E5 = [(u, u | (1 << d)) for d in range(5) for u in range(32) if not (u >> d & 1)]
E5i = {e: i for i, e in enumerate(E5)}

by_canon = collections.defaultdict(list)
for (gi, j, b), (c, al, sz) in halves.items():
    g = G[gi]
    h = {tuple(sorted((comp(u, j), comp(v, j)))) for u, v in g if (u >> j & 1) == b and (v >> j & 1) == b}
    assert len(h) == sz
    for a in al:
        f = F[a]
        img = sum(1 << E5i[tuple(sorted((f[u], f[v])))] for u, v in h)
        assert img == c
    by_canon[c].append((gi, j, b))
assert len(by_canon) == 180

# Precompute Aut(Q6) edge maps with numpy (fast)
E6 = [(u, u | (1 << d)) for d in range(6) for u in range(64) if not (u >> d & 1)]
E6i = {e: i for i, e in enumerate(E6)}
X = np.arange(64)
PT = []
PS = []
for p in itertools.permutations(range(6)):
    base = sum(((X >> k) & 1) << p[k] for k in range(6))
    for t in range(64):
        f = base ^ t
        PT.append([E6i[tuple(sorted((int(f[u]), int(f[v]))))] for u, v in E6])
        PS.append((p, t))
PT = np.array(PT)

for gi, g in enumerate(G):
    mask = np.zeros(192, bool)
    for e in g:
        mask[E6i[e]] = True
    ok = np.nonzero(mask[PT[:, np.nonzero(mask)[0]]].all(axis=1))[0]
    covered = set()
    for ai in ok:
        p, t = PS[ai]
        for (rj, rb) in reps[gi]:
            covered.add((p[rj], rb ^ ((t >> p[rj]) & 1)))
    assert len(covered) == 12, f'gi={gi} only covered {covered}'

R = [(g, j, b) for g in range(122) for (j, b) in reps[g]]
byc = collections.defaultdict(list)
for k in R:
    byc[halves[k][0]].append(k)
cnt = 0
for c, ks in byc.items():
    for A in ks:
        for B in ks:
            if B < A:
                continue
            cnt += len(halves[B][1])
assert cnt == 45388
print('VERIFIED: 122 m132 C4-free, 1464 halves -> 180 Q5 classes, 1027 orbit reps covering all 12 halves/graph, 45388 instances')
