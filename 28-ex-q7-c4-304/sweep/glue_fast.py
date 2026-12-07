# Sound, fast SAT solver for the (132, 130) Q7 case via two count-43 directions.
import collections
import pickle
from pysat.solvers import Cadical153
from pysat.card import CardEnc, EncType
from pysat.formula import IDPool

halves, auts = pickle.load(open('halves.pkl', 'rb'))
L_raw = [list(map(int, l.split())) for l in open('m132.txt')]
G = [[tuple(sorted((a[2 * k], a[2 * k + 1]))) for k in range(len(a) // 2)] for a in L_raw]

F = []
for p, t in auts:
    F.append([sum(((x >> k) & 1) << p[k] for k in range(5)) ^ t for x in range(32)])
Finv = [[0] * 32 for _ in F]
for a, f in enumerate(F):
    for x in range(32):
        Finv[a][f[x]] = x

def comp(x, j):
    return (x & ((1 << j) - 1)) | ((x >> (j + 1)) << j)

def expand(y, j, b):
    return (y & ((1 << j) - 1)) | (b << j) | ((y >> j) << (j + 1))

def dcount(g, d):
    return sum(1 for u, v in g if (u ^ v) == (1 << d))

# Q7 4-cycles
C4 = []
for v in range(128):
    for d1 in range(7):
        for d2 in range(d1 + 1, 7):
            if (v >> d1 & 1) or (v >> d2 & 1):
                continue
            a, b_, c, e = v, v | (1 << d1), v | (1 << d1) | (1 << d2), v | (1 << d2)
            C4.append(tuple(tuple(sorted(x)) for x in ((a, b_), (b_, c), (c, e), (e, a))))

# Precompute per-(j, b) free edge structures and relevant C4s
_JB_CACHE = {}
for _j in range(6):
    for _b in (0, 1):
        _bp = 1 - _b
        _free = []
        for _u in range(128):
            for _k in range(7):
                if _u >> _k & 1:
                    continue
                _v = _u | (1 << _k)
                inQ = ((_u >> 6 & 1) == 1 and (_u >> _j & 1) == _bp and
                       (_v >> 6 & 1) == 1 and (_v >> _j & 1) == _bp)
                d6 = (_k == 6 and (_u >> _j & 1) == _bp)
                dj = (_k == _j and (_u >> 6 & 1) == 1)
                if inQ or d6 or dj:
                    _free.append((_u, _v))
        assert len(_free) == 144
        _vid = {e: i + 1 for i, e in enumerate(_free)}
        _d6v = [_vid[e] for e in _free if (e[0] ^ e[1]) == 64]
        _djv = [_vid[e] for e in _free if (e[0] ^ e[1]) == (1 << _j)]
        _qv = [_vid[e] for e in _free if (e[0] ^ e[1]) not in (64, 1 << _j)]
        _dir_v = {k: [_vid[e] for e in _free if (e[0] ^ e[1]) == (1 << k)]
                  for k in range(6) if k != _j}
        _rel_c4 = [cyc for cyc in C4 if any(e in _vid for e in cyc)]
        _JB_CACHE[(_j, _b)] = (_free, _vid, _d6v, _djv, _qv, _dir_v, _rel_c4)

def build_instances():
    reps = pickle.load(open('reps.pkl', 'rb'))
    R = [(g, j, b) for g in range(len(reps)) for (j, b) in reps[g]]
    byc = collections.defaultdict(list)
    for k in R:
        byc[halves[k][0]].append(k)
    insts = []
    for c, ks in byc.items():
        for A in ks:
            aT = halves[A][1][0]
            for B in ks:
                if B < A:
                    continue
                for aU in halves[B][1]:
                    insts.append(A + B + (aT, aU))
    return insts

def solve(inst, target=305, min_ck=43):
    gi, j, b, ui, d, s, aT, aU = inst
    T = G[gi]
    U = G[ui]
    def phi(u):
        y = Finv[aT][F[aU][comp(u, d)]]
        return expand(y, j, b) | ((((u >> d) & 1) ^ s) << 6)
    Ue = [tuple(sorted((phi(u), phi(v)))) for u, v in U]
    fixed = set(T) | set(Ue)
    qT = {e for e in T if (e[0] >> j & 1) == b and (e[1] >> j & 1) == b}
    qU = {e for e in Ue if (e[1] >> 6 & 1) == 0}
    assert qT == qU, inst
    u6 = dcount(U, d)
    tj = dcount(T, j)
    return core(fixed, j, b, 43 - u6, 43 - tj, target, min_ck)

def core(fixed, j, b, n6, nj, target=305, min_ck=43):
    if n6 < 0 or nj < 0:
        return 'PRUNE_neg'
    need = target - len(fixed) - n6 - nj
    if need > 56:
        return 'PRUNE_size'
    free, vid, d6v, djv, qv, dir_v, rel_c4 = _JB_CACHE[(j, b)]
    dir_needs = {}
    for k, lits in dir_v.items():
        have = sum(1 for e in fixed if (e[0] ^ e[1]) == (1 << k))
        r = min_ck - have
        if r > len(lits):
            return 'PRUNE_dir'
        if r > 0:
            dir_needs[k] = (lits, r)
    pool = IDPool(start_from=145)
    S = Cadical153()
    for cyc in rel_c4:
        if any(e not in fixed and e not in vid for e in cyc):
            continue
        lits = [-vid[e] for e in cyc if e in vid]
        if not lits:
            S.delete()
            raise Exception('fixed C4')
        S.add_clause(lits)
    def card(lits, k, kind):
        if kind == 'eq':
            cnf = CardEnc.equals(lits, bound=k, vpool=pool, encoding=EncType.totalizer)
        elif kind == 'ge':
            cnf = CardEnc.atleast(lits, bound=k, vpool=pool, encoding=EncType.totalizer)
        else:
            cnf = CardEnc.atmost(lits, bound=k, vpool=pool, encoding=EncType.totalizer)
        for cl in cnf.clauses:
            S.add_clause(cl)
    card(d6v, n6, 'eq')
    card(djv, nj, 'eq')
    if need > 0:
        card(qv, need, 'ge')
    card(qv, 56, 'le')
    for lits, r in dir_needs.values():
        card(lits, r, 'ge')
    sat = S.solve()
    m = S.get_model() if sat else None
    S.delete()
    if sat:
        sol = sorted(fixed | {e for e in free if m[vid[e] - 1] > 0})
        return ('SAT', sol)
    return 'UNSAT'
