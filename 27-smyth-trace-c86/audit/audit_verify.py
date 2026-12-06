#!/usr/bin/env python3
"""Independent audit verifier (no code shared with the solver).
Layer A: exact rational checks (parse, masses, slope jumps, Sturm real-rootedness, roots in (a,8),
irreducibility, primitivity, target > SOTA).
Layer B: audit_panel (C, binary128) certifies F(x) > target on (0,inf).
Usage: audit_verify.py [main|nc]"""
import sys, os, subprocess, time, copy
from fractions import Fraction as Fr
from decimal import Decimal, getcontext, ROUND_CEILING
from math import gcd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parse import parse
import flint

getcontext().prec = 45
HERE = os.path.dirname(os.path.abspath(__file__))
SOTA = Fr(90111233353, 50000000000)
T0 = time.time()
def log(*a):
    print(f"[{time.time()-T0:6.1f}s]", *a, flush=True)

def dec(x):
    return str(Decimal(x.numerator) / Decimal(x.denominator))
def dec_up(x):
    getcontext().rounding = ROUND_CEILING
    s = str(Decimal(x.numerator) / Decimal(x.denominator)); getcontext().rounding = 'ROUND_HALF_EVEN'; return s
def hexdy(x):  # exact dyadic -> hex float literal
    n, d = x.numerator, x.denominator
    k = d.bit_length() - 1; assert d == 1 << k
    return ("-" if n < 0 else "") + f"0x{abs(n):x}p-{k}"

# ---------- polynomial utilities (descending coeff lists of Fractions/ints) ----------
def pev(co, x):
    v = 0
    for c in co: v = v * x + c
    return v
def pderiv(co):
    d = len(co) - 1
    return [c * (d - i) for i, c in enumerate(co[:-1])]
def prem(a, b):
    a = [Fr(c) for c in a]; b = [Fr(c) for c in b]
    while len(a) >= len(b) and any(a):
        f = a[0] / b[0]
        for i in range(len(b)): a[i] -= f * b[i]
        a.pop(0)
    while a and a[0] == 0: a.pop(0)
    return a
def sturm(co):
    s = [[Fr(c) for c in co], [Fr(c) for c in pderiv(co)]]
    while True:
        r = prem(s[-2], s[-1])
        if not r: break
        s.append([-c for c in r])
    return s
def sgn_changes(seq, x):
    vals = [pev(p, x) for p in seq]; vals = [v for v in vals if v != 0]
    return sum(1 for i in range(len(vals) - 1) if (vals[i] > 0) != (vals[i + 1] > 0))
def count_roots(seq, a, b):  # roots in (a,b], a,b not roots assumed
    return sgn_changes(seq, a) - sgn_changes(seq, b)

def isolate(co, a, b, width_bits=88):
    """all real roots of squarefree co in (a,b) -> dyadic brackets [l,h] with sign change, h-l<=2^-width_bits"""
    S = sturm(co); out = []
    stack = [(Fr(a), Fr(b))]
    while stack:
        l, h = stack.pop(); n = count_roots(S, l, h)
        if n == 0: continue
        if n == 1 and pev(co, l) != 0 and pev(co, h) != 0:
            # refine by sign bisection on dyadic points
            sl = pev(co, l) > 0
            while h - l > Fr(1, 1 << width_bits):
                m = (l + h) / 2
                v = pev(co, m)
                if v == 0: l, h = m, m; break
                if (v > 0) == sl: l = m
                else: h = m
            out.append((l, h)); continue
        m = (l + h) / 2; stack += [(l, m), (m, h)]
    return sorted(out)

def layerA(D, tag):
    """exact checks; returns (ok, msgs, polys_for_C)"""
    msgs = []
    E, M, s = D['nodes'], D['masses'], D['s']
    N = len(E)
    if N != D['N'] or len(M) != N - 2: return False, ["node/mass count"], None
    if any(E[i + 1] <= E[i] for i in range(N - 1)): return False, ["nodes not strictly increasing"], None
    if any(m < 0 for m in M): return False, ["negative hat mass"], None
    if sum(M) != s or s <= 0: return False, [f"declared mass s != sum of hat masses"], None
    a, b = Fr(1, 100), Fr(8)
    if not (E[0] > a and E[-1] < b): return False, ["support not inside (a,b)"], None
    # slope jumps of g (density = sum m_j * unit hat_j)
    C = [Fr(0)] * N
    for j in range(1, N - 1):
        l, c, r = E[j - 1], E[j], E[j + 1]; ht = 2 * M[j - 1] / (r - l)
        C[j - 1] += ht / (c - l); C[j] -= ht / (c - l) + ht / (r - c); C[j + 1] += ht / (r - c)
    if sum(C) != 0 or sum(c * e for c, e in zip(C, E)) != 0 or sum(c * e * e for c, e in zip(C, E)) != 2 * s:
        return False, ["slope-jump moment identities fail"], None
    msgs.append(f"{N} nodes, {N-2} hat masses >= 0, sum = declared s = {float(s):.12f}; slope-jump moments exact (sum C=0, sum Ce=0, sum Ce^2=2s)")
    allp = [(w, co, 'base') for (w, co, br) in D['polys']] + [(w, co, 'extra') for (w, co) in D['extras']]
    # base-cert brackets: exact sign change check (format sanity, independent of solver)
    for (w, co, br) in D['polys']:
        for (l, h) in br:
            if l > h: return False, ["bracket order"], None
            if l == h:
                if pev(co, l) != 0: return False, ["singleton bracket not a root"], None
            elif not (pev(co, l) * pev(co, h) < 0): return False, [f"cert root bracket without sign change {co}"], None
    seen = set(); out = []
    hasx = False
    for (w, co, kind) in allp:
        if not (w > 0): return False, [f"nonpositive weight {co}"], None
        if co[0] <= 0 and not (len(co) == 2 and co == [1, 0]): pass
        g = 0
        for c in co: g = gcd(g, abs(c))
        if g != 1: return False, [f"non-primitive {co}"], None
        if tuple(co) in seen: return False, [f"duplicate polynomial {co}"], None
        seen.add(tuple(co))
        fac = flint.fmpz_poly(list(reversed(co))).factor()
        if not (len(fac[1]) == 1 and fac[1][0][1] == 1): return False, [f"reducible {co}"], None
        d = len(co) - 1
        if co == [1, 0]:
            hasx = True; out.append((w, co, [])); continue
        S = sturm(co)
        nreal = count_roots(S, Fr(-10**6), Fr(10**6))  # Cauchy bound: coefficients small
        cb = 1 + max(abs(Fr(c, co[0])) for c in co[1:])
        assert cb < 10**6
        if nreal != d: return False, [f"not totally real: {co} has {nreal}/{d} real roots"], None
        if pev(co, a) == 0 or pev(co, b) == 0 or count_roots(S, a, b) != d:
            return False, [f"roots not all in (1/100, 8): {co}"], None
        br = isolate(co, Fr(0), b)
        if len(br) != d: return False, ["isolation failed"], None
        out.append((w, co, br))
    if not hasx: return False, ["polynomial x missing"], None
    B = 2 * s + sum(w * (len(co) - 1) for (w, co, _) in out)
    if not B < 8: return False, [f"tail exponent B={float(B)} >= 8"], None
    msgs.append(f"{len(out)} auxiliary polynomials: all weights > 0, primitive, irreducible (flint factor), totally real (Sturm), "
                f"all roots in (1/100,8) except x; B = 2s + sum c deg = {float(B):.9f} < 8")
    if not D['target'] > SOTA: return False, [f"target {D['target']} does not beat SOTA {SOTA}"], None
    msgs.append(f"target {D['target']} = {float(D['target']):.12f} > SOTA {SOTA} by {float(D['target']-SOTA):.3e} (exact)")
    return True, msgs, (C, out)

def write_input(D, C, polys, path):
    E = D['nodes']
    with open(path, 'w') as f:
        f.write(f"{len(E)}\n")
        for e, c in zip(E, C): f.write(f"{dec(e)} {dec(c)}\n")
        f.write(f"{len(polys)}\n")
        for (w, co, br) in polys:
            f.write(f"{dec(w)} {len(co)-1} {' '.join(map(str, co))} {len(br)} " + " ".join(f"{hexdy(l)} {hexdy(h)}" for l, h in br) + "\n")
        f.write(f"{dec(Fr(1,100))} 8 {dec_up(D['target'])} {dec(D['s'])}\n")

def build():
    src = os.path.join(HERE, 'audit_panel.c'); exe = os.path.join(HERE, 'audit_panel')
    if not os.path.exists(exe) or os.path.getmtime(exe) < os.path.getmtime(src):
        subprocess.run(['gcc', '-O2', '-fopenmp', src, '-lm', '-o', exe], check=True)
    return exe

def run_case(D, tag, mode='full', pts=None):
    ok, msgs, data = layerA(D, tag)
    for m in msgs: log(f"  [{tag}] A: {m}")
    if not ok:
        return False, f"Layer A rejected: {msgs[-1]}"
    C, polys = data
    inp = os.path.join(HERE, f'in_{tag}.txt'); write_input(D, C, polys, inp)
    exe = build()
    args = [exe, inp] + (['1', pts] if mode == 'points' else [])
    import hashlib
    key = hashlib.sha256(open(inp).read().split('\n' + str(len(polys)) + '\n')[0].encode()).hexdigest()[:16]
    env = dict(os.environ, OMP_NUM_THREADS='4', ECACHE=os.path.join(HERE, f'ecache_{key}.txt'))
    r = subprocess.run(['nice', '-n', '10', 'timeout', '170'] + args, capture_output=True, text=True, env=env, cwd=HERE)
    for line in r.stdout.strip().splitlines(): log(f"  [{tag}] B: {line}")
    if r.stderr.strip(): log(f"  [{tag}] B stderr: {r.stderr.strip()[:500]}")
    return r.returncode == 0, (r.stdout.strip().splitlines() or ['(no output)'])[-1]

def load():
    R = os.path.join(HERE, '..', 'cert')
    return parse(os.path.join(R, 'base_new.cert'), os.path.join(R, 'certificate.json'))

def points_file(extra_centers, path):
    L = open(os.path.join(HERE, 'audit_lowpoints_main.txt')).read().split('\n')[1:]
    pts = sorted((float(l.split()[1]), l.split()[0]) for l in L if l.strip())
    zs = [z for _, z in pts[:200]]
    for c, r in extra_centers:
        zs += [repr(c + r * (k - 20) / 20) for k in range(41)]
    open(path, 'w').write(f"{len(zs)}\n" + "\n".join(zs) + "\n")
    return path

def run_ncs(D):
    results = []
    def nc(name, Dm, centers=(), expect_layer='B'):
        t = time.time(); log(f"=== {name}")
        okA, msgs, _ = layerA(Dm, name)
        if not okA:
            log(f"  [{name}] Layer A REJECTED: {msgs[-1]}")
            results.append((name, 'REJECTED', f'Layer A: {msgs[-1]}', time.time() - t)); return
        pts = points_file(list(centers) + [(1.3216484375, 2e-4), (0.1313211, 2e-4)], os.path.join(HERE, f'pts_{name}.txt'))
        ok, last = run_case(Dm, name, mode='points', pts=pts)
        if ok:
            log(f"  [{name}] point check found no counterexample -> running full panel certification")
            ok, last = run_case(Dm, name, mode='full')
        verdict = 'PASSED (BAD: verifier accepted corrupted input)' if ok else 'REJECTED'
        log(f"  [{name}] {verdict}: {last}")
        results.append((name, verdict, last, time.time() - t))
    # NC1: target raised just above the true minimum of F (min F - target = 7.43e-11 found in main run)
    Dm = copy.deepcopy(D); Dm['target'] = D['target'] + Fr(75, 10**12); nc('NC1_target_plus_7.5e-11', Dm)
    # NC2: base weights reverted to the unmodified K2026 record (extras kept)
    K = parse(os.path.join(HERE, '..', 'cert', 'k2026_record.cert'), os.path.join(HERE, '..', 'cert', 'certificate.json'))
    Dm = copy.deepcopy(D); Dm['polys'] = K['polys']; nc('NC2_base_weights_reverted', Dm)
    # NC3: one hat mass halved (s updated so exact layer still passes) at node nearest x=1.32165
    Dm = copy.deepcopy(D); E = Dm['nodes']; j = min(range(1, len(E) - 1), key=lambda i: abs(float(E[i]) - 1.3216484375))
    old = Dm['masses'][j - 1]; Dm['masses'][j - 1] = old / 2; Dm['s'] = D['s'] - old / 2
    nc('NC3_one_hat_mass_halved', Dm, centers=[(float(E[j]), 2e-3)])
    # NC4: off-by-one: hat masses shifted by one index (s unchanged)
    Dm = copy.deepcopy(D); Dm['masses'] = D['masses'][1:] + D['masses'][:1]; nc('NC4_masses_off_by_one', Dm)
    # NC5: single extra weight perturbed: FS2026 polynomial weight set to 0+ (1e-30)
    Dm = copy.deepcopy(D); Dm['extras'] = [(Fr(1, 10**30) if co[0] == 5 else w, co) for (w, co) in D['extras']]; nc('NC5_FS_poly_weight_to_1e-30', Dm)
    # NC6: extra polynomial with non-real roots
    Dm = copy.deepcopy(D); Dm['extras'] = D['extras'][:-1] + [(D['extras'][-1][0], [1, -1, 1])]; nc('NC6_non_totally_real_extra', Dm)
    # NC7: negative weight
    Dm = copy.deepcopy(D); Dm['extras'] = [(-D['extras'][0][0], D['extras'][0][1])] + D['extras'][1:]; nc('NC7_negative_weight', Dm)
    # NC8: target equal to SOTA
    Dm = copy.deepcopy(D); Dm['target'] = SOTA; nc('NC8_target_equals_SOTA', Dm)
    log("NEGATIVE CONTROL SUMMARY")
    for r in results: log(f"  {r[0]:32s} {r[1]:10s} ({r[3]:.1f}s) {r[2]}")
    bad = [r for r in results if not r[1].startswith('REJECTED')]
    log("ALL NEGATIVE CONTROLS REJECTED" if not bad else f"NEGATIVE CONTROL FAILURE: {bad}")

if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'main'
    D = load()
    if mode == 'main':
        ok, last = run_case(D, 'claim')
        log("MAIN RESULT:", "PASS" if ok else "FAIL", "|", last)
        if os.path.exists(os.path.join(HERE, 'audit_lowpoints.txt')):
            os.replace(os.path.join(HERE, 'audit_lowpoints.txt'), os.path.join(HERE, 'audit_lowpoints_main.txt'))
        sys.exit(0 if ok else 1)
    if mode == 'nc':
        run_ncs(D)
