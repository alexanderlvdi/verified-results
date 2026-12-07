#!/usr/bin/env python3
"""Runs verify_win.py on the main certificate and >=7 adversarial negative controls (each must FAIL).
Usage: python3 run_all_checks.py CERT.json [SOTA num/den]"""
import sys, json, subprocess, os, time, tempfile, copy
from concurrent.futures import ThreadPoolExecutor
here = os.path.dirname(os.path.abspath(__file__))
cert = sys.argv[1]; sota = sys.argv[2] if len(sys.argv) > 2 else "999329/4000000"
base = json.load(open(cert))
tmp = tempfile.mkdtemp(prefix="negctl_", dir=here)
from fractions import Fraction
def mk(name, fn):
    d = copy.deepcopy(base); fn(d); p = os.path.join(tmp, name + ".json"); json.dump(d, open(p, "w")); return p
def raise_target(d):
    t = Fraction(d['target_num'], d['target_den']) + Fraction(1, 10**6)
    d['target_num'], d['target_den'] = t.numerator, t.denominator
def w5(d): d['polys'][4]['weight_num'] = d['polys'][4]['weight_num'] * 3 // 2
def q5c(d): d['polys'][4]['coeffs_asc'][3] += 1
def ak(d): d['a_nums'][10] += d['denom'] // 10**4
def a0big(d): d['a_nums'][0] = d['denom']
def nonprim(d): d['polys'][3]['coeffs_asc'] = [2 * x for x in d['polys'][3]['coeffs_asc']]
def at_sota(d):
    n, m = sota.split('/'); d['target_num'], d['target_den'] = int(n), int(m)
def drop_q2(d): del d['polys'][1]
controls = [("target_plus_1e-6", raise_target), ("w5_times_1.5", w5), ("Q5_coeff_changed", q5c),
            ("a10_plus_1e-4", ak), ("a0_budget_ge_1", a0big), ("Q4_nonprimitive", nonprim),
            ("target_equals_SOTA", at_sota), ("Q2_dropped", drop_q2)]
jobs = [("MAIN", cert)] + [(n, mk(n, f)) for n, f in controls]
env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
def run(j):
    t0 = time.time()
    r = subprocess.run([sys.executable, os.path.join(here, "verify_win.py"), j[1], sota], capture_output=True, text=True, env=env)
    return j[0], r.returncode, r.stdout.strip().splitlines(), time.time() - t0
T = time.time()
with ThreadPoolExecutor(3) as ex: res = list(ex.map(run, jobs))
ok = True
for name, rc, out, dt in res:
    if name == "MAIN":
        print("=== MAIN certificate (%.1fs) exit=%d" % (dt, rc)); print("\n".join(out))
        ok &= (rc == 0)
    else:
        last = [l for l in out if l.startswith("FAIL") or l.startswith("PASS")]
        print("--- control %-20s exit=%d %s (%.1fs) -> %s" % (name, rc, last[-1] if last else out[-1:], dt, "REJECTED" if rc != 0 else "!!! ACCEPTED (BAD)"))
        ok &= (rc != 0)
print("controls rejected: %d/%d" % (sum(1 for n, rc, _, _ in res if n != "MAIN" and rc != 0), len(controls)))
print("TOTAL TIME %.1fs" % (time.time() - T))
print("ALL CHECKS PASS" if ok else "CHECKS FAILED")
sys.exit(0 if ok else 1)
