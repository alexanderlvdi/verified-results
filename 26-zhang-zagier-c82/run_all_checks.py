import json, copy, time, sys
from fractions import Fraction
sys.argv = sys.argv[:1]
import verify_win as V
t0 = time.time()
cert = json.load(open('certificate.json'))
TARGET = Fraction(2518731, 10**7)
SON_ACTUAL = Fraction('0.25187302438384557')
res = V.certify(cert, TARGET)
print('MAIN', json.dumps(res)); assert res['B_lt_target']
print('MAIN also below Son2026b certified value 0.25187302438384557:', Fraction(res['B_ub']) < SON_ACTUAL)
ctrl = []
def run(name, c, target):
    try:
        r = V.certify(c, target)
        out = 'REJECTED (B_ub=%.12f >= %s)' % (r['B_ub'], target) if not r['B_lt_target'] else 'ACCEPTED (BAD)'
    except Exception as e:
        out = 'REJECTED (%s)' % e
    print('CONTROL', name, '->', out, flush=True); ctrl.append(out.startswith('REJECTED'))
c = copy.deepcopy(cert); c['denominators'][0]['coeffs_desc'][0] = 2; run('1 non-monic denominator', c, TARGET)
c = copy.deepcopy(cert)
for n in c['numerators']: n['q_num'] = n['q_num']*11//10 + 1
run('2 numerator exponents x1.1 (deg A >= D)', c, TARGET)
c = copy.deepcopy(cert); c['numerators'].append({'name':'R1copy','coeffs_desc':c['denominators'][0]['coeffs_desc'],'q_num':1}); run('3 numerator sharing factor with R_1', c, TARGET)
c = copy.deepcopy(cert); c['numerators'][0]['q_num'] = 0; run('4 zero exponent', c, TARGET)
c = copy.deepcopy(cert); c['D'] += 112; run('5 wrong D', c, TARGET)
t6 = Fraction(2518728, 10**7); ok6 = Fraction(res['B_ub']) < t6
out = 'ACCEPTED (BAD)' if ok6 else 'REJECTED (certified B_ub=%.12f is not < %s)' % (res['B_ub'], t6)
print('CONTROL 6 sub-true target 0.2518728 (reuses main enclosure) ->', out); ctrl.append(not ok6)
c = copy.deepcopy(cert); c['numerators'] = [n for n in c['numerators'] if not n['name'].startswith('pat_')]
run('7 drop the 2 new (pat_) numerators, target 0.2518729', c, Fraction(2518729, 10**7))
print('controls rejected: %d/%d' % (sum(ctrl), len(ctrl)))
print('TOTAL TIME %.1fs' % (time.time()-t0))
