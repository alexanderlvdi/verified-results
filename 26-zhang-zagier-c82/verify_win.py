#!/usr/bin/env python3
"""Standalone verifier for a Doche limit-point upper bound on C_82a (Zhang-Zagier essential minimum).
No code shared with the search. Bound:
  B = sum_j m_j log M(R_j o T)/D + (1/pi) int_0^pi max(0, g(t)) dt,
  g(t) = [ sum_i q_i log|S_i(T(e^it))| - sum_j m_j log|R_j(T(e^it))| ]/D,  T(z)=z(1-z).
Hypotheses checked exactly: H1 R_j monic, m_j>0 integers; H2 deg A = sum q_i deg S_i < D (Fraction);
H3 gcd(S_i,R_j)=1 in Q[w] (flint fmpz_poly gcd).
Mahler part: Arb (python-flint) certified roots of R_j(z-z^2) in Z[z], upper bounds of log max(1,|z|).
Integral: dyadic panels on [0,pi]; on each panel w(t) lies in the disc |w-w_c|<=3h (+center error),
|P(w)| enclosed from Arb root balls (distance upper/lower bounds computed with IEEE + - * sqrt and
explicit relative inflation), products via exact frexp splitting, all logs/weighted sums in Arb.
"""
import sys, json, time, math
from fractions import Fraction
import numpy as np, flint
VERB = False

def roots_float(coeffs_desc, prec=640):
    flint.ctx.prec = prec
    p = flint.fmpz_poly(list(reversed(coeffs_desc)))
    C, R = [], []
    for r, mlt in p.complex_roots():
        c = complex(float(r.real.mid()), float(r.imag.mid()))
        rad = float(r.real.rad()) + float(r.imag.rad())
        rad = rad*1.0001 + 1e-15*(abs(c) + 1.0)
        C += [c]*mlt; R += [rad]*mlt
    assert len(C) == p.degree()
    return np.array(C), np.array(R)

def check_hyp(cert):
    D = cert['D']; Q = cert['q_den']
    Dc = 0
    for r in cert['denominators']:
        c = r['coeffs_desc']
        if c[0] != 1: raise ValueError('H1 fail: denominator %s not monic' % r['name'])
        if not (isinstance(r['mult'], int) and r['mult'] > 0): raise ValueError('H1 fail: mult')
        Dc += r['mult']*(len(c)-1)
    if Dc != D: raise ValueError('D mismatch %d vs %d' % (Dc, D))
    degA = Fraction(0)
    for n in cert['numerators']:
        if n['q_num'] <= 0: raise ValueError('q must be >0')
        degA += Fraction(n['q_num'], Q)*(len(n['coeffs_desc'])-1)
    if not degA < D: raise ValueError('H2 fail: deg A >= D')
    for n in cert['numerators']:
        s = flint.fmpz_poly(list(reversed(n['coeffs_desc'])))
        if s.degree() < 0: raise ValueError('zero numerator')
        for r in cert['denominators']:
            g = s.gcd(flint.fmpz_poly(list(reversed(r['coeffs_desc']))))
            if g.degree() > 0: raise ValueError('H3 fail: gcd(%s,%s) nontrivial' % (n['name'], r['name']))
    return D, degA

def mahler_part_ub(cert):
    flint.ctx.prec = 512
    D = cert['D']
    tot = flint.arb(0)
    for r in cert['denominators']:
        R = flint.fmpz_poly(list(reversed(r['coeffs_desc'])))
        T = flint.fmpz_poly([0, 1, -1])
        P = R(T)
        lc = int(P.coeffs()[-1])
        assert abs(lc) == 1 and P.degree() == 2*R.degree()
        s = flint.arb(0); cnt = 0
        for z, mlt in P.complex_roots():
            a = abs(z); cnt += mlt
            if a > 1: s += mlt*a.log()
            elif a < 1: pass
            else:
                lg = a.log(); ub = lg.mid() + lg.rad()
                if ub > 0: s += mlt*flint.arb(ub)
        assert cnt == P.degree()
        tot += r['mult']*s
    tot = tot/D
    return float(tot.mid() + tot.rad()) * (1 + 1e-15) + 1e-300  # upper float

U = 2.0**-53
def integral_ub(cert, L0=12, crit=1e-5, Lmax=34, budget=float('inf')):
    """Rigorous: IEEE-754 correctly rounded + - * sqrt with explicit relative inflation,
    exact frexp products, and Arb (python-flint) for every logarithm and weighted sum."""
    global VERB
    D = cert['D']; Q = cert['q_den']
    flint.ctx.prec = 128
    polys = []   # (roots, rads, arb weight, sign, logabs_lc)
    for n in cert['numerators']:
        C, Rr = roots_float(n['coeffs_desc']); flint.ctx.prec = 128
        polys.append((C, Rr, flint.arb(flint.fmpq(n['q_num'], Q*D)), +1, flint.arb(abs(n['coeffs_desc'][0])).log()))
    for r in cert['denominators']:
        C, Rr = roots_float(r['coeffs_desc']); flint.ctx.prec = 128
        polys.append((C, Rr, flint.arb(flint.fmpq(r['mult'], D)), -1, flint.arb(0)))
    LOG2 = flint.arb(2).log(); PI = flint.arb.pi()
    total = flint.arb(0); npan = 0; stats = {'zero': 0, 'pos': 0}
    level = L0; idx = np.arange(2**L0)
    while len(idx):
        if level > Lmax: raise ValueError('integral did not converge')
        n = 2**level
        # panel centers in Arb, converted to float with error bound
        wre = np.empty(len(idx)); wim = np.empty(len(idx)); cerr = 0.0
        for k, i in enumerate(idx):
            c = PI*flint.fmpq(2*int(i)+1, 2*n)
            z = flint.acb(c.cos(), c.sin()); w = z*(1-z)
            wre[k] = float(w.real.mid()); wim[k] = float(w.imag.mid())
            cerr = max(cerr, float(w.real.rad()) + float(w.imag.rad()))
        cerr = cerr*2 + 1e-15   # + float conversion error (|w|<=2)
        h = math.pi/n/2 * (1 + 1e-15)
        rw = (3*h + cerr) * (1 + 1e-15)
        gup = np.full(len(idx), np.inf); gest = np.zeros(len(idx))
        logs_hi = []; logs_lo = []
        for (C, Rr, wt, sg, llc) in polys:
            dx = wre[:, None] - C.real[None, :]; dy = wim[:, None] - C.imag[None, :]
            d = np.sqrt(dx*dx + dy*dy)
            gest += float(wt.mid())*sg*(np.log(np.maximum(d, 1e-300)).sum(axis=1) + float(llc.mid()))
            if sg > 0:
                x = (d*(1 + 8*U) + (rw + Rr)[None, :])*(1 + 4*U)
            else:
                x = (d*(1 - 8*U) - (rw + Rr)[None, :])*(1 - 4*U)
            ok = (x > 0).all(axis=1)
            m, e = np.frexp(np.where(x > 0, x, 1.0))
            mp = np.prod(m, axis=1); E = e.sum(axis=1)
            mp, e2 = np.frexp(mp); E = E + e2
            mp = mp*(1 + 2.0**-44) if sg > 0 else mp*(1 - 2.0**-44)
            logs_hi.append((mp, E, ok))
        for k in range(len(idx)):
            gk = flint.arb(0); good = True
            for (C, Rr, wt, sg, llc), (mp, E, ok) in zip(polys, logs_hi):
                if not ok[k]:
                    good = False; break
                lg = flint.arb(float(mp[k])).log() + int(E[k])*LOG2 + llc
                gk += wt*lg if sg > 0 else -(wt*lg)
            if good:
                gup[k] = float(gk.mid() + gk.rad())*(1 + 1e-15) + 1e-300 if gk.mid() + gk.rad() > 0 else (gk.mid()+gk.rad())
                gup[k] = float(gup[k])
                if gup[k] > 0: gup[k] = gup[k]*(1+1e-15) + 1e-300
            # else stays +inf -> bisect
        npan += len(idx)
        zero = gup < 0
        stats['zero'] += int(zero.sum())
        acc = (~zero) & np.isfinite(gup) & ((gup - np.maximum(gest, 0)) <= crit)
        stats['pos'] += int(acc.sum())
        for k in np.nonzero(acc)[0]:
            total += flint.arb(float(gup[k])) / n      # (pi/n)*gup/pi, gup is an upper bound >= 0
        rest = idx[(~zero) & (~acc)]
        if VERB: print('level', level, 'panels', len(idx), 'zero', int(zero.sum()), 'acc', int(acc.sum()), 'total', total, flush=True)
        if float(total.mid() + total.rad()) >= budget:
            raise ValueError('cannot certify: partial integral upper bound %.6e already >= budget target-mahler %.6e' % (float(total.mid()), budget))
        idx = np.concatenate([2*rest, 2*rest + 1]); level += 1
        if len(idx) > 2000000: raise ValueError('too many panels')
    stats['panels'] = npan; stats['max_level'] = level - 1
    return float(total.mid() + total.rad())*(1 + 1e-15), stats

def certify(cert, target):
    D, degA = check_hyp(cert)
    mp = mahler_part_ub(cert)
    it, st = integral_ub(cert, budget=float(target) - mp)
    B = mp + it
    ok = Fraction(B) < target
    return {'D': D, 'degA_over_D': float(degA/D), 'mahler_ub': mp, 'integral_ub': it, 'B_ub': B, 'stats': st,
            'target': str(target), 'B_lt_target': ok}

if __name__ == '__main__':
    t0 = time.time()
    path = sys.argv[1] if len(sys.argv) > 1 else 'certificate.json'
    target = Fraction(sys.argv[2]) if len(sys.argv) > 2 else Fraction(2518731, 10**7)
    cert = json.load(open(path)); VERB = '-v' in sys.argv
    res = certify(cert, target)
    print(json.dumps(res, indent=1)); print('time %.1fs' % (time.time()-t0))
    sys.exit(0 if res['B_lt_target'] else 1)
