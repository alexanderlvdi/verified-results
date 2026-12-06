#!/usr/bin/env python3
"""Independent auditor verifier for Doche limit-point bound (C_82a upper bound).
B = sum_j m_j log M(R_j(T(z)))/D + (1/pi) int_0^pi max(0, g(t)) dt,
g(t) = [sum_i (q_i/qden) log|S_i(w)| - sum_j m_j log|R_j(w)|]/D,  w = T(e^{it}) = e^{it} - e^{2it}.
Written from the definition; no code shared with the solver.
 - H1/H3 exact: monic check; coprimality via gcd modulo several large primes (gcd mod p == 1 with
   p not dividing leading coefficients => gcd over Q is 1).
 - H2 exact with Fraction.
 - Mahler part: Arb roots beta of R_j in w (acb), lift z = (1 +- sqrt(1-4 beta))/2, sum log max(1,|z|) upper bounds.
 - Integral: w-plane roots (Arb, converted to float centres + radius), adaptive bisection panels.
   On a panel of half-width e around tc: |w(t)-w(tc)| <= 3e (|dw/dt| = |z - 2z^2| <= 3).
   Upper bound for g uses log(d+r) for numerator roots, log(d-r) for denominator roots (r = 3e + root radius
   + float slack). Float summation error is covered by explicit slack 1e-11*(sum |terms| + 1).
"""
import sys, json, math, time
from fractions import Fraction
import numpy as np
import flint
VERB = False

def P(msg):
    print(msg, flush=True)

PRIMES = [(1 << 61) - 1, 2305843009213693921, 4611686018427387847]

def gcd_is_one_modp(a_desc, b_desc):
    # True iff gcd in Q[w] is a constant, decided by any prime p (not dividing lcs) giving gcd 1.
    for p in PRIMES:
        if a_desc[0] % p == 0 or b_desc[0] % p == 0:
            continue
        A = flint.nmod_poly([c % p for c in reversed(a_desc)], p)
        B = flint.nmod_poly([c % p for c in reversed(b_desc)], p)
        if A.gcd(B).degree() == 0:
            return True
    # fall back to exact gcd over Z
    g = flint.fmpz_poly(list(reversed(a_desc))).gcd(flint.fmpz_poly(list(reversed(b_desc))))
    return g.degree() == 0

def check_hypotheses(c):
    D = c['D']; qden = c['q_den']
    if not (isinstance(qden, int) and qden > 0): raise ValueError('bad q_den')
    tot = 0
    for r in c['denominators']:
        cf = r['coeffs_desc']
        if len(cf) < 2: raise ValueError('H1: denominator degree < 1')
        if cf[0] != 1: raise ValueError('H1: denominator %s not monic' % r['name'])
        if not (isinstance(r['mult'], int) and r['mult'] > 0): raise ValueError('H1: bad multiplicity')
        tot += r['mult'] * (len(cf) - 1)
    if tot != D: raise ValueError('D field %d != sum m_j deg R_j = %d' % (D, tot))
    degA = Fraction(0)
    for s in c['numerators']:
        if not (isinstance(s['q_num'], int) and s['q_num'] > 0): raise ValueError('numerator exponent not positive int')
        if s['coeffs_desc'][0] == 0: raise ValueError('numerator leading coeff 0')
        degA += Fraction(s['q_num'], qden) * (len(s['coeffs_desc']) - 1)
    if not degA < D: raise ValueError('H2: deg A >= D')
    for s in c['numerators']:
        for r in c['denominators']:
            if not gcd_is_one_modp(s['coeffs_desc'], r['coeffs_desc']):
                raise ValueError('H3: gcd(%s,%s) nontrivial' % (s['name'], r['name']))
    return degA

def arb_roots(desc, prec=800):
    flint.ctx.prec = prec
    p = flint.acb_poly([flint.acb(x) for x in reversed(desc)])
    rts = p.roots(tol=flint.arb(2)**-300)  # isolating acb balls refined to 2^-300
    assert len(rts) == len(desc) - 1
    return rts

def ub(x):  # upper bound of an arb as float (outward)
    return float(x.mid() + x.rad()) + 1e-300

def mahler_part(c, roots_cache):
    flint.ctx.prec = 800
    D = c['D']
    tot = flint.arb(0)
    for r in c['denominators']:
        s = flint.arb(0)
        nz = 0
        for b in roots_cache[r['name']]:
            sq = (1 - 4 * b).sqrt()
            for z in ((1 + sq) / 2, (1 - sq) / 2):
                nz += 1
                a = abs(z)
                if a > 1:
                    s += a.log()
                elif a < 1:
                    pass
                else:  # ambiguous: take upper bound of max(0, log|z|)
                    s += flint.arb(max(0.0, ub(a.log())))
        assert nz == 2 * (len(r['coeffs_desc']) - 1)
        tot += r['mult'] * s
    # leading coefficient of R(T(z)) is +-1 for monic R, so log|lc| = 0
    tot = tot / D
    return ub(tot) * (1 + 1e-14)

def build_root_table(c, roots_cache):
    D = c['D']; qden = c['q_den']
    cen, rad, coef = [], [], []   # coef >0 numerator, <0 denominator ; weight per root
    const = 0.0
    for s in c['numerators']:
        wgt = s['q_num'] / qden / D
        lc = abs(s['coeffs_desc'][0])
        const += wgt * math.log(lc) * (1 + 1e-15)
        for b in roots_cache[s['name']]:
            cen.append(complex(float(b.real.mid()), float(b.imag.mid())))
            rad.append(float(b.real.rad()) + float(b.imag.rad()) + 1e-15 * (abs(cen[-1]) + 1))
            coef.append(wgt)
    for r in c['denominators']:
        wgt = r['mult'] / D
        for b in roots_cache[r['name']]:
            cen.append(complex(float(b.real.mid()), float(b.imag.mid())))
            rad.append(float(b.real.rad()) + float(b.imag.rad()) + 1e-15 * (abs(cen[-1]) + 1))
            coef.append(-wgt)
    return np.array(cen), np.array(rad), np.array(coef), const

def eval_panels(tc, e, cen, rad, coef, const):
    """Second-order Taylor enclosure on panels [tc-e, tc+e].
    g(t) = const + sum_k c_k log|w(t)-b_k|, w = z - z^2, z = e^{it}.
    g'(t)  = sum c_k Re(w'/(w-b_k)),  w' = i z - 2 i z^2, |w'| <= 3
    g''(t) = sum c_k Re(w''/(w-b_k) - w'^2/(w-b_k)^2), w'' = -z + 4 z^2, |w''| <= 5
    On the panel |w(t)-b_k| >= dlo_k := |w(tc)-b~_k| - 3e - rad_k - fl_slack.
    So |g''| <= K := sum |c_k| (5/dlo_k + 9/dlo_k^2), and
    g(t) in [g0 + g1 (t-tc) - E - K e^2/2,  g0 + g1 (t-tc) + E + K e^2/2],
    E = float/root-approximation error of g0 (and of g1 times e).
    Returns (a0, a1, delta, ok): g(t) <= a0 + a1 (t-tc) + delta, lower with -delta; ok = all dlo > 0."""
    z = np.exp(1j * tc)
    w = z - z * z
    wp = 1j * z - 2j * z * z
    diff = w[:, None] - cen[None, :]
    d = np.abs(diff)
    fl = 4e-16 * (np.abs(w)[:, None] + np.abs(cen)[None, :] + 1) + rad[None, :]
    dlo = d - 3.0 * e[:, None] - 2 * fl
    ok = np.all(dlo > 0, axis=1)
    dlo_s = np.where(dlo > 0, dlo, 1.0)
    d_s = np.where(d > 0, d, 1.0)
    ac = np.abs(coef)[None, :]
    lg = np.log(d_s)
    g0 = const + (lg * coef[None, :]).sum(1)
    q = (wp[:, None] / np.where(d > 0, diff, 1.0)).real
    g1 = (q * coef[None, :]).sum(1)
    K = (ac * (5.0 / dlo_s + 9.0 / dlo_s ** 2)).sum(1)
    # error of g0: root/centre approximation (|log(d') - log(d)| <= 2 fl/dlo for fl << dlo) + float summation
    E0 = (ac * (2 * fl / dlo_s)).sum(1) + 1e-11 * ((ac * np.abs(lg)).sum(1) + abs(const) + 1)
    # error of g1: |w'/(w-b) - w'/(w-b~)| <= 3 fl / (d dlo) ; float error relative
    E1 = (ac * (3 * 2 * fl / (d_s * dlo_s))).sum(1) + 1e-11 * ((ac * np.abs(q)).sum(1) + 1)
    delta = E0 + E1 * e + K * e * e / 2
    delta = np.where(ok, delta, np.inf)
    return g0, g1, delta, ok

def crude_upper(tc, e, cen, rad, coef, const):
    # first-order upper bound of g on panel: numerator terms log(d+r), denominator terms log(d-r)
    z = np.exp(1j * tc); w = z - z * z
    d = np.abs(w[:, None] - cen[None, :])
    r = 3.0 * e[:, None] + 2 * (rad[None, :] + 4e-16 * (np.abs(w)[:, None] + np.abs(cen)[None, :] + 1))
    pos = coef > 0
    up = np.log(d[:, pos] + r[:, pos]) @ coef[pos]
    dl = d[:, ~pos] - r[:, ~pos]
    with np.errstate(divide='ignore', invalid='ignore'):
        ld = np.where(dl > 0, np.log(np.where(dl > 0, dl, 1.0)), -np.inf)
    dn = ld @ (-coef[~pos])
    g = const + up - dn
    mag = np.abs(np.log(d[:, pos] + r[:, pos])) @ coef[pos] + 1.0
    return np.where(np.isfinite(g), g + 1e-11 * mag + 1e-11 * np.abs(dn) * 0 + 1e-11 * np.where(np.isfinite(dn), np.abs(dn), 0), np.inf)

def int_pos_affine(a0, a1, e):
    """exact integral over [-e,e] of max(0, a0 + a1 s), vectorised."""
    a1a = np.abs(a1)
    lo = a0 - a1a * e; hi = a0 + a1a * e
    full = 2 * e * a0
    with np.errstate(divide='ignore', invalid='ignore'):
        part = np.where(a1a > 0, hi * hi / (2 * np.where(a1a > 0, a1a, 1.0)), 0.0)
    return np.where(lo >= 0, full, np.where(hi <= 0, 0.0, part))

def integral_ub(cen, rad, coef, const, n0=4096, thr=2e-9, maxlev=40, budget=None):
    h = math.pi / n0
    tc = (np.arange(n0) + 0.5) * h
    e = np.full(n0, h / 2)
    total = 0.0; npan = 0; lev = 0
    while len(tc) and lev <= maxlev:
        parts = [eval_panels(tc[k:k+4000], e[k:k+4000], cen, rad, coef, const) for k in range(0, len(tc), 4000)]
        g0 = np.concatenate([p[0] for p in parts]); g1 = np.concatenate([p[1] for p in parts])
        dl = np.concatenate([p[2] for p in parts]); ok = np.concatenate([p[3] for p in parts])
        npan += len(tc)
        up = int_pos_affine(g0 + dl, g1, e) * (1 + 1e-12)
        lo = int_pos_affine(g0 - dl, g1, e)
        neg = ok & (g0 + np.abs(g1) * e + dl <= 0)
        if np.any(~ok):
            idx = np.where(~ok)[0]
            neg[idx] = crude_upper(tc[idx], e[idx], cen, rad, coef, const) <= 0
        accept = neg | (ok & (up - lo <= thr * 2 * e))
        total += float(np.sum(up[accept & ~neg]))
        tc = tc[~accept]; e = e[~accept]
        if VERB: P('    level %d: accepted total %.9e, %d panels remain' % (lev, total / math.pi, len(tc)))
        if budget is not None and total / math.pi > budget:
            return total / math.pi, npan, lev, 'budget-exceeded'
        tc = np.concatenate([tc - e / 2, tc + e / 2]); e = np.concatenate([e / 2, e / 2])
        lev += 1
        if len(tc) > 3_000_000:
            raise RuntimeError('too many panels')
    if len(tc):
        raise RuntimeError('did not converge')
    return total / math.pi * (1 + 1e-12) + 1e-300, npan, lev, 'ok'

def certify(c, target, verbose=True):
    t0 = time.time()
    degA = check_hypotheses(c)
    if verbose: P('  hypotheses H1-H3 OK; degA/D = %.8f (%.1fs)' % (float(degA / c['D']), time.time() - t0))
    roots = {}
    for x in c['denominators'] + c['numerators']:
        roots[x['name']] = arb_roots(x['coeffs_desc'])
    M = mahler_part(c, roots)
    if verbose: P('  Mahler part ub = %.17g (%.1fs)' % (M, time.time() - t0))
    cen, rad, coef, const = build_root_table(c, roots)
    budget = float(target) - M
    if budget <= 0:
        return dict(ok=False, mahler=M, why='Mahler part already >= target')
    I, npan, lev, st = integral_ub(cen, rad, coef, const, budget=budget)
    B = M + I
    if verbose: P('  integral ub = %.17g (%s, %d panel-evals, %d levels) B_ub = %.17g (%.1fs)' % (I, st, npan, lev, B, time.time() - t0))
    return dict(ok=(st == 'ok' and Fraction(B) < target), mahler=M, integral=I, B=B, status=st)

if __name__ == '__main__':
    c = json.load(open(sys.argv[1]))
    tgt = Fraction(sys.argv[2])
    P(json.dumps(certify(c, tgt)))
