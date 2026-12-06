#!/usr/bin/env python3
"""
Standalone verifier for a lower bound on C_97 = 1 / C^+(4)  (teorth/optimizationproblems, row 97a).

Shares no code with the search programs.  Exact Fractions for all certificate data; Arb ball
arithmetic (python-flint) for every transcendental quantity.

Claim checked:  sup_{x in R} |h(x)| <= B,  where
   h(x) = int_R psi(t) e^{2 pi i x t} dt,
   psi even, psi = 1 on [0,1], psi linear between knots t_j = 1 + j(T-1)/n (j=0..n)
   with values p_j in [1-A, 1] = [-3, 1], psi = 0 for t > T.
By the dual lemma ([BR2026, Thm 4]; [Lin2026]) this gives C^+(4) <= B, i.e. C_97 >= 1/B.

Method.
 (1) Integration by parts:
       h(x) = 2[(1-p_0) sin w + p_n sin(wT)]/w + (2/w^2) sum_j c_j cos(w t_j),  w = 2 pi x,
       c_j = s_{j-1} - s_j, s_j = slope of psi on [t_j,t_{j+1}], s_{-1} = s_n = 0.
     h(0) = 2 int_0^T psi exactly in Fractions; h'(0) = 0 (h even, C^1).
 (2) Grid x_k = k*delta, delta = 1/(N d), d = (T-1)/n.  With t_j = 1 + j d,
       sum_j c_j cos(w_k t_j)      = Re( e^{i w_k} conj(F_k) ),   F = DFT_N(c_j)
       sum_j c_j t_j sin(w_k t_j)  = Im( e^{i w_k} conj(G_k) ),   G = DFT_N(c_j t_j)
     (Arb ball DFTs), giving certified balls for h(x_k) and h'(x_k).
 (3) h is entire of exponential type sigma = 2 pi T and bounded on R (|h| <= ||psi||_1), so by
     Bernstein's inequality sup|h''''| <= sigma^4 M, M = sup_R |h|.  On a cell of length delta,
     the cubic Hermite interpolant H3 satisfies |h - H3| <= delta^4/384 * sup|h''''| <= kappa4 * M,
     kappa4 = (sigma delta)^4/384, and |H3| <= max |Bernstein coefficients| (refined by de Casteljau
     subdivision when needed).  If every cell has  max|H3| <= B (1 - kappa4)  and the tail is <= B,
     then M <= B   (if M > B:  M <= B(1-kappa4) + kappa4 M < M, contradiction).
 (4) Tail x >= X: |h(x)| <= 2(|1-p_0| + |p_n|)/(2 pi X) + 2 sum_j |c_j| / (2 pi X)^2.
"""
import sys, json, time, hashlib
from fractions import Fraction as Fr
from flint import arb, acb, ctx


def A_(q):
    q = Fr(q)
    return arb(q.numerator) / q.denominator


def main(path, L=20, X=Fr(41), prec=160, B_override=None, p_override=None):
    ctx.prec = prec
    raw = open(path, 'rb').read()
    print('certificate', path, 'sha256', hashlib.sha256(raw).hexdigest())
    cert = json.loads(raw)
    A = Fr(cert['A']); T = Fr(cert['T']); n = int(cert['n'])
    p = [Fr(s) for s in cert['p']]
    if p_override:                      # used only by negative controls
        for j, v in p_override.items(): p[j] = Fr(v)
    B = Fr(cert['B']) if B_override is None else Fr(B_override)
    assert A == 4, 'A must be 4'
    assert T > 1 and n >= 1 and len(p) == n + 1, 'shape'
    lo, hi = 1 - A, Fr(1)
    bad = [j for j, v in enumerate(p) if not (lo <= v <= hi)]
    if bad:
        print(f'FAIL: p_j outside [1-A,1] at indices {bad[:5]}')
        return False
    print(f'T={T} n={n} B={B} ({float(B):.12f}); all {n+1} p_j in [{lo},{hi}] exactly')
    d = (T - 1) / n
    s = [(p[j + 1] - p[j]) / d for j in range(n)]
    c = [(s[j - 1] if j >= 1 else Fr(0)) - (s[j] if j < n else Fr(0)) for j in range(n + 1)]
    h0 = 2 * (1 + sum(d * (p[j] + p[j + 1]) / 2 for j in range(n)))
    print(f'h(0) exact = {h0.numerator}/{h0.denominator} = {float(h0):.12f}')
    Ba = A_(B)
    if not (abs(h0) <= B):
        print('FAIL: |h(0)| > B'); return False
    pi = arb.pi(); twopi = 2 * pi
    J0 = abs(1 - p[0]) + abs(p[n]); J1 = sum(abs(v) for v in c)
    wX = twopi * A_(X)
    tail = 2 * A_(J0) / wX + 2 * A_(J1) / (wX * wX)
    print('tail bound for x >=', X, ':', tail.str(10))
    if not (tail < Ba):
        print('FAIL: tail'); return False
    N = 1 << L
    delta = 1 / (N * d)
    K = int(X / delta) + 1
    assert K < N, 'grid must not wrap: need X < 1/d'
    sigma = twopi * A_(T)
    dl = A_(delta)
    kappa4 = (sigma * dl) ** 4 / 384
    thresh4 = Ba * (1 - kappa4)
    print(f'N=2^{L}, delta={float(delta):.4e}, cells={K}, kappa4={kappa4.str(6)}, threshold B(1-kappa4)={thresh4.str(15)}')
    assert kappa4 < 1
    t0 = time.time()
    tj = [1 + j * d for j in range(n + 1)]
    F = acb.dft([acb(A_(v)) for v in c] + [acb(0)] * (N - n - 1))
    G = acb.dft([acb(A_(c[j] * tj[j])) for j in range(n + 1)] + [acb(0)] * (N - n - 1))
    print(f'DFTs done in {time.time()-t0:.1f}s')
    one_m_p0 = A_(1 - p[0]); pn = A_(p[n]); Ta = A_(T)
    hv = [None] * (K + 1); dv = [None] * (K + 1)
    hv[0] = A_(h0); dv[0] = arb(0)
    for k in range(1, K + 1):
        w = twopi * k * dl
        cw, sw = w.cos(), w.sin(); e = acb(cw, sw)
        wT = w * Ta; cT, sT = wT.cos(), wT.sin()
        S = (e * F[k].conjugate()).real
        Sp = -(e * G[k].conjugate()).imag
        P = one_m_p0 * sw + pn * sT
        Pp = one_m_p0 * cw + pn * Ta * cT
        w2 = w * w
        hv[k] = 2 * P / w + 2 * S / w2
        dv[k] = twopi * (2 * Pp / w - 2 * P / w2 + 2 * Sp / w2 - 4 * S / (w2 * w))
    del F, G
    print(f'grid values done in {time.time()-t0:.1f}s; max ball radius h: {max(float(a.rad()) for a in hv):.2e}, h\': {max(float(a.rad()) for a in dv):.2e}')

    def bern_ok(b, depth):
        mx = max(abs(x).upper() for x in b)
        if arb(mx) < thresh4:
            return True, mx
        if depth == 0:
            return False, mx
        b0, b1, b2, b3 = b
        m01 = (b0 + b1) / 2; m12 = (b1 + b2) / 2; m23 = (b2 + b3) / 2
        m012 = (m01 + m12) / 2; m123 = (m12 + m23) / 2; mid = (m012 + m123) / 2
        okL, xL = bern_ok([b0, m01, m012, mid], depth - 1)
        if not okL: return False, xL
        okR, xR = bern_ok([mid, m123, m23, b3], depth - 1)
        return okR, max(xL, xR)

    cell_fail = 0; nsub = 0; worst = arb(0); worst_k = 0
    for k in range(K):
        b = [hv[k], hv[k] + dl * dv[k] / 3, hv[k + 1] - dl * dv[k + 1] / 3, hv[k + 1]]
        if not (max(abs(x).upper() for x in b) < thresh4):
            nsub += 1
            ok, mx = bern_ok(b, 14)
            if not ok:
                cell_fail += 1
                if cell_fail <= 5: print('  cell FAIL at x =', float(k * delta), 'bound', mx.str(12))
        a = abs(hv[k]).upper()
        if a > worst: worst = a; worst_k = k
    print(f'cells done in {time.time()-t0:.1f}s; {nsub} cells needed subdivision; '
          f'max |h(x_k)| over grid <= {worst.str(13)} at x={float(worst_k*delta):.5f}')
    if cell_fail == 0:
        lb = 1 / B
        print(f'PASS: sup|h| <= B = {B}; hence C^+(4) <= B and C_97 >= 1/B = {lb} = {float(lb):.12f}')
        return True
    print(f'FAIL: {cell_fail} cells exceed the threshold')
    return False


if __name__ == '__main__':
    path = sys.argv[1]
    L = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    Bov = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != '-' else None
    pov = None
    if len(sys.argv) > 5:
        pov = {int(sys.argv[4]): sys.argv[5]}
    ok = main(path, L=L, B_override=Bov, p_override=pov)
    sys.exit(0 if ok else 1)
