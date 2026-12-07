#!/usr/bin/env python3
"""Standalone verifier for a Smyth/energy-type LOWER bound certificate on C_82a
(Zhang-Zagier essential minimum).  Written from scratch; shares no code with any solver.

Certificate format (JSON): denom, target_num, target_den, polys[{weight_num,deg,coeffs_asc}],
K, a_nums (a_0..a_K numerators over denom).

Statement verified (analytic bridge: Son2026a MANUSCRIPT Sec. 2.1, Smyth/Fuglede/superharmonic argument):
  with c_j = w_j/denom, a_k = a_nums[k]/denom, L = a_0, B = L + sum c_j deg Q_j < 1, and
  F(e^{it}) = (1-L) f(t) + Re p(e^{it}) + Re p(v(t)) + E - sum_j c_j log|Q_j(T(e^{it}))|,
  inf_{t in [0,pi]} F(e^{it}) >= target   ==>   C_82a >= target.

Exit code 0 = PASS (certified floor > target > SOTA), nonzero = FAIL.

Rigour model
------------
* Exact integer / Fraction for all structural checks, budget, sum a_k^2/k.
* Floating-point (IEEE-754 binary64, round-to-nearest) evaluations are covered by explicit
  a-priori error allowances: complex Horner of degree n at |x|<=1+1e-14:
  |err| <= 8 n u sum|c_k| (generous version of Higham Thm 5.1 gamma_{2n} with complex mult
  factor), plus Lipschitz * |node perturbation| with node perturbation <= 4e-15.
* Panel bounds: chord bound  min_{[t0,t1]} G >= min(G(t0),G(t1)) - M2 h^2/8  using rigorous
  second-derivative bounds, or a first-order monotone/Lipschitz bound, whichever is larger.
* Energy E: composite Simpson on [0,pi/3] and [pi/3,pi]; remainder (b-a) h^4 max|g''''|/180,
  with max|g''''| <= 24 r^-4 sup_{strip of radius r}|g| (Cauchy estimate), sup bounded analytically.
"""
import sys, json, math, time
from fractions import Fraction
import numpy as np

U = 2.0 ** -53
NODE_PERT = 4e-15


def fail(msg):
    print("FAIL:", msg)
    sys.exit(1)


def compose_T(q):
    """Integer coefficients (ascending) of Q(z - z^2)."""
    T = [0, 1, -1]
    res = [0]
    for c in reversed(q):  # Horner in integer polys
        # res = res*T + c
        new = [0] * (len(res) + 2)
        for i, x in enumerate(res):
            if x:
                for j, y in enumerate(T):
                    new[i + j] += x * y
        new[0] += c
        while len(new) > 1 and new[-1] == 0:
            new.pop()
        res = new
    return res


def horner_c(coefs_asc, x):
    r = np.zeros(x.shape, dtype=np.complex128)
    for c in reversed(coefs_asc):
        r *= x
        r += c
    return r


def main():
    t_start = time.time()
    cert_fn = sys.argv[1]
    sota = Fraction(999329, 4000000)
    if len(sys.argv) > 2:
        n_, d_ = sys.argv[2].split('/')
        sota = Fraction(int(n_), int(d_))
    d = json.load(open(cert_fn))
    den = int(d['denom'])
    target = Fraction(int(d['target_num']), int(d['target_den']))
    K = int(d['K'])
    an = [int(x) for x in d['a_nums']]
    polys = d['polys']

    # ---------------- (1) exact structural checks ----------------
    if den <= 0: fail("denom <= 0")
    if len(an) != K + 1: fail("len(a_nums) != K+1")
    if an[0] <= 0: fail("a_0 <= 0")
    if not (target > sota):
        fail(f"target {target} = {float(target):.12f} does not strictly exceed SOTA {sota} = {float(sota):.12f}")
    Bnum = an[0]
    for j, p in enumerate(polys):
        q = [int(x) for x in p['coeffs_asc']]
        w = int(p['weight_num'])
        if w <= 0: fail(f"poly {j}: weight <= 0")
        if len(q) - 1 != int(p['deg']) or int(p['deg']) < 1: fail(f"poly {j}: deg mismatch")
        if q[-1] <= 0: fail(f"poly {j}: leading coeff not positive")
        g = 0
        for x in q: g = math.gcd(g, x)
        if g != 1: fail(f"poly {j}: not primitive (content {g})")
        Bnum += w * int(p['deg'])
    B = Fraction(Bnum, den)
    if not (B < 1): fail(f"budget B = {float(B):.16f} >= 1")
    print(f"[exact] {len(polys)} polys primitive, lead>0; budget B = {Bnum}/{den} = {float(B):.16f} < 1")
    print(f"[exact] target {target} = {float(target):.12f} > SOTA {sota} = {float(sota):.12f}")

    a = np.array([x / den for x in an], dtype=np.float64)  # each a_k rounded: rel err <= u
    L = a[0]
    kk = np.arange(1, K + 1, dtype=np.float64)
    absa = np.abs(a[1:])
    S_abs = float(absa.sum()) * (1 + 1e-12)
    S_abs_k = float((absa / kk).sum()) * (1 + 1e-12)
    S_kabs = float((absa * kk).sum()) * (1 + 1e-12)
    pc = np.concatenate([[0.0], a[1:] / kk])     # p coefficients (a_k/k), float
    ac = np.concatenate([[0.0], a[1:]])          # D coefficients
    # allowance for rounding of input data a_k->float and a_k/k (rel 2u) : 2u*S_abs_k extra
    eps_p = 8 * K * U * S_abs_k + 2 * U * S_abs_k + S_abs * NODE_PERT * 2
    eps_D = 2 * (8 * K * U * S_abs + U * S_abs + S_kabs * NODE_PERT) + U * L

    # ---------------- grid ----------------
    N = 3 * 2 ** 18
    N3 = N // 3
    h = math.pi / N
    t = np.arange(N + 1, dtype=np.float64) * (math.pi / N)
    z = np.exp(1j * t)
    # Horner on z for p and D simultaneously
    rp = np.zeros(N + 1, dtype=np.complex128)
    rD = np.zeros(N + 1, dtype=np.complex128)
    for k in range(K, 0, -1):
        rp *= z; rp += pc[k]
        rD *= z; rD += ac[k]
    rp *= z; rD *= z
    Pz = rp.real
    D = L + 2 * rD.real
    del rp, rD
    # v on the two pieces (node N3 evaluated in both)
    v1 = 1 - z[:N3 + 1]
    v2 = 1 / (1 - z[N3:])
    Pv1 = (horner_c(pc, v1)).real
    Pv2 = (horner_c(pc, v2)).real
    # v2 computation: relative error few u; |p'(v)|<=S_abs  -> add S_abs*1e-15
    eps_pv = eps_p + S_abs * 1e-15
    f2 = 0.5 * np.log(2 - 2 * np.cos(t[N3:]))
    f2 = np.maximum(f2, 0.0)  # f = 1/2 log max(1,s) and s>=1 on [pi/3,pi] (exactly; float noise near pi/3)
    eps_f = 1e-14
    print(f"[eval] grid N={N}, h={h:.3e}; Horner allowances eps_p={eps_p:.2e}, eps_D={eps_D:.2e}  ({time.time()-t_start:.1f}s)")

    # ---------------- (2) energy E ----------------
    Vc1 = -Pv1
    Vc2 = L * f2 - Pv2
    eps_V = eps_pv + L * eps_f
    g1 = D[:N3 + 1] * Vc1
    g2 = D[N3:] * Vc2

    def simpson(g):
        n = len(g) - 1
        assert n % 2 == 0
        w = np.full(n + 1, 2.0); w[1::2] = 4.0; w[0] = w[-1] = 1.0
        terms = w * g
        s = math.fsum(terms.tolist())
        sabs = math.fsum(np.abs(terms).tolist())
        return s, sabs, w

    s1, sa1, w1 = simpson(g1)
    s2, sa2, w2 = simpson(g2)
    # pointwise error of g: |D|eps_V + |V|eps_D + eps_D eps_V + u|g|
    eg1 = np.abs(D[:N3 + 1]) * eps_V + np.abs(Vc1) * eps_D + eps_D * eps_V + 2 * U * np.abs(g1)
    eg2 = np.abs(D[N3:]) * eps_V + np.abs(Vc2) * eps_D + eps_D * eps_V + 2 * U * np.abs(g2)
    float_err = float((w1 * eg1).sum() + (w2 * eg2).sum()) * 1.01 + 4 * U * (sa1 + sa2)
    # Simpson remainder via Cauchy estimates; choose best r
    best = None
    for m in [0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6]:
        r = m / K
        er = math.expm1(r)
        if 6 * er >= 0.5: continue
        SD = L + 2 * float((absa * np.cosh(kk * r)).sum())
        SV1 = float((absa / kk * np.exp(kk * r)).sum())          # |1-e^{i(t+w)}| <= e^r
        rho2 = 1.0 / (1.0 - er)                                     # |1/(1-e^{i(t+w)})| <= 1/(1-(e^r-1))
        SV2p = float((absa / kk * np.exp(kk * math.log(rho2))).sum())
        fb = 0.5 * (max(2 * math.log(2 + er), -2 * math.log(1 - er)) + math.pi)
        SV2 = L * fb + SV2p
        M4_1 = 24 / r ** 4 * SD * SV1
        M4_2 = 24 / r ** 4 * SD * SV2
        e1 = (math.pi / 3) * h ** 4 * M4_1 / 180
        e2 = (2 * math.pi / 3) * h ** 4 * M4_2 / 180
        tot = (e1 + e2) * 1.01
        if best is None or tot < best[0]: best = (tot, m)
    quad_err = best[0]
    # J = (1/pi) * integral ; integral ~ h/3 * (s1+s2)
    from mpmath import mp, mpf
    mp.prec = 200
    Jint = mpf(h) / 3 * (mpf(s1) + mpf(s2))
    # h itself is float(pi/N): relative error <= 2u
    Jint_err = mpf(h) / 3 * mpf(float_err) + mpf(quad_err) + abs(Jint) * mpf(4 * U)
    J_lo = (Jint - Jint_err) / mp.pi
    J_hi = (Jint + Jint_err) / mp.pi
    Ssq = Fraction(0)
    for k in range(1, K + 1):
        if an[k]: Ssq += Fraction(an[k] * an[k], k)
    Ssq = Ssq / (den * den)
    Ssq_m = mpf(Ssq.numerator) / mpf(Ssq.denominator)
    L_m = mpf(an[0]) / den
    E_lo = (-Ssq_m + J_lo) / (2 * L_m)
    E_hi = (-Ssq_m + J_hi) / (2 * L_m)
    E_lo_f = float(E_lo) - 1e-18
    print(f"[energy] E in [{float(E_lo):.6e}, {float(E_hi):.6e}]  (Simpson remainder {quad_err:.2e} at r={best[1]}/K, float err {float(Jint_err - quad_err):.2e})  ({time.time()-t_start:.1f}s)")

    # ---------------- (3) global floor on [0,pi] ----------------
    # smooth part A (without E) at nodes, per piece
    A1 = Pz[:N3 + 1] + Pv1                       # f = 0 on [0,pi/3]
    A2 = (1 - L) * f2 + Pz[N3:] + Pv2
    eps_A = eps_p + eps_pv + eps_f + 4 * U * (np.abs(Pz).max() + 1)
    M2A_1 = S_kabs + S_kabs                      # Re p(e^{it})'' + Re p(v)'' on piece 1
    M2A_2 = S_kabs + (S_kabs - S_abs + 3 * S_abs) + (1 - L) * 1.0   # f''=-1/(4 sin^2(t/2)), |.|<=1 on [pi/3,pi]
    # log terms: R_j = Q_j(z - z^2) integer coefficients
    Rinfo = []
    for p in polys:
        q = [int(x) for x in p['coeffs_asc']]
        R = compose_T(q)
        c = int(p['weight_num']) / den * (1 + 2 * U)
        absr = [abs(x) for x in R]
        S0 = float(sum(absr)); S1 = float(sum(k * x for k, x in enumerate(absr)))
        S2 = float(sum(k * (k - 1) * x for k, x in enumerate(absr)))
        dRc = [float(k * x) for k, x in enumerate(R)][1:]
        Rinfo.append((c, [float(x) for x in R], dRc, S0 * 1.0000001, S1 * 1.0000001, S2 * 1.0000001, q))

    def nodeA(tg, piece):
        zz = np.exp(1j * tg)
        a_ = horner_c(pc, zz).real
        if piece == 1:
            return a_ + horner_c(pc, 1 - zz).real
        ff = np.maximum(0.5 * np.log(2 - 2 * np.cos(tg)), 0.0)
        return (1 - L) * ff + a_ + horner_c(pc, 1 / (1 - zz)).real

    def panel_lo(tg, A, piece):
        """Rigorous lower bound of F - E on each panel [tg[i], tg[i+1]] (all panels in one piece)."""
        t0 = tg[:-1]; t1 = tg[1:]
        hh = (t1 - t0) * (1 + 1e-9) + 4e-15
        zz = np.exp(1j * tg)
        M2A = M2A_1 if piece == 1 else M2A_2
        Al = A[:-1]; Ar = A[1:]
        chordA = np.minimum(Al, Ar) - eps_A - M2A * hh * hh / 8
        GL = Al.copy(); GR = Ar.copy(); M2G = np.full(len(t0), M2A)
        G3L = Al.copy(); G3R = Ar.copy(); M2G3 = M2G.copy(); f12 = np.zeros(len(t0))
        first = chordA.copy()
        with np.errstate(divide='ignore', invalid='ignore', over='ignore'):
            for idx, (c, R, dRc, S0, S1, S2, q) in enumerate(Rinfo):
                if q == [0, 1]:   # |R| = 2 sin(t/2), increasing
                    m_lo = np.maximum(2 * np.sin(t0 / 2) * (1 - 1e-13) - 1e-14, 0.0)
                    m_hi = 2 * np.sin(np.minimum(t1 + 4e-15, math.pi) / 2) * (1 + 1e-13) + 1e-14
                    nl = 2 * np.sin(t0 / 2) * (1 + 1e-13) + 1e-14
                    nr = m_hi
                    P1 = np.full(len(t0), 1.0)   # |d/dt 2sin(t/2)| <= 1
                    S2l = 3.0
                elif q == [-1, 1]:  # |R| = |2cos t - 1|, monotone
                    u0 = 2 * np.cos(t0) - 1; u1 = 2 * np.cos(t1) - 1
                    e0 = np.abs(u0); e1 = np.abs(u1); pad = 1e-14
                    same = (np.sign(u0) == np.sign(u1))
                    m_lo = np.where(same & (np.minimum(e0, e1) > pad), np.minimum(e0, e1) - pad, 0.0)
                    m_hi = np.maximum(e0, e1) + pad
                    nl = e0 + pad; nr = e1 + pad
                    P1 = np.full(len(t0), 2.0); S2l = 2.0
                else:
                    Rz = np.abs(horner_c(R, zz))
                    dz = np.abs(horner_c(dRc, zz))     # |R'(z)| = |d/dt R(e^{it})|
                    dR = 8 * len(R) * U * S0 + S1 * NODE_PERT
                    ddR = 8 * len(R) * U * S1 + S2 * NODE_PERT
                    S2l = S2 + S1                     # |d^2/dt^2 R(e^{it})| <= S2+S1
                    P1 = np.maximum(dz[:-1], dz[1:]) + ddR + hh * S2l  # max |dR/dt| on panel
                    P1 = np.minimum(P1, S1)
                    Rl = Rz[:-1]; Rr = Rz[1:]
                    m_lo = np.maximum(np.minimum(Rl, Rr) - dR - hh / 2 * P1, 0.0)
                    m_hi = np.maximum(Rl, Rr) + dR + hh / 2 * P1
                    nl = Rl + dR; nr = Rr + dR
                Ll = -c * np.log(nl); Lr = -c * np.log(nr)
                fo = -c * np.log(m_hi)
                # |d^2/dt^2 log|R(e^{it})|| <= |R_tt|/|R| + |R_t|^2/|R|^2
                sd = np.where(m_lo > 0, S2l / m_lo + (P1 / m_lo) ** 2, np.inf)
                GL += Ll; GR += Lr; M2G += c * sd
                first += fo
                if idx < 2:
                    f12 += fo
                else:
                    G3L += Ll; G3R += Lr; M2G3 += c * sd
            lo2 = np.minimum(GL, GR) - eps_A - M2G * hh * hh / 8
            lo3 = np.minimum(G3L, G3R) - eps_A - M2G3 * hh * hh / 8 + f12
            lo = np.fmax(np.fmax(lo2, lo3), first)
            lo = np.where(np.isnan(lo), -np.inf, lo)
            loss = np.minimum(GL, GR) - lo
        return lo, loss

    need = float(target) - E_lo_f + 1e-12   # panel bound (without E) must exceed this
    tA = t[:N3 + 1]; tB = t[N3:]
    la, sa = panel_lo(tA, A1, 1); lb, sb = panel_lo(tB, A2, 2)
    lo = np.concatenate([la, lb]); loss = np.concatenate([sa, sb])
    piece_of = np.concatenate([np.ones(N3, int), np.full(N - N3, 2)])
    # refine failing panels, and (to tighten the floor) panels with large loss near the floor
    bad = np.nonzero((lo <= need) | ((loss > 2e-9) & (lo < need + 2e-7)))[0]
    refined_min = {}
    nodeval = lo + loss    # F - E at a panel endpoint (up to eps): a direct sample of F
    if np.any(nodeval + float(E_hi) + 1e-9 < float(target)):
        j = int(np.argmin(nodeval))
        fail(f"sampled F(e^it) at t={t[j]:.9f} is {nodeval[j]+float(E_hi):.12f} < target (counterexample point)")
    if len(bad) > 200000:
        fail(f"{len(bad)} panels fail pass-1 (cap 200000)")
    print(f"[floor] pass-1 panels={N}, to refine={len(bad)}  ({time.time()-t_start:.1f}s)")
    def refine(ta, tb, pcs, sub):
        """Lower bounds on [ta_i,tb_i] (all in piece pcs) via sub equal subpanels each; returns
        min subpanel bound per panel and the sub-node arrays (for further refinement)."""
        n = len(ta)
        tg = ta[:, None] + (tb - ta)[:, None] * (np.arange(sub + 1)[None, :] / sub)
        tg[:, -1] = tb
        flat = tg.ravel()
        l, _ = panel_lo(flat, nodeA(flat, pcs), pcs)
        l = np.append(l, 0.0).reshape(n, sub + 1)[:, :sub]   # drop bogus inter-block panels
        return l, tg

    n_ref = 0
    for pcs in (1, 2):
        idx = bad[piece_of[bad] == pcs]
        ta = t[idx]; tb = t[idx + 1]; owner = idx.copy()
        for level in range(3):
            if len(ta) == 0: break
            sub = 32
            l, tg = refine(ta, tb, pcs, sub)
            n_ref += l.size
            fails = l <= need
            # panel bound = min over its subpanels; failing subpanels refined next level
            okmin = np.where(fails, np.inf, l).min(axis=1)
            # accumulate: new bound for owner = min(over its ok subpanels, later refinements)
            np.minimum.at(lo_ref, owner, okmin) if False else None
            for o, m in zip(owner, okmin):
                refined_min[o] = min(refined_min.get(o, np.inf), m)
            fr, fc = np.nonzero(fails)
            if level == 2:
                for o, r_, c_ in zip(owner[fr], fr, fc):
                    refined_min[o] = min(refined_min.get(o, np.inf), l[r_, c_])
                break
            ta = tg[fr, fc]; tb = tg[fr, fc + 1]; owner = owner[fr]
    for o, m in refined_min.items():
        lo[o] = max(lo[o], m)
    print(f"[floor] refined {len(bad)} panels into {n_ref} subpanels  ({time.time()-t_start:.1f}s)")
    t0 = t[:-1]; t1 = t[1:]
    i_min = int(np.argmin(lo))
    floor_noE = float(lo[i_min])
    floor_lo = floor_noE + E_lo_f - 1e-13 - 64 * U
    print(f"[floor] worst panel t in [{t0[i_min]:.9f},{t1[i_min]:.9f}]; node eps {eps_A:.2e}; chord loss per panel <= {max(M2A_1,M2A_2)*h*h/8:.2e} (smooth part)")
    print(f"[floor] certified inf F >= {floor_lo:.15f}")
    tgt_f = Fraction(floor_lo)
    margin = float(tgt_f - target)
    print(f"[result] floor_lo - target = {margin:.3e}; target = {float(target):.12f}; SOTA = {float(sota):.12f}")
    print(f"[time] {time.time()-t_start:.1f}s")
    if not (tgt_f > target):
        fail("certified floor does not exceed target")
    print("PASS: C_82a >= %s = %.12f > SOTA %.12f" % (target, float(target), float(sota)))
    sys.exit(0)


if __name__ == '__main__':
    main()
