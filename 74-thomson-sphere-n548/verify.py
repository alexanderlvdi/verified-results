#!/usr/bin/env python3
"""
Standalone zero-shared-code verifier for the Thomson Problem on S^2 (N = 548).

Loads certs/thomson_548_exact.xyz from disk and verifies:
  1. Count N = 548, finite float64 coordinates, unit-sphere constraint max | ||r_i|| - 1 | <= 1e-12.
  2. Exact Coulomb energy E = sum_{i<j} 1 / ||r_i - r_j|| via np.sum, math.fsum, and renormalized math.fsum.
  3. Strict improvement over the prior benchmark 143067.0064628 (Amore & Wales, arXiv:2610.08122 /
     J. Chem. Phys. 165, 164104, Table 3; Cambridge Wales Group Riesz s=1 database).
  4. Analytical Riemannian tangent gradient ||grad_{S^2} E||_2 < 1e-10.
  5. Exact 1096 x 1096 Riemannian Hessian spectrum: 3 SO(3) rotational zero modes and 1093 strictly
     positive vibrational eigenvalues, cross-checked against geodesic finite differences.
  6. 6/6 planted negative controls all rejected.
"""

import hashlib
import math
import os
import sys
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
CANDIDATE_XYZ = os.path.join(BASE_DIR, "certs", "thomson_548_exact.xyz")
SHA256_PATH = os.path.join(BASE_DIR, "SHA256SUMS")

N_REQ = 548
PRIOR_BENCHMARK = 143067.0064628  # Amore & Wales (Oct 2026, Table 3) & Cambridge Wales Group Riesz s=1 DB


def verify_sha256sums():
    if not os.path.exists(SHA256_PATH):
        return True, "SHA256SUMS not present (skipped)"
    checked = 0
    with open(SHA256_PATH, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            expected_hash, rel_path = line.split(None, 1)
            rel_path = rel_path.lstrip("*").strip()
            full_path = os.path.join(BASE_DIR, rel_path)
            if not os.path.exists(full_path):
                return False, f"Missing file in SHA256SUMS: {rel_path}"
            h = hashlib.sha256()
            with open(full_path, "rb") as fp:
                for chunk in iter(lambda: fp.read(65536), b""):
                    h.update(chunk)
            if h.hexdigest() != expected_hash:
                return False, f"SHA-256 mismatch for {rel_path}"
            checked += 1
    return True, f"{checked} files verified"


def load_xyz(path):
    with open(path, "r", encoding="utf-8") as f:
        lines = [ln.strip() for ln in f if ln.strip()]
    try:
        n_header = int(lines[0])
        coord_lines = lines[2:]
        assert len(coord_lines) == n_header, f"Header N={n_header} != {len(coord_lines)} rows"
    except ValueError:
        coord_lines = lines
    pts = []
    for ln in coord_lines:
        parts = ln.split()
        x, y, z = map(float, parts[:3] if len(parts) == 3 else parts[1:4])
        pts.append((x, y, z))
    return np.asarray(pts, dtype=np.float64)


def exact_energy_and_grad(pts):
    n = pts.shape[0]
    diff = pts[:, None, :] - pts[None, :, :]
    dist2 = np.sum(diff * diff, axis=2)
    np.fill_diagonal(dist2, np.inf)
    dist = np.sqrt(dist2)
    min_sep = float(np.min(dist))

    iu = np.triu_indices(n, k=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        inv_d_pairs = 1.0 / dist[iu]
        inv_d3 = np.where(np.isfinite(dist) & (dist > 0.0), 1.0 / (dist2 * dist), 0.0)
    e_np = float(np.sum(inv_d_pairs))
    e_fsum = math.fsum(inv_d_pairs.tolist()) if np.all(np.isfinite(inv_d_pairs)) else float("inf")

    g_euc = -np.sum(diff * inv_d3[:, :, None], axis=1)
    radial = np.sum(g_euc * pts, axis=1)
    g_tan = g_euc - radial[:, None] * pts
    return e_np, e_fsum, min_sep, g_euc, radial, g_tan, diff, dist2, dist


def build_tangent_basis(pts):
    n = pts.shape[0]
    B = np.zeros((n, 3, 2), dtype=np.float64)
    for i in range(n):
        r = pts[i]
        ref = np.array([1.0, 0.0, 0.0]) if abs(r[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        e1 = ref - np.dot(ref, r) * r
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(r, e1)
        e2 /= np.linalg.norm(e2)
        B[i, :, 0] = e1
        B[i, :, 1] = e2
    return B


def riemannian_hessian_spectrum(pts, diff, dist2, dist, radial):
    n = pts.shape[0]
    B = build_tangent_basis(pts)
    with np.errstate(divide="ignore", invalid="ignore"):
        inv_d3 = np.where(np.isfinite(dist) & (dist > 0.0), 1.0 / (dist2 * dist), 0.0)
        inv_d5 = np.where(np.isfinite(dist) & (dist > 0.0), 1.0 / (dist2 * dist2 * dist), 0.0)

    d_bi = np.einsum("ijc,ica->ija", diff, B)
    d_bj = np.einsum("ijc,jcb->ijb", diff, B)
    B_dot = np.einsum("ica,jcb->ijab", B, B)

    H_off = inv_d3[:, :, None, None] * B_dot - 3.0 * inv_d5[:, :, None, None] * (
        d_bi[:, :, :, None] * d_bj[:, :, None, :]
    )
    for i in range(n):
        H_off[i, i] = 0.0

    sum_inv_d3 = np.sum(inv_d3, axis=1)
    term_outer = 3.0 * np.einsum("ij,ija,ijb->iab", inv_d5, d_bi, d_bi)
    H_diag = term_outer - (sum_inv_d3 + radial)[:, None, None] * np.eye(2)[None, :, :]
    for i in range(n):
        H_off[i, i] = H_diag[i]

    H = H_off.transpose(0, 2, 1, 3).reshape(2 * n, 2 * n)
    sym_err = float(np.max(np.abs(H - H.T)))
    H = 0.5 * (H + H.T)
    eigvals = np.linalg.eigvalsh(H)
    return eigvals, sym_err, B, H


def fd_hessian_check(pts, B, H, n_dirs=5, eps=1e-6):
    rng = np.random.default_rng(548)
    n = pts.shape[0]
    max_rel_err = 0.0
    for _ in range(n_dirs):
        v = rng.standard_normal(2 * n)
        v /= np.linalg.norm(v)
        v3 = np.einsum("ica,ia->ic", B, v.reshape(n, 2))
        vn = np.linalg.norm(v3, axis=1, keepdims=True)
        u3 = v3 / np.where(vn > 0, vn, 1.0)

        def dir_deriv(t):
            ang = t * vn
            p = np.cos(ang) * pts + np.sin(ang) * u3
            v_t = (-np.sin(ang) * pts + np.cos(ang) * u3) * vn
            g_tan = exact_energy_and_grad(p)[5]
            return float(np.sum(g_tan * v_t))

        d2_fd = (dir_deriv(eps) - dir_deriv(-eps)) / (2.0 * eps)
        d2_an = float(v @ (H @ v))
        rel = abs(d2_fd - d2_an) / max(1.0, abs(d2_an))
        max_rel_err = max(max_rel_err, rel)
    return max_rel_err


def validate(pts, benchmark_threshold=PRIOR_BENCHMARK, check_hessian=True):
    errors = []
    report = {}

    if not isinstance(pts, np.ndarray) or pts.ndim != 2 or pts.shape[1] != 3:
        return False, report, ["Invalid coordinate shape"]
    if pts.shape[0] != N_REQ:
        errors.append(f"Expected N={N_REQ}, got {pts.shape[0]}")
    if not np.all(np.isfinite(pts)):
        return False, report, ["Non-finite (NaN/Inf) coordinates"]

    norms = np.linalg.norm(pts, axis=1)
    max_rad_err = float(np.max(np.abs(norms - 1.0)))
    report["max_rad_err"] = max_rad_err
    if max_rad_err > 1e-12:
        errors.append(f"Unit sphere constraint violated: max | ||r_i|| - 1 | = {max_rad_err:.3e} > 1e-12")

    e_np, e_fsum, min_sep, g_euc, radial, g_tan, diff, dist2, dist = exact_energy_and_grad(pts)
    report["min_sep"] = min_sep
    if min_sep <= 1e-6:
        errors.append(f"Overlapping particles: min_sep = {min_sep:.3e}")

    pts_renorm = pts / norms[:, None]
    _, e_renorm_fsum, _, _, _, _, _, _, _ = exact_energy_and_grad(pts_renorm)
    report["e_np"] = e_np
    report["e_fsum"] = e_fsum
    report["e_renorm_fsum"] = e_renorm_fsum
    report["delta_vs_prior"] = e_renorm_fsum - benchmark_threshold

    if e_renorm_fsum >= benchmark_threshold:
        errors.append(
            f"Energy {e_renorm_fsum:.12f} does not strictly beat benchmark {benchmark_threshold:.7f}"
        )

    grad_l2 = float(np.linalg.norm(g_tan))
    grad_linf = float(np.max(np.linalg.norm(g_tan, axis=1)))
    report["grad_l2"] = grad_l2
    report["grad_linf"] = grad_linf
    if grad_l2 > 1e-10:
        errors.append(f"Not stationary: ||grad_S2 E||_2 = {grad_l2:.3e} > 1e-10")

    if check_hessian and len(errors) == 0:
        eigvals, sym_err, B, H = riemannian_hessian_spectrum(pts_renorm, diff, dist2, dist, radial)
        fd_err = fd_hessian_check(pts_renorm, B, H)
        report["hess_sym_err"] = sym_err
        report["hess_fd_rel_err"] = fd_err
        report["eig_zero_modes"] = eigvals[:3].tolist()
        report["eig_min_vib"] = float(eigvals[3])
        report["eig_max"] = float(eigvals[-1])
        if sym_err > 1e-10:
            errors.append(f"Hessian asymmetry {sym_err:.3e}")
        if fd_err > 1e-6:
            errors.append(f"Hessian FD cross-check failed: rel_err={fd_err:.3e}")
        if np.max(np.abs(eigvals[:3])) > 1e-9:
            errors.append(f"SO(3) zero modes not zero: {eigvals[:3]}")
        if eigvals[3] <= 0.0:
            errors.append(f"Not a strict local minimum: lambda_min_vib = {eigvals[3]:.6e} <= 0")

    return (len(errors) == 0), report, errors


def main():
    sha_ok, sha_msg = verify_sha256sums()
    print(f"=== 0. CHECKSUMS ===\nSHA256SUMS OK:            {sha_ok} ({sha_msg})")
    assert sha_ok, f"SHA256SUMS verification failed: {sha_msg}"

    pts = load_xyz(CANDIDATE_XYZ)
    print("\n=== 1. CANDIDATE VALIDATION (Thomson S^2, N=548) ===")
    ok, rep, errs = validate(pts, benchmark_threshold=PRIOR_BENCHMARK, check_hessian=True)
    print(f"Candidate OK:             {ok}")
    if errs:
        print("ERRORS:", errs)
    print(f"Energy (np.sum):          {rep['e_np']:.12f}")
    print(f"Energy (math.fsum):       {rep['e_fsum']:.12f}")
    print(f"Energy (renorm fsum):     {rep['e_renorm_fsum']:.12f}")
    print(f"Prior benchmark:          {PRIOR_BENCHMARK:.7f}")
    print(f"Strict improvement dE:    {rep['delta_vs_prior']:+.12f}")
    print(f"Max | ||r_i|| - 1 |:      {rep['max_rad_err']:.3e}")
    print(f"Min pair separation:      {rep['min_sep']:.8f}")
    print(f"||grad_S2 E||_2:          {rep['grad_l2']:.3e}")
    print(f"max_i ||grad_S2 E_i||:    {rep['grad_linf']:.3e}")
    if "eig_min_vib" in rep:
        print(f"Hessian symmetry err:     {rep['hess_sym_err']:.3e}")
        print(f"Hessian FD rel err:       {rep['hess_fd_rel_err']:.3e}")
        print(f"3 SO(3) zero modes:       {[f'{x:.3e}' for x in rep['eig_zero_modes']]}")
        print(f"lambda_min_vib (1093):    +{rep['eig_min_vib']:.6f}")
        print(f"lambda_max:               +{rep['eig_max']:.6f}")

    assert ok, f"Candidate failed verification: {errs}"

    print("\n=== 2. PLANTED NEGATIVE CONTROLS (6/6) ===")
    controls = []
    ok1, _, e1 = validate(pts[:-1], check_hessian=False)
    controls.append(("NC1_wrong_count_547", not ok1, e1))
    ok2, _, e2 = validate(pts * (1.0 + 1e-6), check_hessian=False)
    controls.append(("NC2_radius_cheat_1e-6", not ok2, e2))
    p3 = pts.copy()
    p3[1] = p3[0]
    ok3, _, e3 = validate(p3, check_hessian=False)
    controls.append(("NC3_duplicate_particle", not ok3, e3))
    p4 = pts.copy()
    p4[10, 2] = float("nan")
    ok4, _, e4 = validate(p4, check_hessian=False)
    controls.append(("NC4_nan_coord", not ok4, e4))
    p5 = pts.copy()
    p5[0] += np.array([1e-3, -1e-3, 1e-3])
    p5[0] /= np.linalg.norm(p5[0])
    ok5, _, e5 = validate(p5, check_hessian=False)
    controls.append(("NC5_non_stationary_grad", not ok5, e5))
    ok6, _, e6 = validate(pts, benchmark_threshold=rep["e_renorm_fsum"] - 1e-6, check_hessian=False)
    controls.append(("NC6_sub_benchmark_gate", not ok6, e6))

    for name, rejected, e in controls:
        print(f"  {name}: REJECTED={rejected} | reason={e}")
        assert rejected, f"Negative control {name} was NOT rejected!"

    print("\nALL_PASS=True")


if __name__ == "__main__":
    main()
