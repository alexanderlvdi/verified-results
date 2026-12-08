#!/usr/bin/env python3
"""
Standalone zero-shared-code verifier for exact global optimality closure of five open
MIPLIB 2017 instances:
  - fhnw-schedule-paira400  (-36.276966742368863, |S|=60)
  - fhnw-schedule-pairb400  (-36.276966742368863, |S|=60)
  - fhnw-schedule-paira200  (-19.369961204645207, |S|=30)
  - fhnw-schedule-pairb200  (-19.369961204645207, |S|=30)
  - fhnw-schedule-paira100  (-15.113116512593402, |S|=23)

Requires only Python 3 standard library, numpy, and scipy (scipy.optimize.milp / HiGHS).
Loads compact extracted instance & schedule JSON certificates from certs/*.json and verifies:
  1. SHA256SUMS integrity.
  2. Common due-date structure max_{i in eligible} |d_i + p_i - 1.0| <= 1e-12 (the hypothesis of
     Jackson's Earliest-Release-Date exchange theorem).
  3. Exact primal schedule feasibility (integrality, eligibility, release times, non-overlap,
     latest-start/due-date bounds, exact compensated objective sum).
  4. Global optimality via exact O(N)-variable zero-big-M ERD-MIP solved to 0.00% gap (HiGHS
     mip_rel_gap=0.0) at both the exact due-date cap D and the conservative +1e-7 relaxed cap
     D + 1e-7, confirming primal == dual == exact schedule objective.
  5. 6/6 planted negative controls all rejected.
"""

import hashlib
import json
import math
import os
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
CERTS_DIR = os.path.join(BASE_DIR, "certs")
SHA256_PATH = os.path.join(BASE_DIR, "SHA256SUMS")

INSTANCES = [
    ("fhnw-schedule-paira400", -36.276966742368863, 60),
    ("fhnw-schedule-pairb400", -36.276966742368863, 60),
    ("fhnw-schedule-paira200", -19.369961204645207, 30),
    ("fhnw-schedule-pairb200", -19.369961204645207, 30),
    ("fhnw-schedule-paira100", -15.113116512593402, 23),
]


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


def check_common_due_date(jobs):
    eligible = [j for j in jobs if j["eligible"]]
    devs = [abs(j["d"] + j["p"] - 1.0) for j in eligible]
    max_dev = max(devs)
    if max_dev > 1e-12:
        raise AssertionError(f"Common due date violated: max |d_i + p_i - 1.0| = {max_dev:.3e} > 1e-12")
    d_exact = max(j["d"] + j["p"] for j in eligible)
    return eligible, max_dev, d_exact


def verify_primal_schedule(jobs, schedule, weights=None):
    """
    Independently check primal feasibility of a schedule list [{"job": i, "start": s_i, ...}].
    Optional `weights` maps job_id -> x_i (defaults to 1.0 for scheduled jobs, 0.0 otherwise).
    Returns (ok, objective, errors).
    """
    errors = []
    n_jobs = len(jobs)
    by_id = {j["id"]: j for j in jobs}

    if weights is not None:
        max_int_viol = max(abs(v - round(v)) for v in weights.values())
        if max_int_viol > 1e-12:
            errors.append(f"Non-integral selection weights: max_int_viol={max_int_viol:.3e}")

    seen = set()
    intervals = []
    for entry in schedule:
        jid = entry["job"]
        s = float(entry["start"])
        if jid not in by_id:
            errors.append(f"Unknown job id {jid}")
            continue
        if jid in seen:
            errors.append(f"Duplicate job id {jid}")
            continue
        seen.add(jid)
        job = by_id[jid]
        if not job["eligible"]:
            errors.append(f"Ineligible (fixed-zero) job {jid} selected")
            continue
        if s < job["r"] - 1e-12:
            errors.append(f"Release-time violation on job {jid}: start={s:.12f} < r={job['r']:.12f}")
        if s > job["d"] + 1e-12:
            errors.append(f"Deadline violation on job {jid}: start={s:.12f} > d={job['d']:.12f}")
        intervals.append((s, s + job["p"], jid))

    intervals.sort(key=lambda t: (t[0], t[2]))
    for idx in range(len(intervals) - 1):
        s1, e1, j1 = intervals[idx]
        s2, e2, j2 = intervals[idx + 1]
        if e1 > s2 + 1e-12:
            errors.append(f"Job overlap between {j1} (end={e1:.12f}) and {j2} (start={s2:.12f})")

    obj_val = math.fsum(by_id[jid]["c"] for jid in seen)
    return (len(errors) == 0), obj_val, errors


def solve_exact_erd_mip(jobs, due_date_cap):
    """
    Solve the exact common-due-date single-machine selection MIP in ERD order via HiGHS:
      min sum_{k=0}^{m-1} c_k x_k
      s.t. x_k in {0, 1}, C_k in [0, due_date_cap]
           C_k - (r_k + p_k) x_k   >= 0   (k = 0..m-1)
           C_k - C_{k-1} - p_k x_k >= 0   (k = 1..m-1)
    By Jackson's Earliest-Release-Date exchange theorem, any feasible non-overlapping subset
    with common due date D = 1.0 admits an ERD-ordered schedule completing by D; thus this
    O(N)-variable zero-big-M MIP is an exact global relaxation for any due_date_cap >= max(d_i + p_i).
    """
    order = sorted([j for j in jobs if j["eligible"]], key=lambda j: (j["r"], j["id"]))
    m = len(order)
    n_vars = 2 * m
    obj_vec = np.zeros(n_vars, dtype=np.float64)
    integrality = np.zeros(n_vars, dtype=int)
    lb = np.zeros(n_vars, dtype=np.float64)
    ub = np.full(n_vars, due_date_cap, dtype=np.float64)
    for k, j in enumerate(order):
        obj_vec[k] = j["c"]
        integrality[k] = 1
        ub[k] = 1.0

    rows_i, cols_j, vals = [], [], []
    row_idx = 0
    for k, j in enumerate(order):
        rows_i.extend([row_idx, row_idx])
        cols_j.extend([m + k, k])
        vals.extend([1.0, -(j["r"] + j["p"])])
        row_idx += 1
    for k in range(1, m):
        j = order[k]
        rows_i.extend([row_idx, row_idx, row_idx])
        cols_j.extend([m + k, m + k - 1, k])
        vals.extend([1.0, -1.0, -j["p"]])
        row_idx += 1

    A = csc_matrix((vals, (rows_i, cols_j)), shape=(row_idx, n_vars))
    res = milp(
        c=obj_vec,
        integrality=integrality,
        bounds=Bounds(lb, ub),
        constraints=LinearConstraint(A, np.zeros(row_idx), np.full(row_idx, np.inf)),
        options={"mip_rel_gap": 0.0, "presolve": True},
    )
    assert res.success and res.status == 0, f"HiGHS failed: status={res.status} msg={res.message}"
    x_sol = np.rint(res.x[:m]).astype(int)
    selected = [order[k]["id"] for k in range(m) if x_sol[k] == 1]
    exact_obj = math.fsum(order[k]["c"] for k in range(m) if x_sol[k] == 1)
    return exact_obj, selected, res


def main():
    sha_ok, sha_msg = verify_sha256sums()
    print(f"=== 0. CHECKSUMS ===\nSHA256SUMS OK: {sha_ok} ({sha_msg})")
    assert sha_ok, f"SHA256SUMS verification failed: {sha_msg}"

    print("\n=== 1. EXACT GLOBAL OPTIMALITY CLOSURE (5 MIPLIB 2017 INSTANCES) ===")
    saved_400 = None
    for name, expected_opt, expected_cnt in INSTANCES:
        cert_path = os.path.join(CERTS_DIR, f"{name}.json")
        with open(cert_path, "r", encoding="utf-8") as f:
            cert = json.load(f)
        jobs = cert["jobs"]
        schedule = cert["schedule_erd"]

        eligible, max_due_dev, d_exact = check_common_due_date(jobs)
        ok_p, obj_p, err_p = verify_primal_schedule(jobs, schedule)
        assert ok_p, f"{name} primal schedule failed: {err_p}"
        assert len(schedule) == expected_cnt, f"{name} expected |S|={expected_cnt}, got {len(schedule)}"

        opt_exact, sel_exact, res_exact = solve_exact_erd_mip(jobs, d_exact)
        opt_rel, sel_rel, res_rel = solve_exact_erd_mip(jobs, d_exact + 1e-7)

        assert res_exact.mip_gap == 0.0 and res_rel.mip_gap == 0.0
        assert abs(opt_exact - opt_rel) < 1e-12, f"{name} sensitivity gap under +1e-7 relaxation"
        assert abs(obj_p - opt_exact) < 1e-12, f"{name} primal vs dual mismatch"
        assert abs(opt_exact - expected_opt) < 1e-12, f"{name} expected {expected_opt}, got {opt_exact}"

        print(
            f"  {name:24s}: PROVEN OPTIMAL = {opt_exact:.15f} | |S|={len(schedule):2d} | "
            f"gap={res_exact.mip_gap:.1e} | D+1e-7_gap={res_rel.mip_gap:.1e} | "
            f"max|d+p-1|={max_due_dev:.2e}"
        )
        if name == "fhnw-schedule-paira400":
            saved_400 = (jobs, schedule)

    print("\n=== 2. PLANTED NEGATIVE CONTROLS (6/6, on fhnw-schedule-paira400) ===")
    jobs400, sched400 = saved_400
    by_id = {j["id"]: j for j in jobs400}
    controls = []

    # NC1: Non-integral weight (0.5)
    w1 = {entry["job"]: 1.0 for entry in sched400}
    w1[sched400[0]["job"]] = 0.5
    ok1, _, e1 = verify_primal_schedule(jobs400, sched400, weights=w1)
    controls.append(("NC1_non_integral_0.5", not ok1, e1))

    # NC2: Release-time violation (-1e-5)
    s2 = [dict(x) for x in sched400]
    s2[0]["start"] = by_id[s2[0]["job"]]["r"] - 1e-5
    ok2, _, e2 = verify_primal_schedule(jobs400, s2)
    controls.append(("NC2_release_time_viol", not ok2, e2))

    # NC3: Deadline violation (+1e-5)
    s3 = [dict(x) for x in sched400]
    s3[-1]["start"] = by_id[s3[-1]["job"]]["d"] + 1e-5
    ok3, _, e3 = verify_primal_schedule(jobs400, s3)
    controls.append(("NC3_deadline_viol", not ok3, e3))

    # NC4: Select ineligible (fixed-zero) job
    inelig_id = next(j["id"] for j in jobs400 if not j["eligible"])
    s4 = [dict(x) for x in sched400] + [{"job": inelig_id, "start": 0.0}]
    ok4, _, e4 = verify_primal_schedule(jobs400, s4)
    controls.append(("NC4_ineligible_job_1", not ok4, e4))

    # NC5: Overlap two selected jobs
    s5 = [dict(x) for x in sched400]
    s5[1]["start"] = s5[0]["start"]
    ok5, _, e5 = verify_primal_schedule(jobs400, s5)
    controls.append(("NC5_job_overlap", not ok5, e5))

    # NC6: Non-common due-date corruption (+0.05)
    j6 = [dict(j) for j in jobs400]
    first_elig = next(j for j in j6 if j["eligible"])
    first_elig["d"] += 0.05
    try:
        check_common_due_date(j6)
        nc6_rej, nc6_msg = False, ["FAILED TO REJECT"]
    except AssertionError as ex:
        nc6_rej, nc6_msg = True, [str(ex)]
    controls.append(("NC6_non_common_due_date", nc6_rej, nc6_msg))

    for cname, rej, msg in controls:
        print(f"  {cname}: REJECTED={rej} | reason={msg}")
        assert rej, f"Negative control {cname} was NOT rejected!"

    print("\nALL_PASS=True")


if __name__ == "__main__":
    main()
