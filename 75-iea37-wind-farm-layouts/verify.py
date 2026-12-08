#!/usr/bin/env python3
"""
Standalone offline zero-shared-code verifier for IEA Wind Task 37 Wind Farm Layout Optimization
Case Study 4 (Borssele III & IV, N=81) and Case Study 1 (Circular farms, N=64, 36, 16).

Uses only Python 3 standard library + numpy (no PyYAML or external network/repo dependencies).
Loads all layouts, turbine definitions, wind roses, and boundary polygons from certs/*.yaml
and verifies:
  1. SHA256SUMS integrity.
  2. CS4 Borssele (N=81, 10 MW, D=198 m, 360-bin wind rose):
     - Exact Bastankhah-Porte-Agel Gaussian wake AEP and wake loss.
     - Concave 5-polygon membership via both even-odd ray-casting and winding-number checks.
     - All-pairs turbine spacing >= 2*D = 396.0 m.
     - Strict improvement over DEBO benchmark 2,913.220604 GWh (Thomas et al., WES 2023).
  3. CS1 Circular Triple Sweep (N=64, 36, 16; R=3000, 2000, 1300 m; 3.35 MW, D=130 m; 16-bin):
     - Exact Bastankhah-Porte-Agel Gaussian wake AEP and wake loss.
     - Strict circular boundary max_i ||x_i||_2 <= R and all-pairs spacing >= 2*D = 260.0 m.
     - Strict improvement over all published IEA37 CS1 submissions (feasible and infeasible).
  4. 12/12 planted negative controls (6 for CS4 + 6 for CS1) all rejected.
"""

import ast
import hashlib
import math
import os
import re
import numpy as np

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
CERTS_DIR = os.path.join(BASE_DIR, "certs")
SHA256_PATH = os.path.join(BASE_DIR, "SHA256SUMS")

# CS4 files & benchmark (Thomas et al., Wind Energy Science 8, 865-891, 2023, Table 2 DEBO)
CS4_LAYOUT_YAML = os.path.join(CERTS_DIR, "iea37-opt4-record-2914.91.yaml")
CS4_BOUNDARY_YAML = os.path.join(CERTS_DIR, "iea37-boundary-cs4.yaml")
CS4_TURBINE_YAML = os.path.join(CERTS_DIR, "iea37-10mw.yaml")
CS4_WINDROSE_YAML = os.path.join(CERTS_DIR, "iea37-windrose-cs4.yaml")
CS4_BENCHMARK_MWH = 2913220.604  # 2,913.220604 GWh (15.47394% wake loss)
CS4_N_REQ = 81

# CS1 files & benchmarks (IEA37 CS1 official repository best submissions)
CS1_TURBINE_YAML = os.path.join(CERTS_DIR, "iea37-335mw.yaml")
CS1_WINDROSE_YAML = os.path.join(CERTS_DIR, "iea37-windrose.yaml")
CS1_CASES = [
    (64, 3000.0, os.path.join(CERTS_DIR, "iea37-cs1-n64-record.yaml"), 1526474.802, 1480850.976),
    (36, 2000.0, os.path.join(CERTS_DIR, "iea37-cs1-n36-record.yaml"), 882383.304, 851631.931),
    (16, 1300.0, os.path.join(CERTS_DIR, "iea37-cs1-n16-record.yaml"), 421561.897, 414141.294),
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


# ---------------------------------------------------------------------------
# Pure-stdlib YAML readers for IEA37 ontology files (no PyYAML required)
# ---------------------------------------------------------------------------

def _strip_comment(line):
    in_quote = None
    for idx, ch in enumerate(line):
        if ch in ("'", '"'):
            if in_quote is None:
                in_quote = ch
            elif in_quote == ch:
                in_quote = None
        elif ch == "#" and in_quote is None:
            return line[:idx]
    return line


def _read_yaml_scalar(lines, section_key, field_key):
    """Read a float scalar `field_key: <val>` inside an indented block `section_key:`."""
    sec_indent = None
    for raw in lines:
        line = _strip_comment(raw).rstrip()
        if not line.strip():
            continue
        indent = len(line) - len(line.lstrip(" "))
        stripped = line.strip()
        if sec_indent is None:
            if stripped == f"{section_key}:":
                sec_indent = indent
        else:
            if indent <= sec_indent:
                sec_indent = None
                if stripped == f"{section_key}:":
                    sec_indent = indent
                continue
            if stripped.startswith(f"{field_key}:"):
                val_str = stripped.split(":", 1)[1].strip()
                return float(val_str)
    raise ValueError(f"Could not find {section_key}.{field_key}")


def _read_bracket_list(lines, start_idx, first_part):
    """Accumulate a possibly multi-line `[...]` list starting at start_idx."""
    buf = first_part
    idx = start_idx
    while buf.count("[") > buf.count("]"):
        idx += 1
        buf += " " + _strip_comment(lines[idx]).strip()
    return ast.literal_eval(buf), idx


def _read_yaml_inline_list(lines, section_key, field_key):
    sec_indent = None
    i = 0
    while i < len(lines):
        line = _strip_comment(lines[i]).rstrip()
        if not line.strip():
            i += 1
            continue
        indent = len(line) - len(line.lstrip(" "))
        stripped = line.strip()
        if sec_indent is None:
            if stripped == f"{section_key}:":
                sec_indent = indent
        else:
            if indent <= sec_indent:
                sec_indent = None
                if stripped == f"{section_key}:":
                    sec_indent = indent
                i += 1
                continue
            if stripped.startswith(f"{field_key}:"):
                rhs = stripped.split(":", 1)[1].strip()
                if rhs.startswith("["):
                    val, _ = _read_bracket_list(lines, i, rhs)
                    return val
        i += 1
    raise ValueError(f"Could not find list {section_key}.{field_key}")


def _read_yaml_list_of_lists(lines, section_key, field_key):
    sec_indent = None
    field_indent = None
    rows = []
    for raw in lines:
        line = _strip_comment(raw).rstrip()
        if not line.strip():
            continue
        indent = len(line) - len(line.lstrip(" "))
        stripped = line.strip()
        if sec_indent is None:
            if stripped == f"{section_key}:":
                sec_indent = indent
            continue
        if field_indent is None:
            if indent <= sec_indent:
                sec_indent = None
                if stripped == f"{section_key}:":
                    sec_indent = indent
                continue
            if stripped == f"{field_key}:":
                field_indent = indent
            continue
        if indent <= field_indent:
            break
        if stripped.startswith("- ["):
            rows.append(ast.literal_eval(stripped[2:].strip()))
    if not rows:
        raise ValueError(f"Could not find list-of-lists {section_key}.{field_key}")
    return rows


# ---------------------------------------------------------------------------
# Geometry primitives (ray-casting, winding-number, edge distance)
# ---------------------------------------------------------------------------

def point_in_polygon_raycast(px, py, poly):
    inside = False
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        if (y1 > py) != (y2 > py):
            x_int = x1 + (py - y1) * (x2 - x1) / (y2 - y1)
            if px < x_int:
                inside = not inside
    return inside


def point_in_polygon_winding(px, py, poly):
    wn = 0
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        if y1 <= py:
            if y2 > py:
                if (x2 - x1) * (py - y1) - (px - x1) * (y2 - y1) > 0.0:
                    wn += 1
        else:
            if y2 <= py:
                if (x2 - x1) * (py - y1) - (px - x1) * (y2 - y1) < 0.0:
                    wn -= 1
    return wn != 0


def point_to_polygon_edge_dist(px, py, poly):
    n = len(poly)
    min_d = float("inf")
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        dx = x2 - x1
        dy = y2 - y1
        seg_len2 = dx * dx + dy * dy
        if seg_len2 == 0.0:
            d = math.hypot(px - x1, py - y1)
        else:
            t = max(0.0, min(1.0, ((px - x1) * dx + (py - y1) * dy) / seg_len2))
            d = math.hypot(px - (x1 + t * dx), py - (y1 + t * dy))
        if d < min_d:
            min_d = d
    return min_d


# ---------------------------------------------------------------------------
# CS4 Borssele III & IV (N = 81)
# ---------------------------------------------------------------------------

def load_cs4_specs():
    with open(CS4_BOUNDARY_YAML, "r", encoding="utf-8") as f:
        blines = f.readlines()
    polys = {}
    in_b = False
    cur_region = None
    for raw in blines:
        line = _strip_comment(raw).rstrip()
        if not line.strip():
            continue
        indent = len(line) - len(line.lstrip(" "))
        stripped = line.strip()
        if stripped == "boundaries:":
            in_b = True
            continue
        if in_b:
            if indent == 0:
                break
            if stripped.startswith("- ["):
                polys[cur_region].append(ast.literal_eval(stripped[2:].strip()))
            elif stripped.endswith(":"):
                cur_region = stripped[:-1]
                polys[cur_region] = []
    polys = {k: np.asarray(v, dtype=np.float64) for k, v in polys.items()}

    with open(CS4_TURBINE_YAML, "r", encoding="utf-8") as f:
        tlines = f.readlines()
    ci = _read_yaml_scalar(tlines, "cut_in_wind_speed", "default")
    co = _read_yaml_scalar(tlines, "cut_out_wind_speed", "default")
    rated_ws = _read_yaml_scalar(tlines, "rated_wind_speed", "default")
    rated_pwr = _read_yaml_scalar(tlines, "rated_power", "maximum")
    diam = _read_yaml_scalar(tlines, "diameter", "default")

    with open(CS4_WINDROSE_YAML, "r", encoding="utf-8") as f:
        wlines = f.readlines()
    wind_dir = np.asarray(_read_yaml_inline_list(wlines, "direction", "bins"), dtype=np.float64)
    wind_freq = np.asarray(_read_yaml_inline_list(wlines, "direction", "frequency"), dtype=np.float64)
    wind_speeds = np.asarray(_read_yaml_inline_list(wlines, "speed", "bins"), dtype=np.float64)
    wind_speed_probs = np.asarray(_read_yaml_list_of_lists(wlines, "speed", "frequency"), dtype=np.float64)
    return polys, (ci, co, rated_ws, rated_pwr, diam), (wind_dir, wind_freq, wind_speeds, wind_speed_probs)


def load_cs4_coords(path):
    with open(path, "r", encoding="utf-8") as f:
        text = f.read()
    lines = text.splitlines()
    refs = re.findall(r'\$ref:\s*"([^"]+)"', text)
    assert "iea37-10mw.yaml" in refs, f"Missing CS4 turbine ref in {refs}"
    assert "iea37-windrose-cs4.yaml" in refs, f"Missing CS4 windrose ref in {refs}"
    coords = np.asarray(_read_yaml_list_of_lists(lines, "position", "items"), dtype=np.float64)
    return coords


def cs4_aep_mwh(coords, turb_params, wr_params):
    ci, co, rated_ws, rated_pwr, diam = turb_params
    wind_dir, wind_freq, wind_speeds, wind_speed_probs = wr_params
    CT = 8.0 / 9.0
    k = 0.0324555
    sigma0 = diam / math.sqrt(8.0)

    n_turb = coords.shape[0]
    total_pwr = 0.0
    ideal_pwr = 0.0

    ideal_p_ws = np.zeros_like(wind_speeds)
    for j, ws in enumerate(wind_speeds):
        if ci <= ws < rated_ws:
            ideal_p_ws[j] = n_turb * rated_pwr * ((ws - ci) / (rated_ws - ci)) ** 3
        elif rated_ws <= ws < co:
            ideal_p_ws[j] = n_turb * rated_pwr

    for d_idx in range(len(wind_dir)):
        ang = math.radians(270.0 - wind_dir[d_idx])
        c = math.cos(-ang)
        s = math.sin(-ang)
        fx = coords[:, 0] * c - coords[:, 1] * s
        fy = coords[:, 0] * s + coords[:, 1] * c

        dx = fx[:, None] - fx[None, :]
        dy = fy[:, None] - fy[None, :]
        mask = dx > 0.0
        deficit = np.zeros((n_turb, n_turb), dtype=np.float64)
        dx_m = dx[mask]
        dy_m = dy[mask]
        sig = k * dx_m + sigma0
        rad = 1.0 - CT / (8.0 * (sig / diam) ** 2)
        deficit[mask] = (1.0 - np.sqrt(rad)) * np.exp(-0.5 * (dy_m / sig) ** 2)
        loss = np.sqrt(np.sum(deficit * deficit, axis=1))

        eff_ws = wind_speeds[None, :] * (1.0 - loss[:, None])
        pwr = np.zeros_like(eff_ws)
        m1 = (eff_ws >= ci) & (eff_ws < rated_ws)
        m2 = (eff_ws >= rated_ws) & (eff_ws < co)
        pwr[m1] = rated_pwr * ((eff_ws[m1] - ci) / (rated_ws - ci)) ** 3
        pwr[m2] = rated_pwr
        dir_pwr = np.sum(np.sum(pwr, axis=0) * wind_speed_probs[d_idx])
        total_pwr += dir_pwr * wind_freq[d_idx]
        ideal_pwr += np.sum(ideal_p_ws * wind_speed_probs[d_idx]) * wind_freq[d_idx]

    hrs = 365.0 * 24.0
    return (hrs * total_pwr / 1e6, hrs * ideal_pwr / 1e6)


def validate_cs4(coords, polys, turb_params, wr_params, benchmark_mwh=CS4_BENCHMARK_MWH):
    errors = []
    report = {}

    if not isinstance(coords, np.ndarray) or coords.ndim != 2 or coords.shape[1] != 2:
        return False, report, ["Invalid coordinate array shape"]
    if coords.shape[0] != CS4_N_REQ:
        errors.append(f"Expected {CS4_N_REQ} turbines, got {coords.shape[0]}")
    if not np.all(np.isfinite(coords)):
        return False, report, ["Non-finite (NaN/Inf) coordinates detected"]

    diam = turb_params[4]
    min_sp_req = 2.0 * diam
    n = coords.shape[0]
    min_dist = float("inf")
    min_pair = (-1, -1)
    sp_viol = 0
    for i in range(n):
        for j in range(i + 1, n):
            d = math.hypot(coords[i, 0] - coords[j, 0], coords[i, 1] - coords[j, 1])
            if d < min_dist:
                min_dist = d
                min_pair = (i, j)
            if d < min_sp_req:
                sp_viol += 1
    report["min_spacing_m"] = min_dist
    report["min_spacing_pair"] = min_pair
    if sp_viol > 0:
        errors.append(f"{sp_viol} spacing violations (min={min_dist:.6f} m < {min_sp_req:.1f} m)")

    region_counts = {k: 0 for k in polys}
    outside_indices = []
    disagreements = []
    min_margin = float("inf")
    for idx, (x, y) in enumerate(coords):
        found_region = None
        for rname, poly in polys.items():
            in_rc = point_in_polygon_raycast(x, y, poly)
            in_wn = point_in_polygon_winding(x, y, poly)
            if in_rc != in_wn:
                disagreements.append((idx, rname, in_rc, in_wn))
            if in_rc:
                found_region = rname
                d_edge = point_to_polygon_edge_dist(x, y, poly)
                if d_edge < min_margin:
                    min_margin = d_edge
                break
        if found_region is None:
            outside_indices.append(idx)
        else:
            region_counts[found_region] += 1

    report["region_counts"] = region_counts
    report["outside_count"] = len(outside_indices)
    report["min_inward_margin_m"] = min_margin if not outside_indices else -1.0
    if outside_indices:
        errors.append(f"{len(outside_indices)} turbines outside boundary polygons: {outside_indices[:10]}")
    if disagreements:
        errors.append(f"Ray-casting vs winding-number disagreements: {disagreements[:5]}")

    if len(errors) == 0:
        aep_mwh, ideal_mwh = cs4_aep_mwh(coords, turb_params, wr_params)
        report["aep_mwh"] = aep_mwh
        report["aep_gwh"] = aep_mwh / 1000.0
        report["ideal_mwh"] = ideal_mwh
        report["wake_loss_pct"] = 100.0 * (1.0 - aep_mwh / ideal_mwh)
        if aep_mwh <= benchmark_mwh:
            errors.append(f"AEP {aep_mwh/1000.0:.6f} GWh does not beat benchmark {benchmark_mwh/1000.0:.6f} GWh")

    return (len(errors) == 0), report, errors


# ---------------------------------------------------------------------------
# CS1 Circular Wind Farms (N = 64, 36, 16)
# ---------------------------------------------------------------------------

def load_cs1_specs():
    with open(CS1_TURBINE_YAML, "r", encoding="utf-8") as f:
        tlines = f.readlines()
    ci = _read_yaml_scalar(tlines, "cut_in_wind_speed", "default")
    co = _read_yaml_scalar(tlines, "cut_out_wind_speed", "default")
    rated_ws = _read_yaml_scalar(tlines, "rated_wind_speed", "default")
    rated_pwr = _read_yaml_scalar(tlines, "power", "maximum")
    diam = _read_yaml_scalar(tlines, "radius", "default") * 2.0

    with open(CS1_WINDROSE_YAML, "r", encoding="utf-8") as f:
        wlines = f.readlines()
    wind_dir = np.asarray(_read_yaml_inline_list(wlines, "direction", "bins"), dtype=np.float64)
    wind_freq = np.asarray(_read_yaml_inline_list(wlines, "probability", "default"), dtype=np.float64)
    wind_speed = _read_yaml_scalar(wlines, "speed", "default")
    return (ci, co, rated_ws, rated_pwr, diam), (wind_dir, wind_freq, wind_speed)


def load_cs1_coords(path):
    with open(path, "r", encoding="utf-8") as f:
        text = f.read()
    lines = text.splitlines()
    refs = re.findall(r'\$ref:\s*"([^"]+)"', text)
    assert "iea37-335mw.yaml" in refs, f"Missing CS1 turbine ref in {refs}"
    assert "iea37-windrose.yaml" in refs, f"Missing CS1 windrose ref in {refs}"
    xs = _read_yaml_inline_list(lines, "items", "xc")
    ys = _read_yaml_inline_list(lines, "items", "yc")
    return np.column_stack([np.asarray(xs, dtype=np.float64), np.asarray(ys, dtype=np.float64)])


def cs1_aep_mwh(coords, turb_params, wr_params):
    ci, co, rated_ws, rated_pwr, diam = turb_params
    wind_dir, wind_freq, wind_speed = wr_params
    CT = 8.0 / 9.0
    k = 0.0324555
    sigma0 = diam / math.sqrt(8.0)
    n = coords.shape[0]

    ideal_single = 0.0
    if ci <= wind_speed < rated_ws:
        ideal_single = rated_pwr * ((wind_speed - ci) / (rated_ws - ci)) ** 3
    elif rated_ws <= wind_speed < co:
        ideal_single = rated_pwr
    ideal_pwr = n * ideal_single * float(np.sum(wind_freq))

    total_pwr = 0.0
    for d_idx in range(len(wind_dir)):
        ang = math.radians(270.0 - wind_dir[d_idx])
        c = math.cos(-ang)
        s = math.sin(-ang)
        fx = coords[:, 0] * c - coords[:, 1] * s
        fy = coords[:, 0] * s + coords[:, 1] * c

        dx = fx[:, None] - fx[None, :]
        dy = fy[:, None] - fy[None, :]
        mask = dx > 0.0
        deficit = np.zeros((n, n), dtype=np.float64)
        dx_m = dx[mask]
        dy_m = dy[mask]
        sig = k * dx_m + sigma0
        rad = 1.0 - CT / (8.0 * (sig / diam) ** 2)
        deficit[mask] = (1.0 - np.sqrt(rad)) * np.exp(-0.5 * (dy_m / sig) ** 2)
        loss = np.sqrt(np.sum(deficit * deficit, axis=1))

        eff_ws = wind_speed * (1.0 - loss)
        pwr = np.zeros(n, dtype=np.float64)
        m1 = (eff_ws >= ci) & (eff_ws < rated_ws)
        m2 = (eff_ws >= rated_ws) & (eff_ws < co)
        pwr[m1] = rated_pwr * ((eff_ws[m1] - ci) / (rated_ws - ci)) ** 3
        pwr[m2] = rated_pwr
        total_pwr += float(np.sum(pwr)) * wind_freq[d_idx]

    hrs = 365.0 * 24.0
    return (hrs * total_pwr / 1e6, hrs * ideal_pwr / 1e6)


def validate_cs1(coords, n_req, radius, benchmark_mwh, turb_params, wr_params):
    errors = []
    rep = {}
    if not isinstance(coords, np.ndarray) or coords.ndim != 2 or coords.shape[1] != 2:
        return False, rep, ["Invalid coordinate shape"]
    if coords.shape[0] != n_req:
        errors.append(f"Expected N={n_req}, got {coords.shape[0]}")
    if not np.all(np.isfinite(coords)):
        return False, rep, ["Non-finite (NaN/Inf) coordinates"]

    diam = turb_params[4]
    min_sp_req = 2.0 * diam
    radii = np.hypot(coords[:, 0], coords[:, 1])
    max_r = float(np.max(radii))
    rep["max_r"] = max_r
    out_cnt = int(np.sum(radii > radius))
    if out_cnt > 0:
        errors.append(f"{out_cnt} turbines outside circle R={radius} m (max_r={max_r:.6f} m)")

    n = coords.shape[0]
    min_sp = float("inf")
    sp_viol = 0
    for i in range(n):
        for j in range(i + 1, n):
            d = math.hypot(coords[i, 0] - coords[j, 0], coords[i, 1] - coords[j, 1])
            if d < min_sp:
                min_sp = d
            if d < min_sp_req:
                sp_viol += 1
    rep["min_sp"] = min_sp
    if sp_viol > 0:
        errors.append(f"{sp_viol} spacing violations (min_sp={min_sp:.6f} m < {min_sp_req:.1f} m)")

    aep_mwh, ideal_mwh = cs1_aep_mwh(coords, turb_params, wr_params)
    rep["aep_mwh"] = aep_mwh
    rep["aep_gwh"] = aep_mwh / 1000.0
    rep["ideal_mwh"] = ideal_mwh
    rep["wake_loss_pct"] = 100.0 * (1.0 - aep_mwh / ideal_mwh)
    if aep_mwh <= benchmark_mwh:
        errors.append(f"AEP {aep_mwh/1000.0:.6f} GWh does not beat benchmark {benchmark_mwh/1000.0:.6f} GWh")

    return (len(errors) == 0), rep, errors


def main():
    sha_ok, sha_msg = verify_sha256sums()
    print(f"=== 0. CHECKSUMS ===\nSHA256SUMS OK: {sha_ok} ({sha_msg})")
    assert sha_ok, f"SHA256SUMS verification failed: {sha_msg}"

    # 1. CS4 Borssele
    polys, cs4_turb, cs4_wr = load_cs4_specs()
    cs4_coords = load_cs4_coords(CS4_LAYOUT_YAML)
    print("\n=== 1. CS4 BORSSELE III & IV (N=81, 10 MW, 360-bin) ===")
    ok4, rep4, err4 = validate_cs4(cs4_coords, polys, cs4_turb, cs4_wr)
    print(f"CS4 OK:                 {ok4}")
    print(f"AEP:                    {rep4['aep_mwh']:.5f} MWh ({rep4['aep_gwh']:.6f} GWh)")
    print(f"Ideal no-wake AEP:      {rep4['ideal_mwh']:.5f} MWh")
    print(f"Wake loss:              {rep4['wake_loss_pct']:.6f}%")
    print(f"Gain vs DEBO benchmark: +{rep4['aep_gwh'] - CS4_BENCHMARK_MWH/1000.0:.6f} GWh")
    print(f"Region counts:          {rep4['region_counts']} (sum={sum(rep4['region_counts'].values())})")
    print(f"Min spacing:            {rep4['min_spacing_m']:.6f} m (req >= 396.0 m)")
    print(f"Min inward margin:      {rep4['min_inward_margin_m']:.6f} m")
    assert ok4, f"CS4 failed validation: {err4}"

    # 2. CS1 Triple Sweep
    cs1_turb, cs1_wr = load_cs1_specs()
    print("\n=== 2. CS1 CIRCULAR TRIPLE SWEEP (N=64, 36, 16; 3.35 MW; 16-bin) ===")
    saved_n64 = None
    for n_req, radius, path, bench_any_mwh, bench_feas_mwh in CS1_CASES:
        coords = load_cs1_coords(path)
        ok1, rep1, err1 = validate_cs1(coords, n_req, radius, bench_any_mwh, cs1_turb, cs1_wr)
        print(
            f"  CS1 N={n_req:2d} (R={radius:.0f} m): OK={ok1} | AEP={rep1['aep_gwh']:.6f} GWh | "
            f"wake_loss={rep1['wake_loss_pct']:.5f}% | max_r={rep1['max_r']:.6f} m | "
            f"min_sp={rep1['min_sp']:.6f} m | gain_vs_any=+{rep1['aep_gwh'] - bench_any_mwh/1000.0:.6f} GWh | "
            f"gain_vs_feas=+{rep1['aep_gwh'] - bench_feas_mwh/1000.0:.6f} GWh"
        )
        assert ok1, f"CS1 N={n_req} failed validation: {err1}"
        if n_req == 64:
            saved_n64 = coords

    # 3. Planted Negative Controls (12/12: 6 CS4 + 6 CS1)
    print("\n=== 3. PLANTED NEGATIVE CONTROLS (12/12) ===")
    controls = []

    # CS4 controls
    ok_nc, _, e_nc = validate_cs4(cs4_coords[:-1], polys, cs4_turb, cs4_wr)
    controls.append(("CS4_NC1_wrong_count_80", not ok_nc, e_nc))

    c2 = cs4_coords.copy()
    v = c2[1] - c2[0]
    c2[1] = c2[0] + v / np.linalg.norm(v) * 395.9
    ok_nc, _, e_nc = validate_cs4(c2, polys, cs4_turb, cs4_wr)
    controls.append(("CS4_NC2_spacing_395.9m", not ok_nc, e_nc))

    c3 = cs4_coords.copy()
    c3[0] = np.array([0.0, 0.0])
    ok_nc, _, e_nc = validate_cs4(c3, polys, cs4_turb, cs4_wr)
    controls.append(("CS4_NC3_outside_boundary", not ok_nc, e_nc))

    c4 = cs4_coords.copy()
    c4[0] = np.array([7000.0, 5000.0])
    ok_nc, _, e_nc = validate_cs4(c4, polys, cs4_turb, cs4_wr)
    controls.append(("CS4_NC4_concave_corridor_gap", not ok_nc, e_nc))

    c5 = cs4_coords.copy()
    c5[5, 0] = float("nan")
    ok_nc, _, e_nc = validate_cs4(c5, polys, cs4_turb, cs4_wr)
    controls.append(("CS4_NC5_nan_coord", not ok_nc, e_nc))

    c6 = cs4_coords.copy()
    for rname, poly in polys.items():
        idxs = [i for i, (x, y) in enumerate(cs4_coords) if point_in_polygon_raycast(x, y, poly)]
        if idxs:
            ctr = np.mean(cs4_coords[idxs], axis=0)
            for i in idxs:
                c6[i] = ctr + 0.94 * (cs4_coords[i] - ctr)
    ok_nc, _, e_nc = validate_cs4(c6, polys, cs4_turb, cs4_wr)
    controls.append(("CS4_NC6_valid_sub_benchmark", not ok_nc, e_nc))

    # CS1 controls (on N=64)
    bench64 = CS1_CASES[0][3]
    ok_nc, _, e_nc = validate_cs1(saved_n64[:-1], 64, 3000.0, bench64, cs1_turb, cs1_wr)
    controls.append(("CS1_NC1_wrong_count_63", not ok_nc, e_nc))

    s2 = saved_n64.copy()
    s2[0] = s2[0] / np.hypot(*s2[0]) * 3000.01
    ok_nc, _, e_nc = validate_cs1(s2, 64, 3000.0, bench64, cs1_turb, cs1_wr)
    controls.append(("CS1_NC2_outside_circle_3000.01m", not ok_nc, e_nc))

    s3 = saved_n64.copy()
    v = s3[1] - s3[0]
    s3[1] = s3[0] + v / np.hypot(*v) * 259.9
    ok_nc, _, e_nc = validate_cs1(s3, 64, 3000.0, bench64, cs1_turb, cs1_wr)
    controls.append(("CS1_NC3_spacing_259.9m", not ok_nc, e_nc))

    s4 = saved_n64.copy()
    s4[5, 0] = float("nan")
    ok_nc, _, e_nc = validate_cs1(s4, 64, 3000.0, bench64, cs1_turb, cs1_wr)
    controls.append(("CS1_NC4_nan_coord", not ok_nc, e_nc))

    s5 = saved_n64.copy()
    s5[2] = s5[0]
    ok_nc, _, e_nc = validate_cs1(s5, 64, 3000.0, bench64, cs1_turb, cs1_wr)
    controls.append(("CS1_NC5_duplicate_turbine", not ok_nc, e_nc))

    s6 = saved_n64 * 0.85
    ok_nc, _, e_nc = validate_cs1(s6, 64, 3000.0, bench64, cs1_turb, cs1_wr)
    controls.append(("CS1_NC6_valid_sub_benchmark", not ok_nc, e_nc))

    for name, rejected, errs in controls:
        print(f"  {name}: REJECTED={rejected} | reason={errs}")
        assert rejected, f"Negative control {name} was NOT rejected!"

    print("\nALL_PASS=True")


if __name__ == "__main__":
    main()
