#!/usr/bin/env python3
"""Generate verified Pareto-optimal SHA-256 Boolean circuits in NIST SLP format."""
import sys, json, os
sys.path.insert(0, '/tmp/swarm_algos/wave3_sha')
from sha256_opt import XAG, K, IV, word_const, rotr, shr, wxor, csa, add2_ripple, add2_sklansky
from sha256_push import eval_check, load_prefix_mat_adder

mat_d7 = json.load(open('/tmp/swarm_algos/wave1_prefix/sol_32_7_56.json'))
mat_d6 = json.load(open('/tmp/swarm_algos/wave1_prefix/sol_32_6_74.json'))

def export_slp(C, out_words, need, path, desc):
    # Map live node IDs to t1..tM, inputs to x1..xN, outputs to y1..y256
    # Wire representation in XAG: w = (nid << 1) | inv_bit. nid=0 is CONST0 (so w=1 is CONST1).
    # For each live internal node nid, gate is ('XOR', a, b) or ('AND', w1, w2).
    # Output bits are MSB-first per word (y1 is MSB of H0, matching NIST sha256-input512.slp? Actually check NIST output order!).
    # Wait: let's emit y1..y256 as word 0 bit 31 down to bit 0, ..., word 7 bit 31 down to bit 0 (standard big-endian SHA-256 digest bit order)!
    out_wires = []
    for word in out_words:
        for b in range(31, -1, -1):
            out_wires.append(word[b])

    # Build SLP lines
    lines = []
    # Map XAG wire -> SLP variable name
    # Note: if an input or node needs inversion, emit NOT gate once and cache!
    wire_name = {}
    for i in range(1, C.n_in + 1):
        wire_name[i << 1] = f'x{i}'

    # Track output target wires so final output gates can write directly or via copy/NOT
    # Even cleaner: assign t1..tK for all intermediates, and last 256 outputs y1..y256!
    # Wait: if an output wire is shared internally or inverted, give it a gate writing to y_k (or NOT/XOR)!
    sorted_need = sorted(need)
    used_down = set()
    for _nid in sorted_need:
        _gt = C.gates[_nid]
        for _c in (_gt[1], _gt[2]):
            used_down.add(_c if _gt[0] == 'XOR' else (_c >> 1))
    t_idx = 0
    inv_cache = {}
    def get_name(w):
        if w in wire_name:
            return wire_name[w]
        if w == 0 or w == 1:
            raise ValueError(f'Unexpected constant wire {w} in live gate')
        # w is (nid << 1) | 1, and (nid << 1) is already in wire_name!
        base = wire_name[w ^ 1]
        if w not in inv_cache:
            nonlocal t_idx
            t_idx += 1
            nm = f't{t_idx}'
            lines.append(f'NOT {nm} {base}')
            inv_cache[w] = nm
        return inv_cache[w]

    # Wait: if a node's output IS an output wire (exact or inverted), we still want it usable by downstream gates AND output y_k.
    # NIST SLP style: intermediates t1..tM, outputs y1..y256. If we emit internal gates as t_*, how to emit y_k?
    # Just reserve y1..y256 as outputs: if out_wire[k] is NOT used elsewhere and not inverted, emit its defining gate directly to y_{k+1},
    # OR emit `NOT y_{k+1} ...` if inverted, OR `XOR y_{k+1} ...`? Wait: if out_wire[k] = x_i ^ 0 -> can't assign `y = t` without a gate, UNLESS y_{k+1} is produced by the gate itself!
    # Check: in SHA-256, every out_wire[k] is produced by an XOR gate (sum bit of final adder `p[i] ^ c[i]`), and NO downstream gate uses `out_words`!
    # Wait: could two out_wires share the same XAG node? Virtually impossible for SHA-256 final sum bits, check!
    out_node_map = {}
    for k, w in enumerate(out_wires):
        nid = w >> 1
        assert nid > C.n_in and nid not in out_node_map, f'Shared/input output at {k}'
        out_node_map[nid] = (k + 1, w & 1)

    for nid in sorted_need:
        gt = C.gates[nid]
        if gt[0] == 'XOR':
            n1 = get_name(gt[1] << 1)
            n2 = get_name(gt[2] << 1)
            if nid in out_node_map:
                yk, inv = out_node_map[nid]
                op = 'XNOR' if inv else 'XOR'
                lines.append(f'{op} y{yk} {n1} {n2}')
                if nid in used_down:
                    t_idx += 1; nm = f't{t_idx}'
                    lines.append(f'XOR {nm} {n1} {n2}')
                    wire_name[nid << 1] = nm
            else:
                t_idx += 1; nm = f't{t_idx}'
                lines.append(f'XOR {nm} {n1} {n2}')
                wire_name[nid << 1] = nm
        else:
            n1 = get_name(gt[1])
            n2 = get_name(gt[2])
            if nid in out_node_map:
                yk, inv = out_node_map[nid]
                # Emit AND to t_*, then NOT to yk if inv
                t_idx += 1; nm = f't{t_idx}'
                lines.append(f'AND {nm} {n1} {n2}')
                wire_name[nid << 1] = nm
                if inv:
                    lines.append(f'NOT y{yk} {nm}')
                else:
                    raise ValueError('AND output without XOR')
            else:
                t_idx += 1; nm = f't{t_idx}'
                lines.append(f'AND {nm} {n1} {n2}')
                wire_name[nid << 1] = nm

    # Tally
    counts = {'AND': 0, 'XOR': 0, 'XNOR': 0, 'NOT': 0}
    ad = {f'x{i}': 0 for i in range(1, C.n_in + 1)}
    gd = {f'x{i}': 0 for i in range(1, C.n_in + 1)}
    for l in lines:
        p = l.split(); op = p[0]; counts[op] += 1
        out = p[1]; ins = p[2:]
        ad[out] = max(ad[x] for x in ins) + (1 if op == 'AND' else 0)
        gd[out] = max(gd[x] for x in ins) + 1
    max_ad = max(ad[f'y{k}'] for k in range(1, 257))
    max_gd = max(gd[f'y{k}'] for k in range(1, 257))

    with open(path, 'w') as f:
        f.write(f'# {desc}\n')
        f.write(f'# Tally: {C.n_in} inputs, 256 outputs, {len(lines)} gates, {counts["AND"]} AND, {counts["XOR"]} XOR, {counts["XNOR"]} XNOR, {counts["NOT"]} NOT\n')
        f.write(f'# Depth(Gate): {max_gd}; Depth(AND): {max_ad}\n\n')
        f.write(f'Inputs: x1:x{C.n_in}\nOutputs: y1:y256\nInternal: t1:t{t_idx}\n')
        f.write('GateSyntax: GateName Output Inputs\n\nbegin SLP\n')
        for l in lines:
            f.write(l + '\n')
    print(f'WROTE {path}: gates={len(lines)} AND={counts["AND"]} XOR={counts["XOR"]} XNOR={counts["XNOR"]} NOT={counts["NOT"]} AND_depth={max_ad} Gate_depth={max_gd}')

def build_variant(fixed_iv, variant):
    C = XAG(512 if fixed_iv else 768)
    if fixed_iv:
        H = [word_const(C, v) for v in IV]
        msg_words = [[(1 + w*32 + (31-b)) << 1 for b in range(32)] for w in range(16)]
    else:
        H = [[(1 + w*32 + (31-b)) << 1 for b in range(32)] for w in range(8)]
        msg_words = [[(1 + 256 + w*32 + (31-b)) << 1 for b in range(32)] for w in range(16)]

    W = list(msg_words)
    for t in range(16, 64):
        s0 = wxor(C, wxor(C, rotr(W[t-15], 7), rotr(W[t-15], 18)), shr(W[t-15], 3))
        s1 = wxor(C, wxor(C, rotr(W[t-2], 17), rotr(W[t-2], 19)), shr(W[t-2], 10))
        u1, v1 = csa(C, s1, W[t-7], s0)
        u2, v2 = csa(C, u1, v1, W[t-16])
        W.append(add2_ripple(C, u2, v2))

    a, b, c, d, e, f, g, h = H
    for t in range(64):
        S1 = wxor(C, wxor(C, rotr(e, 6), rotr(e, 11)), rotr(e, 25))
        ch_w = [C.ch(e[i], f[i], g[i]) for i in range(32)]
        S0 = wxor(C, wxor(C, rotr(a, 2), rotr(a, 13)), rotr(a, 22))
        maj_w = [C.maj(a[i], b[i], c[i]) for i in range(32)]
        kw = word_const(C, K[t])
        hw_s, hw_c = csa(C, h, kw, W[t])
        if variant == 'min_and':
            t1_s1, t1_c1 = csa(C, hw_s, hw_c, S1)
            t1_s2, t1_c2 = csa(C, t1_s1, t1_c1, ch_w)
            if fixed_iv and t == 0:
                es1, ec1 = csa(C, d, t1_s2, t1_c2)
                e_new = add2_ripple(C, es1, ec1)
                as1, ac1 = csa(C, t1_s2, t1_c2, S0)
                as2, ac2 = csa(C, as1, ac1, maj_w)
                a_new = add2_ripple(C, as2, ac2)
            else:
                T1 = add2_ripple(C, t1_s2, t1_c2)
                e_new = add2_ripple(C, d, T1)
                as1, ac1 = csa(C, T1, S0, maj_w)
                a_new = add2_ripple(C, as1, ac1)
        elif variant == 'low_depth_490':
            ps, pc = csa(C, d, hw_s, hw_c)
            es1, ec1 = csa(C, ps, pc, S1)
            es2, ec2 = csa(C, es1, ec1, ch_w)
            e_new = load_prefix_mat_adder(C, es2, ec2, mat_d6)
            t1_s1, t1_c1 = csa(C, hw_s, hw_c, S1)
            t1_s2, t1_c2 = csa(C, t1_s1, t1_c1, ch_w)
            T1 = load_prefix_mat_adder(C, t1_s2, t1_c2, mat_d7)
            as1, ac1 = csa(C, T1, S0, maj_w)
            a_new = load_prefix_mat_adder(C, as1, ac1, mat_d6)
        elif variant == 'balanced_551':
            ps, pc = csa(C, d, hw_s, hw_c)
            es1, ec1 = csa(C, ps, pc, S1)
            es2, ec2 = csa(C, es1, ec1, ch_w)
            e_new = load_prefix_mat_adder(C, es2, ec2, mat_d7)
            u1, v1 = csa(C, hw_s, hw_c, S1)
            u2, v2 = csa(C, u1, v1, S0)
            u3, v3 = csa(C, ch_w, maj_w, u2)
            u4, v4 = csa(C, u3, v3, v2)
            a_new = load_prefix_mat_adder(C, u4, v4, mat_d7)
        h, g, f, e, d, c, b, a = g, f, e, e_new, c, b, a, a_new

    out = []
    for hv, sv in zip(H, [a, b, c, d, e, f, g, h]):
        if variant == 'min_and': out.append(add2_ripple(C, hv, sv))
        elif variant == 'low_depth_490': out.append(load_prefix_mat_adder(C, hv, sv, mat_d6))
        else: out.append(load_prefix_mat_adder(C, hv, sv, mat_d7))

    need = set(w >> 1 for word in out for w in word if (w >> 1) > C.n_in)
    q = list(need)
    while q:
        nid = q.pop(); gt = C.gates[nid]
        for child in (gt[1], gt[2]):
            cn = child if gt[0] == 'XOR' else (child >> 1)
            if cn > C.n_in and cn not in need: need.add(cn); q.append(cn)
    eval_check(C, out, need, fixed_iv)
    return C, out, need

for fiv, tag in [(True, 'input512'), (False, 'iv256_input512')]:
    for var in ['min_and', 'low_depth_490', 'balanced_551']:
        if not fiv and var == 'balanced_551': continue
        C, out, need = build_variant(fiv, var)
        export_slp(C, out, need, f'/tmp/swarm_algos/pkg_sha256/circuits/sha256_{tag}_{var}.slp', f'SHA-256 ({tag}, {var})')
