#!/usr/bin/env python3
"""Independent standalone verifier for Pareto-optimal SHA-256 Boolean circuits."""
import gzip, hashlib, os, random, struct, sys, time

IV = [0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19]
K = [
    0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
    0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
    0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
    0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
    0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
    0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
    0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
    0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2,
]

def sha256_compress_ref(H0, block):
    W = [struct.unpack('>I', block[4*i:4*i+4])[0] for i in range(16)]
    rr = lambda x, n: ((x >> n) | (x << (32 - n))) & 0xffffffff
    for t in range(16, 64):
        s0 = rr(W[t-15], 7) ^ rr(W[t-15], 18) ^ (W[t-15] >> 3)
        s1 = rr(W[t-2], 17) ^ rr(W[t-2], 19) ^ (W[t-2] >> 10)
        W.append((W[t-16] + s0 + W[t-7] + s1) & 0xffffffff)
    a, b, c, d, e, f, g, h = H0
    for t in range(64):
        S1 = rr(e, 6) ^ rr(e, 11) ^ rr(e, 25)
        ch = (e & f) ^ ((~e) & g)
        T1 = (h + S1 + ch + K[t] + W[t]) & 0xffffffff
        S0 = rr(a, 2) ^ rr(a, 13) ^ rr(a, 22)
        maj = (a & b) ^ (a & c) ^ (b & c)
        T2 = (S0 + maj) & 0xffffffff
        h, g, f, e, d, c, b, a = g, f, e, (d + T1) & 0xffffffff, c, b, a, (T1 + T2) & 0xffffffff
    return b''.join(struct.pack('>I', (H0[i] + x) & 0xffffffff) for i, x in enumerate([a,b,c,d,e,f,g,h]))

def parse_slp(text_lines, n_in):
    in_slp = False
    gates = []
    defined = {f'x{i}' for i in range(1, n_in + 1)}
    ad = {f'x{i}': 0 for i in range(1, n_in + 1)}
    gd = {f'x{i}': 0 for i in range(1, n_in + 1)}
    counts = {'AND': 0, 'XOR': 0, 'XNOR': 0, 'NOT': 0}
    for raw in text_lines:
        l = raw.strip()
        if not l or l.startswith('#'): continue
        if l == 'begin SLP': in_slp = True; continue
        if not in_slp: continue
        p = l.split()
        op = p[0]
        if op not in counts:
            raise ValueError(f'Unknown gate op: {op}')
        out = p[1]; ins = p[2:]
        expected_arity = 1 if op == 'NOT' else 2
        if len(ins) != expected_arity:
            raise ValueError(f'Bad arity for {op}: {l}')
        for inp in ins:
            if inp not in defined:
                raise ValueError(f'Undefined/cyclic wire {inp} in gate: {l}')
        if out in defined:
            raise ValueError(f'Duplicate assignment to wire {out}')
        defined.add(out)
        counts[op] += 1
        ad[out] = max(ad[x] for x in ins) + (1 if op == 'AND' else 0)
        gd[out] = max(gd[x] for x in ins) + 1
        gates.append((op, out, ins))
    for k in range(1, 257):
        if f'y{k}' not in defined:
            raise ValueError(f'Missing output y{k}')
    max_ad = max(ad[f'y{k}'] for k in range(1, 257))
    max_gd = max(gd[f'y{k}'] for k in range(1, 257))
    return gates, counts, max_ad, max_gd

def eval_slp_batch(gates, n_in, input_bit_vecs):
    # Bit-sliced Python int evaluation across all B vectors simultaneously!
    B = len(input_bit_vecs)
    env = {}
    for i in range(n_in):
        word = 0
        for b in range(B):
            if input_bit_vecs[b][i]:
                word |= (1 << b)
        env[f'x{i+1}'] = word
    mask = (1 << B) - 1
    for op, out, ins in gates:
        if op == 'NOT': env[out] = env[ins[0]] ^ mask
        elif op == 'XOR': env[out] = env[ins[0]] ^ env[ins[1]]
        elif op == 'XNOR': env[out] = (env[ins[0]] ^ env[ins[1]]) ^ mask
        elif op == 'AND': env[out] = env[ins[0]] & env[ins[1]]
    out_words = [env[f'y{k}'] for k in range(1, 257)]
    res = []
    for b in range(B):
        bits = [(out_words[k] >> b) & 1 for k in range(256)]
        bs = bytearray(32)
        for byte_i in range(32):
            val = 0
            for k in range(8):
                val = (val << 1) | bits[byte_i * 8 + k]
            bs[byte_i] = val
        res.append(bytes(bs))
    return res

def verify_circuit(lines, n_in, sota_check):
    gates, counts, max_ad, max_gd = parse_slp(lines, n_in)
    if not sota_check(counts, max_ad, max_gd):
        raise ValueError(f'SOTA check failed: counts={counts} AND_depth={max_ad}')

    # Build 60 test vectors (NIST CAVP + corner + deterministic random)
    vecs = []
    exps = []
    fixed_iv = (n_in == 512)
    cavp_msgs = [
        b'',
        b'abc',
        b'a' * 55,
    ]
    if fixed_iv:
        for m in cavp_msgs:
            blk = m + b'\x80' + b'\x00'*(55 - len(m)) + struct.pack('>Q', len(m)*8)
            assert len(blk) == 64
            vecs.append([(byte >> k) & 1 for byte in blk for k in range(7, -1, -1)])
            exps.append(hashlib.sha256(m).digest())
        rng = random.Random(20261207)
        for idx in range(57):
            if idx == 0: blk = b'\x00' * 64
            elif idx == 1: blk = b'\xff' * 64
            else: blk = bytes(rng.randint(0, 255) for _ in range(64))
            vecs.append([(byte >> k) & 1 for byte in blk for k in range(7, -1, -1)])
            exps.append(sha256_compress_ref(IV, blk))
    else:
        rng = random.Random(20261207)
        for idx in range(60):
            if idx == 0:
                iv_w = list(IV)
                m = b'abc'
                blk = m + b'\x80' + b'\x00'*(55 - len(m)) + struct.pack('>Q', len(m)*8)
            elif idx == 1:
                iv_w = [0]*8; blk = b'\x00'*64
            elif idx == 2:
                iv_w = [0xffffffff]*8; blk = b'\xff'*64
            else:
                iv_w = [rng.getrandbits(32) for _ in range(8)]
                blk = bytes(rng.randint(0, 255) for _ in range(64))
            bits = [(w >> b) & 1 for w in iv_w for b in range(31, -1, -1)] + \
                   [(byte >> k) & 1 for byte in blk for k in range(7, -1, -1)]
            vecs.append(bits)
            exps.append(sha256_compress_ref(iv_w, blk))

    got = eval_slp_batch(gates, n_in, vecs)
    for idx, (g, e) in enumerate(zip(got, exps)):
        if g != e:
            raise ValueError(f'Functional mismatch at vector {idx}: {g.hex()} != {e.hex()}')
    return counts, max_ad, max_gd

def load_lines(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt', encoding='utf-8').read().splitlines()
    return open(path, 'r', encoding='utf-8').read().splitlines()

def main():
    t0 = time.time()
    base = os.path.dirname(os.path.abspath(__file__))
    # Check SHA256SUMS if present
    sums_path = os.path.join(base, 'SHA256SUMS')
    if os.path.exists(sums_path):
        for line in open(sums_path):
            h, fn = line.strip().split()
            fp = os.path.join(base, fn)
            got_h = hashlib.sha256(open(fp, 'rb').read()).hexdigest()
            assert got_h == h, f'SHA256 mismatch for {fn}'
        print('SHA256SUMS: OK')

    specs = [
        ('circuits/sha256_input512_min_and.slp', 512, lambda c, ad, gd: c['AND'] < 22272),
        ('circuits/sha256_input512_low_depth_490.slp', 512, lambda c, ad, gd: ad < 500),
        ('circuits/sha256_input512_balanced_551.slp', 512, lambda c, ad, gd: ad < 560 and c['AND'] < 38000),
        ('circuits/sha256_iv256_input512_min_and.slp', 768, lambda c, ad, gd: c['AND'] < 22573 and ad <= 1607),
        ('circuits/sha256_iv256_input512_low_depth_490.slp', 768, lambda c, ad, gd: ad < 500),
    ]
    loaded = {}
    for rel, nin, chk in specs:
        p = os.path.join(base, rel)
        if not os.path.exists(p) and os.path.exists(p + '.gz'): p = p + '.gz'
        lines = load_lines(p)
        counts, ad, gd = verify_circuit(lines, nin, chk)
        loaded[rel] = (lines, nin, chk)
        print(f'PASS {os.path.basename(p)}: AND={counts["AND"]} XOR={counts["XOR"]} XNOR={counts["XNOR"]} NOT={counts["NOT"]} AND_depth={ad} Gate_depth={gd}')

    # Planted Negative Controls (>= 6)
    lines0, nin0, chk0 = loaded['circuits/sha256_input512_min_and.slp']
    def expect_fail(name, mod_lines, mod_chk=chk0):
        try:
            verify_circuit(mod_lines, nin0, mod_chk)
        except Exception as ex:
            print(f'PASS NEGATIVE {name}: rejected ({str(ex)[:70]})')
            return
        raise AssertionError(f'Negative control {name} UNEXPECTEDLY PASSED!')

    # NC1: mutate an AND gate to XOR
    nc1 = list(lines0)
    for i, l in enumerate(nc1):
        if l.startswith('AND '): nc1[i] = 'XOR ' + l[4:]; break
    expect_fail('NC1_and_to_xor', nc1)

    # NC2: flip output bit y1 via NOT
    nc2 = ['XNOR y1 ' + l[7:] if l.startswith('XOR y1 ') else ('XOR y1 ' + l[8:] if l.startswith('XNOR y1 ') else l) for l in lines0]
    expect_fail('NC2_flip_y1', nc2)

    # NC3: cyclic/undefined forward wire
    nc3 = list(lines0)
    for i, l in enumerate(nc3):
        if l.startswith('XOR t1 '): nc3[i] = 'XOR t1 t999999 x1'; break
    expect_fail('NC3_cyclic_wire', nc3)

    # NC4: non-beating SOTA gate (require AND < 22000)
    expect_fail('NC4_sota_gate_reject', lines0, lambda c, ad, gd: c['AND'] < 22000)

    # NC5: swap outputs y1 and y2
    nc5 = []
    for l in lines0:
        p = l.split()
        if len(p) >= 2 and p[1] == 'y1': p[1] = 'y2'
        elif len(p) >= 2 and p[1] == 'y2': p[1] = 'y1'
        nc5.append(' '.join(p))
    expect_fail('NC5_swap_outputs', nc5)

    # NC6: drop output y256
    nc6 = [l for l in lines0 if ' y256 ' not in l]
    expect_fail('NC6_drop_y256', nc6)

    # NC7: unknown gate op
    nc7 = list(lines0)
    for i, l in enumerate(nc7):
        if l.startswith('AND '): nc7[i] = 'NAND ' + l[4:]; break
    expect_fail('NC7_unknown_op', nc7)

    verify_sat_primitives(base)
    print(f'ALL_PASS elapsed={time.time()-t0:.2f}s')



def verify_sat_primitives(base):
    import json
    from pysat.solvers import Cadical195
    from pysat.formula import IDPool

    def verify_prefix_adder_sat(mat_path, exp_sz, exp_d):
        mat = json.load(open(mat_path))
        n = len(mat)
        assert n == 32
        # Check legality & depth independently
        lvl = [[0]*n for _ in range(n)]
        lvl[0][0] = 1
        for x in range(1, n):
            assert mat[x][0] == 1 and mat[x][x] == 1
            lvl[x][x] = 1; last_y = x
            for y in range(x - 1, -1, -1):
                if mat[x][y] == 1:
                    assert mat[last_y - 1][y] == 1
                    lvl[x][y] = max(lvl[x][last_y], lvl[last_y - 1][y]) + 1
                    last_y = y
        sz = sum(mat[x][y] for x in range(n) for y in range(x))
        maxd = max(lvl[x][y] for x in range(n) for y in range(x + 1))
        assert sz == exp_sz and maxd == exp_d, f'Prefix mismatch: {(sz, maxd)} != {(exp_sz, exp_d)}'

        # SAT miter against independent ripple-carry adder over ALL 2^64 inputs
        pool = IDPool()
        cl = []
        a = [pool.id(('a', i)) for i in range(n)]
        b = [pool.id(('b', i)) for i in range(n)]

        def c_xor(x, y, tag):
            z = pool.id(tag)
            cl.extend([[-z, x, y], [-z, -x, -y], [z, -x, y], [z, x, -y]])
            return z

        def c_and(x, y, tag):
            z = pool.id(tag)
            cl.extend([[-z, x], [-z, y], [z, -x, -y]])
            return z

        # Reference ripple-carry
        ref_s = []
        c_var = None
        for i in range(n):
            p_r = c_xor(a[i], b[i], ('rp', i))
            s_r = p_r if c_var is None else c_xor(p_r, c_var, ('rs', i))
            ref_s.append(s_r)
            if i < n - 1:
                g_r = c_and(a[i], b[i], ('rg', i))
                if c_var is None:
                    c_var = g_r
                else:
                    pc = c_and(p_r, c_var, ('rpc', i))
                    c_next = pool.id(('rc', i))
                    # g_r | pc (actually disjoint so XOR = OR)
                    cl.extend([[c_next, -g_r], [c_next, -pc], [-c_next, g_r, pc]])
                    c_var = c_next

        # Prefix adder CNF
        p_a = [c_xor(a[i], b[i], ('pp', i)) for i in range(n)]
        g_a = [c_and(a[i], b[i], ('pg', i)) for i in range(n)]
        G, P = {}, {}
        for x in range(n):
            G[(x, x)] = g_a[x]; P[(x, x)] = p_a[x]
            last_y = x
            for y in range(x - 1, -1, -1):
                if mat[x][y] == 1:
                    t = c_and(P[(x, last_y)], G[(last_y - 1, y)], ('pgand', x, y))
                    G[(x, y)] = c_xor(G[(x, last_y)], t, ('G', x, y))
                    if y > 0:
                        P[(x, y)] = c_and(P[(x, last_y)], P[(last_y - 1, y)], ('P', x, y))
                    last_y = y
        pref_s = [p_a[0]] + [c_xor(p_a[i], G[(i - 1, 0)], ('ps', i)) for i in range(1, n)]
        diffs = [c_xor(ref_s[i], pref_s[i], ('diff', i)) for i in range(n)]
        cl.append(diffs)
        with Cadical195(bootstrap_with=cl) as s:
            assert not s.solve(), f'SAT miter found counterexample on {mat_path}!'
        print(f'PASS SAT_MITER {os.path.basename(mat_path)} (size={sz}, depth={maxd}): UNSAT over 2^64 inputs')

    verify_prefix_adder_sat(os.path.join(base, 'adders/sol_32_6_74.json'), 74, 6)
    verify_prefix_adder_sat(os.path.join(base, 'adders/sol_32_7_56.json'), 56, 7)

    # Also SAT-prove 1-AND Maj & Ch identities across all inputs
    pool = IDPool(); cl = []
    e, f, g, a, b, c = [pool.id(x) for x in ('e','f','g','a','b','c')]
    def cx(x, y, tag):
        z = pool.id(tag); cl.extend([[-z,x,y],[-z,-x,-y],[z,-x,y],[z,x,-y]]); return z
    def ca(x, y, tag):
        z = pool.id(tag); cl.extend([[-z,x],[-z,y],[z,-x,-y]]); return z
    ch1 = cx(ca(e, cx(f, g, 'fg'), 'efg'), g, 'ch1')
    ch_ref = cx(ca(e, f, 'ef'), ca(-e, g, 'neg'), 'chref')
    maj1 = cx(ca(cx(a, c, 'ac'), cx(b, c, 'bc'), 'acbc'), c, 'maj1')
    maj_ref = cx(cx(ca(a, b, 'ab'), ca(a, c, 'ac2'), 'abac'), ca(b, c, 'bc2'), 'majref')
    d1 = cx(ch1, ch_ref, 'd1'); d2 = cx(maj1, maj_ref, 'd2')
    cl.append([d1, d2])
    with Cadical195(bootstrap_with=cl) as s:
        assert not s.solve(), '1-AND Ch/Maj miter failed!'
    print('PASS SAT_MITER 1-AND Ch & Maj identities: UNSAT')

if __name__ == '__main__':
    main()
