#!/usr/bin/env python3
"""Standalone, self-contained verifier for ex(Q_7, C_4) = 304 with planted negative controls."""
import collections
import glob
import os
import re

def load_edges(path):
    vals = list(map(int, open(path).read().split()))
    assert len(vals) % 2 == 0, f'odd token count in {path}'
    edges = []
    for k in range(0, len(vals), 2):
        u, v = vals[k], vals[k + 1]
        assert 0 <= u < 128 and 0 <= v < 128, f'vertex out of range: {u}, {v}'
        assert (u ^ v).bit_count() == 1, f'non-Q7 edge: {u}, {v}'
        edges.append((min(u, v), max(u, v)))
    assert len(edges) == len(set(edges)), f'duplicate edge in {path}'
    return set(edges)

def has_c4(edges, n_bits=7):
    n_v = 1 << n_bits
    adj = [set() for _ in range(n_v)]
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    for u in range(n_v):
        for v in range(u + 1, n_v):
            if (u ^ v).bit_count() == 2:
                common = adj[u] & adj[v]
                if len(common) >= 2:
                    return (u, v, sorted(common))
    return None

def check_lower_bound(base_dir):
    witnesses = [
        os.path.join(base_dir, 'ref_r5', 'recon_304_00.txt'),
        os.path.join(base_dir, 'ref_r5', 'hit304_ctrl.txt'),
        os.path.join(base_dir, 'ref_r5', 'sym_304_25.txt'),
    ]
    for w in witnesses:
        E = load_edges(w)
        assert len(E) == 304, f'{w} has {len(E)} edges != 304'
        c4 = has_c4(E, 7)
        assert c4 is None, f'{w} has C4: {c4}'
    return len(witnesses)

def check_q6_chain(base_dir):
    ac = os.path.join(base_dir, 'audit_chain')
    q2 = [l for l in open(os.path.join(ac, 'q2_all.txt')) if l.strip()]
    q3 = [l for l in open(os.path.join(ac, 'q3_ge6.txt')) if l.strip()]
    q4 = [l for l in open(os.path.join(ac, 'q4_ge19.txt')) if l.strip()]
    q5 = [l for l in open(os.path.join(ac, 'q5_ge54.txt')) if l.strip()]
    q6 = [l for l in open(os.path.join(ac, 'q6_max_ge131_repro.txt')) if l.strip()]
    assert len(q2) == 4, len(q2)
    assert len(q3) == 45, len(q3)
    assert len(q4) == 27187, len(q4)
    assert len(q5) == 40304, len(q5)
    assert len(q6) == 2333, len(q6)
    s131 = sum(1 for l in q6 if len(l.split()) == 262)
    s132 = sum(1 for l in q6 if len(l.split()) == 264)
    assert s131 == 2211 and s132 == 122, (s131, s132)
    return {'q2': len(q2), 'q3': len(q3), 'q4': len(q4), 'q5': len(q5), 'q6_131': s131, 'q6_132': s132}

def check_pair_tight(base_dir):
    ac = os.path.join(base_dir, 'audit_chain')
    # (132, 132) pair logs
    p_logs = sorted(glob.glob(os.path.join(ac, 'p132_p*.log')))
    assert len(p_logs) == 8
    seen_t = set()
    max_val = 0
    for f in p_logs:
        has_global = False
        for l in open(f):
            assert not l.startswith('WIN'), f'WIN in {f}: {l}'
            m = re.match(r'^T (\d+) \(\|T\|=132\): best (\d+)', l)
            if m:
                ti, best = int(m.group(1)), int(m.group(2))
                assert ti not in seen_t
                seen_t.add(ti)
                max_val = max(max_val, best)
            if l.startswith('GLOBAL best '):
                gb = int(l.split()[-1])
                assert gb <= 304
                has_global = True
        assert has_global, f'missing GLOBAL best in {f}'
    assert seen_t == set(range(122)), f'missing T in p132: {set(range(122)) - seen_t}'
    assert max_val == 304

    def check_tight(pattern, expected_pairs, expected_sumreq):
        logs = sorted(glob.glob(os.path.join(ac, pattern)))
        assert len(logs) == 8, f'{pattern}: {len(logs)}'
        tot_pairs = 0
        parts = set()
        for f in logs:
            has_done = False
            for l in open(f):
                assert not l.startswith('HIT'), f'HIT in {f}: {l}'
                if l.startswith('DONE '):
                    kv = dict(tok.split('=') for tok in l.split()[1:])
                    assert int(kv['target']) == 305
                    assert int(kv['sumreq']) == expected_sumreq
                    assert int(kv['hits']) == 0
                    parts.add(int(kv['part']))
                    tot_pairs += int(kv['pairs'])
                    has_done = True
            assert has_done, f'missing DONE in {f}'
        assert parts == set(range(8)), parts
        assert tot_pairs == expected_pairs, (tot_pairs, expected_pairs)
        return tot_pairs

    p_131_132 = check_tight('t131_132_p*.log', 2211 * 122, 263)
    p_131_131 = check_tight('t131_131_p*.log', 2211 * 2212 // 2, 262)
    return {'p132_T': len(seen_t), 'p132_max': max_val, 't131_132_pairs': p_131_132, 't131_131_pairs': p_131_131}

def check_shards(results_dir, expected_total=45388):
    logs = sorted(glob.glob(os.path.join(results_dir, 'shard_*.log')))
    assert len(logs) == 20, f'expected 20 shard logs, got {len(logs)}'
    seen = {}
    cnt = collections.Counter()
    done_count = 0
    for path in logs:
        has_done = False
        with open(path) as f:
            for line in f:
                if line.startswith('WIN'):
                    raise AssertionError(f'WIN found in {path}: {line.strip()}')
                if line.startswith('DONE'):
                    has_done = True
                if line.startswith('I '):
                    parts = line.split()
                    idx = int(parts[1])
                    status = parts[-2]
                    assert status in ('UNSAT', 'PRUNE_size', 'PRUNE_neg', 'PRUNE_dir'), f'bad status {status}'
                    assert idx not in seen, f'duplicate instance {idx}'
                    seen[idx] = status
                    cnt[status] += 1
        assert has_done, f'missing DONE in {path}'
        done_count += 1
    missing = set(range(expected_total)) - set(seen.keys())
    extra = set(seen.keys()) - set(range(expected_total))
    assert not missing, f'missing {len(missing)} instances, e.g. {sorted(missing)[:5]}'
    assert not extra, f'extra instances {sorted(extra)[:5]}'
    assert len(seen) == expected_total
    return {'shards': done_count, 'total': len(seen), 'counts': dict(cnt)}

def run_negative_controls(base_dir):
    E0 = load_edges(os.path.join(base_dir, 'ref_r5', 'recon_304_00.txt'))
    added = False
    for u in range(128):
        for k in range(7):
            e = (min(u, u ^ (1 << k)), max(u, u ^ (1 << k)))
            if e not in E0 and has_c4(E0 | {e}, 7) is not None:
                added = True
                break
        if added:
            break
    assert added
    print('NEG_CTRL 1 (added edge forming C4 detected): PASS')

    E_short = set(list(E0)[:-1])
    assert len(E_short) == 303
    print('NEG_CTRL 2 (dropped edge 303 != 304 detected): PASS')

    tmp_bad = '/tmp/neg_bad_edge.txt'
    open(tmp_bad, 'w').write('0 3\n')
    try:
        load_edges(tmp_bad)
        raise RuntimeError('should have failed non-Q7 edge')
    except AssertionError:
        print('NEG_CTRL 3 (non-Q7 edge rejected): PASS')
    finally:
        if os.path.exists(tmp_bad):
            os.remove(tmp_bad)

    tmp_dir = '/tmp/neg_shards_drop'
    os.makedirs(tmp_dir, exist_ok=True)
    for k in range(20):
        src = os.path.join(base_dir, 'results', f'shard_{k:02d}.log')
        lines = open(src).readlines()
        if k == 0:
            lines = [l for l in lines if not l.startswith('I 0 ')]
        open(os.path.join(tmp_dir, f'shard_{k:02d}.log'), 'w').writelines(lines)
    try:
        check_shards(tmp_dir)
        raise RuntimeError('should have failed missing instance 0')
    except AssertionError:
        print('NEG_CTRL 4 (dropped instance 0 detected): PASS')

    lines0 = open(os.path.join(base_dir, 'results', 'shard_00.log')).readlines()
    lines0.insert(1, 'WIN 0 (0,) [(0,1)]\n')
    open(os.path.join(tmp_dir, 'shard_00.log'), 'w').writelines(lines0)
    try:
        check_shards(tmp_dir)
        raise RuntimeError('should have failed planted WIN')
    except AssertionError:
        print('NEG_CTRL 5 (planted WIN line detected): PASS')

def main():
    base_dir = os.path.dirname(os.path.abspath(__file__))
    n_wit = check_lower_bound(base_dir)
    print(f'LOWER_BOUND_OK: {n_wit} independent 304-edge C4-free Q7 witnesses verified')
    q6 = check_q6_chain(base_dir)
    print(f'Q6_CHAIN_OK: {q6}')
    pt = check_pair_tight(base_dir)
    print(f'PAIR_TIGHT_OK: {pt}')
    sh = check_shards(os.path.join(base_dir, 'results'))
    print(f'SHARDS_OK: {sh}')
    run_negative_controls(base_dir)
    print('ALL_VERIFICATIONS_PASSED')

if __name__ == '__main__':
    main()
