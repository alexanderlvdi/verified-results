# 21 — Lonely Runner $K = 18$ ($19$ Runners), Prime $p = 37$, Lift $l = 19$ ($M = 703$): Complete $|Z| \le 3$ Closure

Completes the exhaustive elimination of all small zero-set orbits ($|Z| = 3, 2, 1$) for the open $(K=18, p=37, l=19, \text{filter}=1)$ case of the Lonely Runner problem:
- **$|Z| = 3$**: `46 / 46` canonical mod-37 orbits (`816 / 816` zero-sets), `0` survivors (`certs_z3.txt`).
- **$|Z| = 2$**: `9 / 9` orbits (`153 / 153` zero-sets, `16 / 16` split parts each, `depthd=2`), `0` survivors (`certs_z2.txt`).
- **$|Z| = 1$**: `1 / 1` orbit (`18 / 18` zero-sets, `64 / 64` split parts, `depthd=3`, `depthD_nodes_seen=12149`), `0` survivors (`certs_z1.txt`).

## Scope & Tooling
- This folder packages the complete $|Z| \le 3$ closure certificates (`search_lpf.cpp` source and dual-bound validator `verify_dual.py` included for auditability; $|Z| \ge 4$ orbits were previously eliminated in earlier search rounds).

## Verification
```bash
python3 verify.py
```
Re-derives all canonical mod-37 orbits of sizes `3, 2, 1`, verifies 100% orbit & split-part coverage, `depthD_nodes_seen` consistency, `survivors=0`, and `4` negative controls (`< 0.2s`).
