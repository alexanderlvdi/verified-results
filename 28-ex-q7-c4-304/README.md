# 28 — Exact Hypercube Turán Number $`ex(Q_7, C_4) = 304`$ (Erdős #86, $n = 7$)

Establishes the exact value **$`ex(Q_7, C_4) = 304`$**, resolving the open $n = 7$ case conjectured by Minamoto (`arXiv:2603.29127`, who proved $`ex(Q_7, C_4) \ge 304`$ and $g(7) = 304$ in the odd-square subclass). Includes our 4-page arXiv-ready preprint ([paper.pdf](paper.pdf)) and proof ([PROOF.md](PROOF.md)).

## Four-Link Proof Chain
1. **Lower bound ($\ge 304$):** Three explicit $304$-edge $`C_4`$-free subgraphs of $`Q_7`$ (`ref_r5/{recon_304_00,hit304_ctrl,sym_304_25}.txt`, 0 $`C_4`$s across all 2,688 squares).
2. **Complete $`Q_2 \dots Q_6`$ enumeration (`lev2.cpp`, `canonmode = -1`):** $`Q_2(4) \to Q_3(45) \to Q_4(27{,}187) \to Q_5(40{,}304) \to Q_6\ \text{max} \ge 131`$ ($2{,}333$ classes: $122$ of size $132$ and $2{,}211$ of size $131$).
3. **Elimination of $`c_{\min} \le 42`$ and $(131, 131)$:** Zero $305$-edge extensions across $7{,}503$ $(132,132)$ pairs, $269{,}742$ $(131,132)$ pairs ($`c_{\min}=42`$), and $2{,}445{,}366$ $(131,131)$ pairs ($`c_{\min}=43`$).
4. **Closure of $(132, 130)$:** Count-$43$ pigeonhole lemma ($k \ge 3$ count-43 directions sharing a $`Q_5`$ quarter) reduces to **45,388** 144-variable CaDiCaL SAT instances (`results/shards.tar.gz`: `44,470 UNSAT + 918 PRUNE_size`, `0 WIN`), independently audited with `6/6` positive (`304`) and `6/6` negative (`305`) controls.

## Verification
```bash
python3 verify.py
```
Verifies all 3 `304`-edge witnesses, all `45,388/45,388` shard records in `results/shards.tar.gz`, included `SHA256SUMS.txt` hashes, and `5/5` planted negative controls in `< 1s`.
