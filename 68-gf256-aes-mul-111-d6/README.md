# Minimum-Depth-6 $`\mathrm{GF}(2^8)`$ AES-Field Multiplier in `111` Gates

> **Preprint:** [paper.tex](paper.tex), [paper.pdf](paper.pdf)

**Author:** Alexander LaVerdi

## Summary

We construct explicit combinational circuits over `{AND, XOR, XNOR}` for polynomial-basis multiplication in the AES field $`\mathrm{GF}(2^8) = \mathbb{F}_2[x]/(x^8 + x^4 + x^3 + x + 1)`$ (`0x11B`) using **`111` total gates (`36` AND + `75` XOR, `0` XNOR) at circuit depth `6`**.

This strictly beats the prior minimum-depth-6 record of **`112` gates at depth `6`** by Swapnil Jain (Oct 2026, `gf2m-circuits` `aes112_d6.slp`), which itself improved on the 2010 record of `117` gates at depth `6`. Two distinct `111`-gate depth-6 realizations are included (`certs/gf256mul_111_d6.json` and `certs/gf256mul_111_d6_alt.json`), along with the straight-line program `certs/gf256mul_111_d6.slp.txt`.

| Metric | Prior SOTA (`depth <= 6`, Jain Oct 2026) | **Ours (`depth = 6`)** | Gain | Certificates |
|---|---:|---:|---:|---|
| Total gates (`{AND, XOR, XNOR}`) | `112` (`117` in 2010) | **111** (`36` AND + `75` XOR) | **`-1`** | [gf256mul_111_d6.json](certs/gf256mul_111_d6.json), [gf256mul_111_d6_alt.json](certs/gf256mul_111_d6_alt.json) |
| Circuit depth | `6` | **`6`** | — | [gf256mul_111_d6.slp.txt](certs/gf256mul_111_d6.slp.txt) |

*(Note: Unconstrained-depth SOTA remains Jain's `107` gates at depth `13`; our result is a strict Pareto/size record at minimum depth `6`.)*

## Verification

Run the standalone pure-Python verifier:

```bash
python3 verify.py
sha256sum -c SHA256SUMS --quiet
```

`verify.py` validates `SHA256SUMS`, checks topological ordering, basis `{AND, XOR, XNOR}`, exact depth `6`, exhaustively simulates all $`2^{16} = 65{,}536`$ input pairs $`(a, b) \in \mathbb{F}_2^8 \times \mathbb{F}_2^8`$ against exact polynomial multiplication mod `0x11B`, confirms strict beat `< 112`, and rejects `7/7` planted negative controls.
