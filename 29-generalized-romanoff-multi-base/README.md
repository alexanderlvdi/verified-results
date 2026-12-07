# 29 — Generalized Romanoff Multi-Base Upper Bounds ($b = 2, 3, 5, 6, 7, 10$)

Establishes the **first certified nontrivial upper-density bounds** on generalized Romanoff sets $\{p + b^k : p \text{ prime}, k \ge 0\}$ across multiple bases $b \in \{2, 3, 5, 6, 7, 10\}$, beating the elementary parity/sieve bound on every base via our **Generalized Fractional-Prime Jensen Lemma** and **Translation-Orbit Joint Jensen Averaging**. Includes our 3-page preprint ([paper.pdf](paper.pdf)).

## Summary of Certified Bounds
| Base $b$ | Parity Modulus $W$ | Elementary Bound | Certified Upper Bound (`certs/`) |
|---|---|---|---|
| `2` (SOTA) | `2` | `1/2` (`[S2026b] 0.4894393415...`) | **`< 0.48935474`** (`cert_b2_sota.json`, `10,524` primes) |
| `2` (SC) | `2` | `1/2` | **`< 0.4923420`** (`cert_b2_sc.json`, `1,520` primes) |
| `3` | `6` | `1/3` | **`< 0.3332490`** (`cert_b3.json`) |
| `5` | `10` | `2/5` | **`< 0.3735175`** (`cert_b5.json`) |
| `6` | `6` | `4/15` | **`< 0.2624690`** (`cert_b6.json`) |
| `7` | `14` | `2/7` | **`< 0.2847725`** (`cert_b7.json`) |
| `10` | `10` | `4/15` | **`< 0.2570565`** (`cert_b10.json`) |

## Verification
```bash
python3 verify.py
```
Validates all 7 certificates (`b = 2, 3, 5, 6, 7, 10`: parity moduli, prime validity, exact `ord_q(b)`, zero duplicates, `< elementary ceiling`, `SHA256SUMS`) and `5/5` negative controls in `< 2s`. Full CRT histogram recomputation and `58/58` negative controls are logged in `verify_transcript.txt`.
