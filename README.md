# Erdős Problem #677 ($k = 5$): Independent Verification of Nonic Class Number One and Five Real-Period Lattices

**Scope: Strictly two self-contained computational verifications (§7 of `Erdos_677_Partial_Results.pdf`).**  
This repository does **not** claim an unconditional resolution of Erdős Problem #677 or of the full $k = 5$ case. It independently verifies two specific computational inputs to Thomas Julsgaard's $k = 5$ argument (preprint v3; EPAD review [`63rdn6`](https://erdosproblemaday.com/submission/63rdn6)):

1. **Unconditional class-number-one certificate for the nonic field $K = \mathbb{Q}(t)$** ($f(T) = T^9 - 3T^8 - 6T^6 - 14T^5 + 168T^4 + 312T^3 + 774T^2 + 1285T + 603$, signature $(3,3)$, $|\operatorname{disc} K| \le 7{,}684{,}944{,}336{,}000{,}000$, Minkowski bound $< 170{,}000$).
   - `verify/nonic.gp` generates explicit principal-ideal witnesses for all **15,425 prime ideals** of norm $p^{f_0} \le 170{,}000$ across 15,497 rational primes.
   - `verify/nonic.py` independently certifies every witness using only exact integer polynomial arithmetic, resultants, a rational change of power basis ($t \leftrightarrow v$), and Frobenius gcds — **no class-group routine and no GRH**.

2. **Independent full-precision real-period integrations and exact lattice lower bounds for all five ratios $b/a \in \{2, 3/2, 4, 6, 12\}$.**
   - `verify/periods.py` integrates all five genus-2 period and generator-logarithm systems from scratch at full precision (**10,000 to 22,464 bits**) via a differential-residual power-series method with rigorous ball error bounds (`python-flint`), certifies unimodular row transformations and consecutive leading Gram-determinant ratios $\ge 2^{2l_0}$ (giving rigorous shortest-vector lower bounds $2^{l_0}$), and writes fresh scaled lattice matrices.
   - `verify/compare_periods.py` checks all **62 scaled matrix entries** ($2 \times (5 + 6 + 6 + 7 + 7)$) against Julsgaard's stored matrices (all five matrix pairs are byte-identical) and also runs fresh 256-bit direct integrations.
   - PARI/GP independently reduces all five matrices using Julsgaard's `cusp_bounds/verify_677_ratio_*_lattice.gp` scripts and confirms the exact same lower exponents:

| Ratio $b/a$ | Precision $b_0$ (bits) | Lattice dim | Certified min GS exponent $l_0$ | Scaled entries matched |
| :--- | ---: | ---: | ---: | :---: |
| $2$ | 10,000 | 7 | 2,856 | 10 / 10 |
| $3/2$ | 15,424 | 8 | 3,855 | 12 / 12 |
| $4$ | 15,104 | 8 | 3,775 | 12 / 12 |
| $6$ | 21,664 | 9 | 4,814 | 14 / 14 |
| $12$ | 22,464 | 9 | 4,991 | 14 / 14 |

## What this does NOT prove
- It does **not** prove the descent on the quadratic extension of $K$, the height inequalities or Vogler-type linear-form bounds, or the ratio-$3$ case, and therefore does **not** by itself close $k = 5$ or general Erdős #677.
- Both `verify/periods.py` and the reference integration use FLINT ball arithmetic (though with completely different complex integration paths and error-bounding algorithms).

## Quick & From-Scratch Verification

Prerequisites: Linux/macOS with Bash, `sha256sum`, `diff`, `cmp`, PARI/GP (`gp`), and Python 3 with `pip install -r requirements.txt` (`python-flint`, `gmpy2`, `mpmath`, `sympy`).

```bash
# 1. Verify file integrity
sha256sum -c --strict SHA256SUMS

# 2. Fast check (~15 s): checks stored nonic witness (all 15,425 ideals),
#    full 10k-22.5k bit matrix comparisons + fresh 256-bit integrations, and 5 GP lattice checks
./run_section7_audit.sh --quick

# 3. Complete regeneration from scratch (~90 s):
#    - regenerates all 15,425 nonic witnesses in PARI/GP and verifies them in Python (no GRH)
#    - integrates all 5 period/logarithm systems from scratch at 10,000-22,464 bits
#    - verifies FLINT Gram determinants, byte-identity with stored matrices, and all 5 GP lattice checks
./run_section7_audit.sh --from-scratch
```

See §7 (pp. 37–41) of `Erdos_677_Partial_Results.pdf` for the complete mathematical derivation of the Minkowski bound, local basis checks, homology paths, and differential-residual error bounds.
