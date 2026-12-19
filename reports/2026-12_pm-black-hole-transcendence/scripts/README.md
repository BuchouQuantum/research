# Reproducible Verification Suite (`scripts/`)

This directory contains the self-contained, read-only Python verification suite accompanying the manuscript *Arithmetic Monodromy, Motivic Galois Groups, and the Post-Minkowskian Transcendence Hierarchy for Binary Black-Hole Scattering*.

All scripts are deterministic (no random number generation) and require Python 3.10+ with `sympy` and `mpmath`.

## Quick Start (Read-Only)

Run both suites via the unified driver (writes no files, completes in ~10–15 s with zero `SKIP` lines):

```bash
python3 -B scripts/run_verify.py
python3 -B scripts/verify_stage2_upgrades.py
```

Or run each suite directly from `scripts/`:

1. **Frobenius trace, local-$\mathbb{Q}_2$, and certificate replay suite (`verify.py`)** (~4 s):
   ```bash
   (cd scripts && python3 -B verify.py --check)
   ```
   Recomputes all 109 (`1SF`) and 94 (`2SF`) Frobenius polynomials across 9 rational velocities and good primes $p \le 53$, verifies 218/218 `1SF` traces against Greene's finite-field hypergeometric sum, checks Weil bounds, Mazur divisibility $p \mid b$, strong Hensel witnesses, mod-$2^k$ lifting trees, 35-order cyclotomic resultants (with SymPy cross-check), independent $p = 11$ 4-loop banana recount, and exact byte-level SHA-256 replay of `certificate.json` and `details.json`.

2. **Full 5-part hardened symbolic and arithmetic hierarchy suite (`verify_full_hierarchy.py`)** (~6–10 s):
   ```bash
   (cd scripts && python3 -B verify_full_hierarchy.py)
   ```
   Optional flag `--anc-4pm PATH` (also accepted by `run_verify.py`) verifies the external `[DKLNP23]` ancillary polynomials $h_2, h_3, h_4$ when a local copy of `anc-4pm.m` is supplied.
   - **Suite [1/5] (4PM)**: Landen 2-isogeny (1st- and 2nd-kind differentials), normalized discriminant $D_0$, strict positivity $Q_{4\mathrm{PM}}(\gamma) > 0$ endpoint polynomials, Nesterenko modular identities ($E_2, E_4, E_6$) to $< 10^{-55}$, unique rational CM parameter $m = 1/2$ ($\gamma = 3$), exact $Q_{4\mathrm{PM}}(3)$ (residual $\approx 1.16 \times 10^{-69}$), CM eigenbasis action, and ordered-prime non-isogeny.
   - **Suite [2/5] (5PM-2SF Baikov, $\eta = 1$, Continuation & Involution)**: Bidirectional FMW octic Baikov map, exact lower-triangular 3-form Jacobian ($\Omega' = -\frac{1}{2}\Omega_{\mathrm{Jac}}$), 6th-order PF ODE certificate with explicit $n = 0, 1, 2$ initial checks, PF pullback $\mathcal{L}_2^{(4)} \leftrightarrow \mathcal{L}_{\mathrm{Had}}^{(4)}$, finite-field traces at $\rho = 2$ for $p = 5, 7, 11, 13$ certifying $\eta = 1$, ordinary point $\rho = -1$, and the hidden 2SF involution $y = (1 - x)/(1 + x)$ including self-adjointness, Frobenius twists ($x = 1/2, y = 1/3$), and $2\pi^3 \mathcal{B}(f, g) = -1$ to $< 10^{-20}$.
   - **Suite [3/5] (Unified Two-Prime $\mathrm{GSp}_4$ & Banana $V_{\mathrm{ban}}(27)$)**: Fresh adaptive-precision recomputation of `1SF` $(7, 17)$, double-$D_8$ backup $(7, 97)$, `2SF` $(11, 17)$, explicit 4 roots and 17-adic valuations of $P_{17}^{(1)}$, $p = 17$ resultant + mod-37 gcd, and full $V_{\mathrm{ban}}(27) = e_{\mathrm{sgn}} H^3(\widehat{X}_{27})$ verification ($\overline{C}_{27}$ discriminant & $p = 11, 19$ counts, $O(q^2)$ recount certifying $(11, 19)$ $\mathrm{GSp}_4$, self-adjointness of $\mathcal{L}_{\mathrm{ban}}^{(4)}$, $R_6(f^5) = 0$, and Hasse–Witt congruences mod $11, 19$).
   - **Suite [4/5] (Apéry K3, All-Rational Theorem 6.3 & $M_{\mathrm{all}} = 1309$)**: $\operatorname{Sym}^2(\mathcal{L}_A^{(2)}) = \mathcal{L}_A^{(3)}$, explicit back-substituted exact-derivative Gauss–Manin proof of $\mathcal{L}_A^{(2)}[\omega] = 0$, Zeilberger telescoping + boundary checks, Vélu 6-isogeny with exact twist $-6$, symbolic $c_4, \Delta$ expansions + 7 adaptive-precision Hensel checks across 6 velocities illustrating $v_{\mathfrak{p}}(j) = -6e < 0$ (full proof for all $p \mid b$ in paper Theorem 6.3), $p = 31, 53, 5$ cross-checks, and 45/45 CY3 separation at $p = 43$ for both the primary $M_{\mathrm{all}} = 1309$ sequence and the legacy $M = 2{,}150{,}687$ sequence.
   - **Suite [5/5] (Derived PF Series, Orbit Geometry & Griffiths Laws)**: Section 6.3 series expansions ($\widehat{\alpha}_1, \widehat{Y}_1$) derived directly from $\mathcal{L}_1^{(4)}$ and $\mathcal{L}_2^{(4)}$, $\mathrm{Sp}_4(\mathbb{C})$ Jacobian $-\frac{2\widehat{\alpha}_1\widehat{Y}_1}{b^5}$, $\Psi(P) = P^T J P$ Jacobian rank 6, exact Euler identity $\theta_z Q_A = 2 w_0 \mathcal{L}_A^{(3)} w_0$, and 4PM Legendre K3 Griffiths conservation law.

## Module Inventory

- `run_verify.py`: Read-only top-level runner for both suites (supports `--suite` and optional `--anc-4pm`).
- `verify.py`: Multi-prime Frobenius engine and byte-level certificate replayer.
- `verify_full_hierarchy.py`: Five-part hardened symbolic and arithmetic end-to-end verification suite.
- `verify_stage2_upgrades.py`: Standalone verification of the $M = 221$ minimal two-prime congruence family, the $5\mathrm{PM}$-$1\mathrm{SF}$ symbolic Chebyshev covariance step and order-$10$ series/covariance check (full-interval analytic proof in paper Section 6.3), and the $P(A_4)$ 120-cone toric localization intersection minor ($-4{,}657{,}835{,}508{,}480$).
- `traces.py`, `models.py`, `local_tests.py`, `ratios.py`, `classes.py`: Shared exact arithmetic modules.
- `certificate.json`, `details.json`: Certified Frobenius polynomials, local invariants, and congruence witnesses.
- `results_summary.md`: Concise tabular summary of certified outputs.
