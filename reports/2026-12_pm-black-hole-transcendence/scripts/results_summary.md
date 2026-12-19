# Computational Verification Summary (`results_summary.md`)

All results below are deterministically reproduced in ~10–15 seconds (read-only, zero `SKIP` lines) by running:

```bash
python3 -B scripts/run_verify.py
```

---

## 1. Byte-Level Frobenius Replay (`verify.py --check`)

- **Certified replay SHA-256 (`details.json`)**: `be82734e88e3a8548716e9197264e117d8cbbbb7a7ff5dcaca394dcb12bb9123`
- **Good Frobenius polynomials verified**: 109 (`5PM-1SF`) + 94 (`5PM-2SF`) = **203 total** across 9 rational velocities and good primes $p \le 53$.
- **Universal checks passed**:
  - Weil bounds: 109/109 (1SF), 94/94 (2SF)
  - Mazur divisibility ($p \mid b$): 109/109 (1SF), 94/94 (2SF)
  - Greene finite-field hypergeometric cross-check (`1SF`, both $p$ and $p^2$): **218/218** exact matches
  - Power-regularity: 108/109 (1SF; single exception $x = 1/3, p = 31$), 93/94 (2SF; single exception $x = 3/4, p = 47$)
- **Exact congruence classes certified**:
  - `1SF` disjoint: $M = 119 = 7 \cdot 17$, primes $(7, 17)$
  - `2SF` disjoint: $M = 187 = 11 \cdot 17$, primes $(11, 17)$
  - **Primary 4-sector joint congruence class $\mathcal{V}_{\mathrm{all}}(1309)$** (via Theorem 6.3 all-rational Apéry non-CM/non-isogeny): $M_{\mathrm{all}} = 7 \cdot 11 \cdot 17 = 1309$, $2a \equiv b \pmod{1309}$ (height natural density $\prod_{p\mid 1309} \frac{1}{p+1} = \frac{1}{1728}$, shrinking the earlier $p = 31, 53$ modulus $2{,}150{,}687$ by a factor of $1643$). Independently, Proposition 7.1 and Lemma 7.2 upgrade the **locus of rational velocities realizing the exact 27-dimensional 4-sector monodromy** to a height natural density $100\%$ subset of $(0, 1) \cap \mathbb{Q}$ (exception count $O(B)$ out of $\frac{3}{\pi^2} B^2$).

---

## 2. Core Certified Frobenius Polynomials and Local $\mathbb{Q}_2$ Invariants

Conventions: $P_p(X) = X^4 - a X^3 + b X^2 - a p^3 X + p^6$, $d_1 = a^2 - 4b + 8 p^3$, $d_3 = (b + 2 p^3)^2 - 4 p^3 a^2$, $B = [d_1] \in \mathbb{Q}_2^\times/\mathbb{Q}_2^{\times 2}$. At $x = 1/2$, the 5PM-2SF parameters are $\rho = -9/16$, $D = 1 + \rho = 7/16$, and $W = \frac{4\rho}{(1 + \rho)^2} = -\frac{576}{49}$.

| Sector (at $x = 1/2$ or $t = 27$) | Prime $p$ | $(a, b)$ | Global Galois | $B(P_p)$ | $\mathcal{C}(P_p)$ | Role |
| --- | --- | --- | --- | --- | --- | --- |
| `5PM-1SF` ($t = 1/16$) | $7$ | $(-16, 238)$ | $D_8$ | $[2]$ | $\{[1], [2]\}$ | Primary `1SF` $\mathrm{GSp}_4$ |
| `5PM-1SF` ($t = 1/16$) | $17$ | $(36, -3162)$ | transitive $V_4$ | $[5]$ | $\{[3], [7]\}$ | Primary `1SF` $\mathrm{GSp}_4$ + `1SF`/`2SF` sep. |
| `5PM-1SF` ($t = 1/16$) | $97$ | $(452, -11834)$ | $D_8$ | $[5]$ | $\varnothing$ | Double-$D_8$ backup `(7, 97)` |
| `5PM-2SF` ($W = -576/49$) | $11$ | $(24, 2486)$ | $D_8$ | $[5]$ | $\{[1], [5]\}$ | Primary `2SF` $\mathrm{GSp}_4$ + Banana sep. |
| `5PM-2SF` ($W = -576/49$) | $17$ | $(-124, 8806)$ | $D_8$ | $[3]$ | $\varnothing$ | Primary `2SF` $\mathrm{GSp}_4$ + `1SF`/`2SF` sep. |
| $V_{\mathrm{ban}}(27) = e_{\mathrm{sgn}} H^3(\widehat{X}_{27})$ | $11$ | $(32, 22)$ | $D_8$ | $[5]$ | $\{[1], [5]\}$ | Banana $\mathrm{GSp}_4$ + `5PM` sep. at $p=11$ |
| $V_{\mathrm{ban}}(27) = e_{\mathrm{sgn}} H^3(\widehat{X}_{27})$ | $19$ | $(-12, 1558)$ | $D_8$ | $[1]$ | $\varnothing$ | Banana $\mathrm{GSp}_4$ via `(11, 19)` |

*(Note on the 4-loop banana threefold $\widehat{X}_{27}$: the full 12-dimensional cohomology $H^3(\widehat{X}_{27}) \simeq (\mathrm{sgn} \otimes V_{\mathrm{ban}}(27)) \oplus ((\mathrm{Std}\otimes\mathrm{sgn}) \otimes H^1(\overline{C}_{27})(-1))$ has characteristic polynomials $P_{11}^{\mathrm{ban}}(X)(X^2 + 1331)^4$ at $p = 11$ ($a_{11}(\overline{C}_{27}) = 0$) and $P_{19}^{\mathrm{ban}}(X)(X^2 - 38X + 6859)^4$ at $p = 19$ ($a_{19}(\overline{C}_{27}) = 2$); both elliptic factors are coprime to $P_p^{\mathrm{ban}}(X)$.)*

---

## 3. Five-Part Hardened Symbolic & Arithmetic Suite Highlights (`verify_full_hierarchy.py`)

1. **Suite `[1/5]` (4PM Positivity, Nesterenko, CM $\gamma = 3$)**:
   - Landen 2-isogeny pullbacks verified symbolically for both 1st- and 2nd-kind differentials.
   - $\operatorname{disc}(Q_{4\mathrm{PM}}) = \frac{9}{1024 s^8}(1440000 u^3 + 895800 u^2 + 111351 u + 81796) > 0$, plus strict positivity endpoint identities confirming $Q_{4\mathrm{PM}}(\gamma) > 0$ for all real $\gamma > 1$.
   - Nesterenko modular identities expressing $E_2(q), E_4(q), E_6(q)$ in terms of $K(m)/\pi, E(m)/\pi$ verified to $< 10^{-55}$ across 4 moduli.
   - $Q_{4\mathrm{PM}}(3) = 18.74151905010994810780692\dots$ (70-digit closed-form residual $= 1.159 \times 10^{-69} < 10^{-60}$), CM eigenbasis action, and ordered-prime non-isogeny across the first 15 odd primes.
   - Optional `--anc-4pm PATH` hook for external `anc-4pm.m` verification when supplied.
2. **Suite `[2/5]` (5PM-2SF Baikov, $\eta = 1$, Global Continuation & Hidden 2SF Involution)**:
   - Exact bidirectional FMW octic Baikov transformation $(p, q, y) \leftrightarrow (m, v, X, h, r, g)$, lower-triangular 3-form Jacobian ($\Omega' = -\frac{1}{2}\Omega_{\mathrm{Jac}}$), and 6th-order polynomial ODE certificate (including explicit $n = 0, 1, 2$ initial checks) proving $\mathcal{L}_2^{(4)} f' = 0$.
   - Finite-field traces at $\rho = 2$ ($D = 3$): $T'_p(2) = \chi_p(3) T_p(W)$ matches at $p = 5$ ($-4$), $p = 7$ ($16$), $p = 11$ ($-64$), and $p = 13$ ($-52$), forcing $\eta = 1$.
   - Ordinary-point verification at $\rho = -1$ ($\rho^4(1-\rho)^3 = 8 \ne 0$), self-adjointness of $(1-\rho)^{-2}\mathcal{L}_2^{(4)}$, Frobenius twist $P_{p, 1/3}(X) = P_{p, 1/2}(\chi_p(-1) X)$ across odd primes, and Lagrange bilinear identity $2\pi^3 \mathcal{B}(f, g) = -1$ verified to $< 10^{-20}$ at $\rho = -1$ and $\rho = -9/16$.
3. **Suite `[3/5]` (Unified $\mathrm{GSp}_4$, $p = 17$ Hand-Checks & Banana $V_{\mathrm{ban}}(27)$)**:
   - Fresh adaptive-precision recomputation of 1SF $(7, 17)$, double-$D_8$ backup $(7, 97)$, 2SF $(11, 17)$, explicit 4 roots and 17-adic valuations $\{0, 1, 2, 3\}$ of $P_{17}^{(1)}$, and $p = 17$ separation resultant mod-37 gcd $= 1$.
   - Self-contained $V_{\mathrm{ban}}(27) = e_{\mathrm{sgn}} H^3(\widehat{X}_{27})$ verification: $\overline{C}_{27}$ Weierstrass discriminant $4096 t^2 (t - 9)(t - 1)^3$, $p = 11, 19$ elliptic counts ($a_{11} = 0, a_{19} = 2$) with $\gcd = 1$, $O(q^2)$ recount certifying $(11, 19)$ $\mathrm{GSp}_4$, self-adjointness of $\mathcal{L}_{\mathrm{ban}}^{(4)}$ ($B_{\mathrm{ban}} = -28z + 544z^2 - 900z^3$), $R_6(f^5) = 0$, and Hasse–Witt congruences mod $11, 19$.
4. **Suite `[4/5]` (Apéry K3, All-Rational Theorem 6.3 & 4-Sector $M_{\mathrm{all}} = 1309$ Sequence)**:
   - Explicit back-substituted exact-derivative Weierstrass Gauss–Manin proof of $\mathcal{L}_A^{(2)}[\omega] = 0$, Zeilberger telescoping (interior + boundaries $k = n+1, n = 0$), and Vélu 6-isogeny with exact twist $-6$.
   - Symbolic $c_4(-1 + d), \Delta(-1 + d)$ expansions and adaptive-precision Hensel checks verifying $v_{\mathfrak{p}}(j(E_{x^2}^{\mathrm{Ap}})) = -6e < 0$ at the selected prime $\mathfrak{p} \mid p$ where $u_+ \equiv -1 \pmod{\mathfrak{p}}$ across 7 $(x, p)$ test pairs covering 6 velocities (including $p = 2, 3$ and non-$M_{\mathrm{all}}$ velocities such as $x = 1/189, 9/16$; the full analytic proof of $v_{\mathfrak{p}}(j(E_+)) = -6e < 0$ for all $p \mid b$ is given in paper Theorem 6.3, while the conjugate split-prime valuation $-4e < 0$ is not required for Theorem 6.3 and is neither proved there nor evaluated in this script), plus $p = 31, 53, 5$ cross-checks.
   - Explicit 5-velocity sequence in $\mathcal{V}_{\mathrm{all}}(1309)$ (`1/2, 1/3929, 1/7856, 1/10474, 1/13092`): **45/45** CY3 pairs separated at $p = 43$ (alongside the legacy $M = 2{,}150{,}687$ sequence `1/2, 1/12904124, 1/15054811, 1/17205498, 1/23657559`, also 45/45).
5. **Suite `[5/5]` (Derived PF Series, Orbit Geometry & Griffiths Laws)**:
   - Section 6.3 series expansions ($\widehat{\alpha}_{1,1\mathrm{SF}}, \widehat{Y}_{1,1\mathrm{SF}}, \widehat{\alpha}_{1,2\mathrm{SF}}, \widehat{Y}_{1,2\mathrm{SF}}$) derived directly from $\mathcal{L}_1^{(4)}$ and $\mathcal{L}_2^{(4)}$ (zero hardcoded coefficients), $\mathrm{Sp}_4(\mathbb{C})$ Jacobian $-\frac{2\widehat{\alpha}_1\widehat{Y}_1}{b^5}$, $\Psi(P) = P^T J P$ Jacobian rank $6$, exact Euler identity $\theta_z Q_A = 2 w_0 \mathcal{L}_A^{(3)} w_0$, and 4PM Legendre K3 Griffiths conservation law all verified symbolically.
