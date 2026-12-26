# Rigorous Analysis, Exact Theorems, and Primary-Source Audit for PC-013862

> **Scope disclaimer (honest `partial result`).** The archived computation (`archive/solve.cpp`, `archive/results_0..3.json.gz`) evaluates a dimensionless synthetic two-body $s$-wave Gaussian-pair model with a phenomenological Jastrow-like correlation function, a scalar Yukawa kernel, and a fixed-norm Gaussian contact kernel. It does **not** solve the $A=76$ nuclear many-body problem, does **not** include chiral two- or three-nucleon forces, spin/isospin/tensor operators, or axial-vector form factors, and does **not** resolve the open question of cross-model uncertainty control for $^{76}\mathrm{Ge}$ $0\nu\beta\beta$ decay. Likewise, Theorem 3 analyzes a two-body $^1S_0$ radial Schrödinger benchmark rather than an $A=76$ nucleus.

---

## 1. Archived Model Definition and Forensic Code Audit

For task index $t \in \{0, 1, 2, 3\}$ and row index $i \in \{0, \dots, 8191\}$, `archive/solve.cpp` sets $A = 76$, regulator width $r_0 = 0.30 + 0.16 t \in \{0.30, 0.46, 0.62, 0.78\}\,\mathrm{fm}$, seeds `std::mt19937_64` with
$$\mathrm{seed}(t, i) = (13862 \ll 32) + (t \ll 24) + i,$$
and draws $b = 1.2 + 1.1\,U_1 \in [1.2, 2.3)\,\mathrm{fm}$ and $c = U_2 \in [0, 1)$ from `std::uniform_real_distribution<double>`. With fixed constants $a = 0.85 = 17/20\,\mathrm{fm}$ ($\alpha \equiv a^{-2} = 400/289\,\mathrm{fm}^{-2}$), $\gamma = 0.4 = 2/5\,\mathrm{fm}^{-2}$, and $\mu = 0.06 = 3/50\,\mathrm{fm}^{-1}$, it defines
$$w(r) = r^2 e^{-r^2/b^2}, \qquad g(r) = 1 - c\,e^{-\alpha r^2}(1 - \gamma r^2), \qquad f(r) = g(r)^2,$$
$$k_{r_0}(r) = \frac{e^{-r^2/r_0^2}}{\pi^{3/2} r_0^3}, \qquad l(r) = \frac{e^{-\mu r}}{r},$$
and approximates the six integrals
$$n = \int_0^\infty w\,dr, \quad d = \int_0^\infty w f\,dr, \quad I_p = \int_0^\infty w l\,dr, \quad I_q = \int_0^\infty w f l\,dr, \quad I_z = \int_0^\infty w f k_{r_0}\,dr, \quad I_h = \int_0^\infty w k_{r_0}\,dr$$
by an $N = 65536$ midpoint rule truncated at $R = 12\,\mathrm{fm}$ ($h = R/N = 1.8310546875 \times 10^{-4}\,\mathrm{fm}$), reporting
$$p = \frac{I_p}{n}, \qquad q = \frac{I_q}{d}, \qquad z = \frac{I_z}{d}, \qquad h_{\mathrm{avg}} = \frac{I_h}{n}, \qquad D = \frac{z}{h_{\mathrm{avg}}}.$$

**Defects identified in `archive/solve.cpp` (and fixed in `src/solve_fixed.cpp.gz`):**
1. **Truncated midpoint quadrature ($R = 12\,\mathrm{fm}, N = 65536$):** Introduces an $O(h^2)$ Euler–Maclaurin bias up to $1.829 \times 10^{-9}$ in $p$ and $1.781 \times 10^{-9}$ in $q$ (relative errors $2.072 \times 10^{-9}$ and $2.033 \times 10^{-9}$ across the 32,768 rows), plus a finite-$R$ tail-ratio shift at large $b$.
2. **`setprecision(11)` formatting truncation:** Limits IEEE-754 doubles to 11 significant digits (half-ULP relative bound $5 \times 10^{-11}$), which dominates the archived errors in $z$ ($5.419 \times 10^{-11}$ rel) and $D$ ($4.689 \times 10^{-11}$ rel) as well as the stored input columns $(b, c)$ (up to $4.776 \times 10^{-11}$ rel).
3. **Variable shadowing:** Outer row count `int n = test ? 8 : 8192;` (line 9) is shadowed inside the loop by `double ..., n = 0;` (line 19).
4. **Non-portable headers & constants:** Uses GCC-only `<bits/stdc++.h>` and POSIX `M_PI` (rejected under `-std=c++17 -Wpedantic -Werror`).
5. **Unguarded CLI & I/O:** No `argc < 4` check, unchecked `atoi`, and unchecked `std::ofstream` open/write status.
6. **Dead code:** Unused `normal_distribution<double> norm` / lambda `G`, unused `masses[]`, and unreachable branches for unrelated problem IDs (`14830`, `3730`, `204`, `5311`).

**Bit-exact replay & repair verification:** Compiling `archive/solve.cpp` reproduces all **4/4** decompressed shards (`results_0.json`–`results_3.json`, **32,768 rows**) **byte-for-byte**. The repaired ISO C++17 solver (`src/solve_fixed.cpp.gz`) compiles cleanly under `g++ -O3 -std=c++17 -Wall -Wextra -Wpedantic -Werror`, preserves the exact PRNG seed and draw order, evaluates the exact closed-form integrals in extended precision (`long double`), outputs full 17-digit IEEE-754 round-trip precision, matches 80-dps `mpmath` to $\le 2.098 \times 10^{-14}$ relative error on all 32,768 rows ($p$: $5.829 \times 10^{-16}$, $q$: $7.953 \times 10^{-16}$), and includes `--quad <N> <R> [n_rows]` to reproduce the legacy midpoint sum (shard-0 match $3.924 \times 10^{-11}$ rel, inside `setprecision(11)`).

---

## 2. Theorem 1 — Exact Closed-Form Solution and Quadrature/Tail Error Laws

**Statement.** For all $b > 0$, $r_0 > 0$, $\mu \ge 0$, $a > 0$, $\gamma \in \mathbb{R}$, and $c \in \mathbb{R}$, define $\sigma_k^{-2} = b^{-2} + k\alpha$ and $s_k^{-2} = b^{-2} + r_0^{-2} + k\alpha$ ($k = 0, 1, 2$, $\alpha = a^{-2}$), and define the polynomials
$$P_1(u) = 1 - \frac{3}{2}\gamma u, \qquad P_2(u) = 1 - 3\gamma u + \frac{15}{4}\gamma^2 u^2.$$
Then all six continuum integrals evaluate in exact closed form:
1. **Normalization and pair factor:**
   $$n(b) = \frac{\sqrt{\pi}}{4}\,b^3, \qquad \frac{d(b, c)}{n(b)} = 1 - 2c\,A_1(b) + c^2\,A_2(b), \qquad A_k(b) = \left(\frac{\sigma_k}{\sigma_0}\right)^3 P_k(\sigma_k^2).$$
2. **Contact integrals and algebraic diagnostic ratio:**
   $$h_{\mathrm{avg}}(b, r_0) = \frac{1}{\bigl[\pi(b^2 + r_0^2)\bigr]^{3/2}}, \qquad D(b, r_0, c) = \frac{1 - 2c\,B_1(b, r_0) + c^2\,B_2(b, r_0)}{1 - 2c\,A_1(b) + c^2\,A_2(b)}, \qquad z = h_{\mathrm{avg}}\,D,$$
   where $B_k(b, r_0) = (s_k/s_0)^3 P_k(s_k^2)$. Notably, $D(b, r_0, c)$ is a degree-$(2,2)$ rational function of $c$ and an algebraic function of $(b, r_0)$ containing no $\pi$, exponentials, or error functions.
3. **Yukawa integrals:** Define $K_n(\kappa) = \int_0^\infty u^n e^{-u^2 - 2\kappa u}\,du$, satisfying the exact recurrence
   $$K_0(\kappa) = \frac{\sqrt{\pi}}{2}\,\operatorname{erfcx}(\kappa), \qquad K_1(\kappa) = \frac{1}{2} - \kappa K_0(\kappa), \qquad K_n(\kappa) = \frac{n-1}{2} K_{n-2}(\kappa) - \kappa K_{n-1}(\kappa)\;\;(n \ge 2).$$
   With $\kappa_k = \mu \sigma_k / 2$,
   $$L_0 = \sigma_0^2 K_1(\kappa_0), \qquad L_1 = \sigma_1^2 \bigl[K_1(\kappa_1) - \gamma \sigma_1^2 K_3(\kappa_1)\bigr], \qquad L_2 = \sigma_2^2 \bigl[K_1(\kappa_2) - 2\gamma \sigma_2^2 K_3(\kappa_2) + \gamma^2 \sigma_2^4 K_5(\kappa_2)\bigr],$$
   giving
   $$p(b, \mu) = \frac{L_0}{n(b)} = \frac{2}{\sqrt{\pi}\,b}\bigl[1 - \sqrt{\pi}\,\kappa_0\,\operatorname{erfcx}(\kappa_0)\bigr], \qquad q(b, c, \mu) = \frac{L_0 - 2c\,L_1 + c^2\,L_2}{n(b)\,[1 - 2c\,A_1(b) + c^2\,A_2(b)]}.$$
4. **Exact Euler–Maclaurin midpoint error law:** For the midpoint rule on $[0, R]$ with step $h = R/N$, $\int_0^R \phi - h\sum_{j=0}^{N-1}\phi((j+\frac{1}{2})h) = \frac{h^2}{24}[\phi'(R) - \phi'(0)] + O(h^4)$. Since $w$, $wf$, $wk_{r_0}$, and $wfk_{r_0}$ are even functions, their endpoint derivatives at $r = 0$ vanish identically. By contrast, $(wl)'(0) = 1$ and $(wfl)'(0) = (1 - c)^2$, so the midpoint rule **overestimates** $p$ and $q$ by
   $$p_{\mathrm{mid}} - p_{\infty} = +\frac{h^2}{24\,n(b)} + \delta_{\mathrm{tail},p} + O(h^4), \qquad q_{\mathrm{mid}} - q_{\infty} = +\frac{h^2 (1 - c)^2}{24\,d(b, c)} + \delta_{\mathrm{tail},q} + O(h^4).$$
   For $b = 2.3\,\mathrm{fm}$, the denominator tail fraction $\int_{12}^\infty w\,dr / n(2.3) \approx 9.03 \times 10^{-12}$ exceeds the numerator tail fraction $\int_{12}^\infty wl\,dr / I_p(2.3) \approx 8.16 \times 10^{-13}$ by an order of magnitude, so the finite-$R$ cutoff also shifts $p$ slightly upward.

**Proof sketch.** Direct expansion of $f(r) = 1 - 2c\,e^{-\alpha r^2}(1 - \gamma r^2) + c^2 e^{-2\alpha r^2}(1 - 2\gamma r^2 + \gamma^2 r^4)$ reduces $d$, $I_h$, and $I_z$ to the Gaussian moments $\int_0^\infty r^{2m+2} e^{-r^2/\sigma^2}\,dr = \frac{(2m+1)!!}{2^{m+2}}\sqrt{\pi}\,\sigma^{2m+3}$, producing $P_1, P_2$ and collapsing $I_h / n$ to $[\pi(b^2+r_0^2)]^{-3/2}$ via $s_0^3 / (b^3 r_0^3) = (b^2 + r_0^2)^{-3/2}$. Completing the square in $u^2 + 2\kappa u = (u+\kappa)^2 - \kappa^2$ yields $K_0(\kappa)$; integration by parts using $\frac{d}{du}(-\frac{1}{2}e^{-u^2}) = u e^{-u^2}$ gives the two-term recurrence for $K_n$.

**Machine-checked certification.** Across 8 corner and interior points in $[1.2, 2.3] \times [0.30, 0.78] \times [0, 1]$:
- Independent 55-dps `mpmath.quad` agrees with Theorem 1 to **$\le 7.751 \times 10^{-57}$**.
- Independent 90-dps `python-flint` Arb ball arithmetic agrees with 80-dps `mpmath` to **$\le 5.629 \times 10^{-81}$**.
- Across all **32,768** archived rows, subtracting the predicted Euler–Maclaurin bias collapses the error from $1.829 \times 10^{-9}$ ($p$) and $1.781 \times 10^{-9}$ ($q$) down to **$8.400 \times 10^{-12}$** ($p$) and **$8.337 \times 10^{-12}$** ($q$), consistent with `setprecision(11)` formatting plus the $O(10^{-12})$ tail at $b \approx 2.3\,\mathrm{fm}$.
- Midpoint grid refinement $N \in \{512, 2048, 8192, 32768\}$ on shard 0 yields empirical log–log convergence slope **$-2.0000$** ($-2.000012$).

---

## 3. Theorem 2 — Exact Positivity, Overshoot, Short-Range Quartic Suppression, and Global Bounds

**Statement.** For the archived parameters $\alpha = 400/289\,\mathrm{fm}^{-2}$, $\gamma = 2/5\,\mathrm{fm}^{-2}$, and $\mu = 3/50\,\mathrm{fm}^{-1}$:
1. **Strict Cauchy–Schwarz positivity and denominator monotonicity:** Let $\nu_b$ be the probability measure $d\nu_b(r) = \frac{w(r)}{n(b)}\,dr$ and $g_0(r) = e^{-\alpha r^2}(1 - \gamma r^2)$. Then $A_1 = \mathbb{E}_{\nu_b}[g_0]$, $A_2 = \mathbb{E}_{\nu_b}[g_0^2]$, and
   $$\frac{d(b, c)}{n(b)} = (1 - c A_1)^2 + c^2 \operatorname{Var}_{\nu_b}(g_0) > 0 \qquad \forall\,b > 0,\; c \in \mathbb{R}.$$
   Since $\frac{3}{2}\gamma a^2 = 867/2000 < 1$, we have $A_1(b) > 0$ for all $b > 0$. On $b \in [1.2, 2.3]\,\mathrm{fm}$, the unique global minimum of $d(b,c)/n(b)$ occurs at $c_*(b) = A_1(b)/A_2(b) \ge 2.1742 > 1$, so $d(b, c)/n(b)$ is strictly decreasing on $c \in [0, 1]$.
2. **Exact Jastrow overshoot maximum:** The unique positive critical point of $g_0(r)$ is
   $$r_{\mathrm{over}} = \sqrt{a^2 + \gamma^{-1}} = \frac{\sqrt{1289}}{20} \approx 1.7951323\,\mathrm{fm},$$
   giving $g_0(r_{\mathrm{over}}) = -\frac{289}{1000}\,e^{-1289/289} \approx -0.00334083$ and maximum overshoot $f_{\max}(c = 1) = (1 - g_0(r_{\mathrm{over}}))^2 \approx 1.00669282$ (only $0.67\%$ above $1$).
3. **Small-$r_0$ asymptotic dichotomy (hard-core quartic suppression):** Writing $\varepsilon = s_0^2 = \frac{b^2 r_0^2}{b^2 + r_0^2} = r_0^2 - b^{-2} r_0^4 + O(r_0^6)$, the numerator of $D(b, r_0, c)$ expands as
   $$N(\varepsilon, c) = (1 - c)^2 + 3 c (1 - c)(\alpha + \gamma)\varepsilon + \frac{15}{4} c\bigl[c(\alpha + \gamma)^2 - \alpha(\alpha + 2\gamma)\bigr]\varepsilon^2 + O(\varepsilon^3).$$
   - For any $c \in [0, 1)$, $D(b, r_0, c) \to (1 - c)^2 / (d/n) > 0$ as $r_0 \to 0^+$.
   - At the hard-core point $c = 1$, **both** the $O(1)$ and $O(\varepsilon)$ terms vanish identically, yielding exact quartic suppression:
     $$N(b, r_0, 1) = \frac{15}{4}(\alpha + \gamma)^2 r_0^4 + O(r_0^6), \qquad \frac{15}{4}(\alpha + \gamma)^2 = 11.9360711677\ldots\,\mathrm{fm}^{-4}.$$
   - The crossover between the finite-core and hard-core regimes lies at $1 - c \sim \frac{\sqrt{15}}{2}(\alpha + \gamma) r_0^2$.
4. **Certified global bound $D < 1$ on the domain:** Across $(b, r_0) \in [1.2, 2.3] \times [0.30, 0.78]\,\mathrm{fm}^2$, Arb interval arithmetic over $40 \times 20 = 800$ sub-boxes certifies
   $$\min (B_1 - A_1) \ge 0.2496 > 0, \qquad \min\bigl[2(B_1 - A_1) - (B_2 - A_2)\bigr] \ge 0.2045 > 0.$$
   Hence $N - (d/n) = -c\bigl[2(B_1 - A_1) - c(B_2 - A_2)\bigr] < 0$ for every $c \in (0, 1]$, proving $D(b, r_0, c) < 1$ identically on $[1.2, 2.3] \times [0.30, 0.78] \times (0, 1]$ (with equality iff $c = 0$).
5. **Exact monotonicity & extreme values:** Since $p(b, \mu) = \frac{4}{\sqrt{\pi} b} K_1(\mu b/2)$ and $K_1'(\kappa) = -2 K_2(\kappa) < 0$, $p$ is strictly decreasing in $b$, bounded in $[0.4349996421, 0.8826775681]\,\mathrm{fm}^{-1}$. At the hard-core corners, $q/p$ drops to $0.772683$ ($22.7\%$ suppression at $b = 1.2, c = 1$), whereas $D$ collapses to **$0.060958$** ($93.9\%$ suppression at $b = 2.3, r_0 = 0.30, c = 1$) — a $\sim 15\times$ stronger suppression on the contact term than on the Yukawa integral.

**Verification:** At $b = 1.75\,\mathrm{fm}, r_0 = 10^{-6}\,\mathrm{fm}, c = 1$ (80 dps), $N / r_0^4$ matches $\frac{15}{4}(\alpha+\gamma)^2$ to relative error $6.583 \times 10^{-12}$ ($O(r_0^2)$ subleading correction). The critical point residual $g_0'(r_{\mathrm{over}})$ is $< 10^{-70}$. All 800 Arb interval boxes pass strictly.

---

## 4. Theorem 3 — Dichotomy Between Jastrow Suppression and $^1S_0$ Chiral-EFT Contact Renormalization

**Physical contrast.** In `archive/solve.cpp`, applying a hard-core Jastrow factor ($c = 1$) to the fixed-norm Gaussian regulator $k_{R_S}(r)$ drives the contact diagnostic $D$ to zero as $O(R_S^4)$ ($D(1.75, 0.80, 1) = 0.5277 \to D(1.75, 0.12, 1) = 0.002466$). By contrast, in the leading-order chiral-EFT two-nucleon problem (`arXiv:2612.04528`, Sec. `sec:LOrenorm`), the contact operator $g_\nu^{\mathrm{NN}}$ must be **promoted to LO** to cancel the logarithmic UV divergence of the long-range neutrino-exchange amplitude.

**Controlled radial $^1S_0$ benchmark using PC-13862's own regulator.** We solve the radial $^1S_0$ Schrödinger equation
$$u''(r) + \bigl[k^2 - C_0(R_S)\,k_{R_S}(r)\bigr]\,u(r) = 0, \qquad k_{R_S}(r) = \frac{e^{-r^2/R_S^2}}{\pi^{3/2} R_S^3},$$
for eight cutoffs $R_S \in \{0.80, 0.60, 0.45, 0.35, 0.25, 0.20, 0.15, 0.12\}\,\mathrm{fm}$, tuning the attractive coupling $C_0(R_S)$ (lowest branch, no bound state) to the physical $^1S_0$ inverse scattering length $a_s^{-1} = -8.3\,\mathrm{MeV}$ ($a_s = -23.7743\,\mathrm{fm}$, verbatim from `arXiv:2408.03373`). With scattering normalization $u(r) \to \sin(kr + \delta)/k$ as $r \to \infty$, we evaluate
$$\mathcal{A}_L(p; R_S) = \int_0^\infty u(r)^2 \frac{e^{-\mu r}}{r}\,dr, \qquad \mathcal{M}_S(p; R_S) = \int_0^\infty u(r)^2 k_{R_S}(r)\,dr \qquad (\mu = 0.06\,\mathrm{fm}^{-1}).$$

**Verified scaling laws and renormalization cancellation:**
1. **Universal critical coupling:** $C_0(R_S)/R_S \to -14.861$ at $R_S = 0.12\,\mathrm{fm}$ (approaching the dimensionless critical depth of the 3D Gaussian well at its first zero-energy $s$-wave resonance).
2. **Exact logarithmic UV divergence:** Because $u(r) \simeq -\frac{a_s}{\sqrt{1 + k^2 a_s^2}}$ at $R_S \ll r \ll \mu^{-1}$, $\mathcal{A}_L(p; R_S)$ diverges as
   $$\mathcal{A}_L(p; R_S) = \text{const} - \frac{a_s^2}{1 + k^2 a_s^2}\,\ln R_S + O(R_S).$$
   At $p = 1\,\mathrm{MeV}$ (last four cutoffs $R_S \le 0.25\,\mathrm{fm}$), the fitted slope is **$-558.059\,\mathrm{fm}^2$** ($R^2 = 0.99999998$), matching the exact analytic prediction **$-557.132\,\mathrm{fm}^2$** to **$0.167\%$** (`1.6650e-03`).
3. **Contact growth (opposite to Jastrow $O(R_S^4)$ collapse):** Because $\phi(r/R_S) = u(r)/a_s$ approaches a fixed zero-energy shape, $\mathcal{M}_S(p; R_S)$ grows as $R_S^{-2}$ (**$41.93\times$ increase** from $R_S = 0.80$ to $0.12\,\mathrm{fm}$), and the dimensionless product $\mathcal{M}_S(1\,\mathrm{MeV})\,C_0(R_S)^2 / [a_s^2/(1 + k^2 a_s^2)]$ remains constant at **$13.305$** (relative spread $0.48\%$ across the entire $6.7\times$ cutoff range).
4. **Cutoff-independence restored across momenta:** Matching $g_\nu(R_S) = [\mathcal{A}_L(1\,\mathrm{MeV}; R_S) - \mathcal{A}_{\mathrm{ref}}] / [2\mathcal{M}_S(1\,\mathrm{MeV}; R_S)]$ at the single point $p = 1\,\mathrm{MeV}$ (anchor $R_S = 0.45\,\mathrm{fm}$) collapses the residual cutoff spread of $\mathcal{A}_{\mathrm{ren}}(p) = \mathcal{A}_L(p) - 2 g_\nu(R_S)\mathcal{M}_S(p)$ from **$53.18\%$ to $1.52\%$** at $p = 10\,\mathrm{MeV}$ and from **$78.76\%$ to $2.62\%$** at $p = 50\,\mathrm{MeV}$ (with residual drift consistent with the linear $O(k^2 r_e R_S)$ effective-range shift).

This proves concretely why the archived Jastrow folding model cannot describe the short-range operator renormalization required for controlled $^{76}\mathrm{Ge}$ $0\nu\beta\beta$ predictions.

---

## 5. Theorem 4 — $^{76}\mathrm{Ge}$ Master-Formula Inversion, Cross-Model Spread, and Primary-Source Audit

Using the standard light-Majorana-neutrino-exchange master formula
$$\bigl[T_{1/2}^{0\nu}\bigr]^{-1} = G_{0\nu}\,g_A^4\,|M^{0\nu}|^2 \left(\frac{m_{\beta\beta}}{m_e}\right)^2 \implies m_{\beta\beta} = \frac{m_e}{g_A^2\,|M^{0\nu}|\,\sqrt{G_{0\nu}\,T_{1/2}^{0\nu}}}$$
with $m_e = 0.51099895\,\mathrm{MeV}$, $g_A = 1.27$, and $G_{0\nu}(^{76}\mathrm{Ge}) = 0.237 \times 10^{-14}\,\mathrm{yr}^{-1}$, we audited all five primary arXiv sources plus `arXiv:2612.04528` directly from their extracted LaTeX sources (`data/literature_audit.json`). (Note: `doi.org/10.1103/25tk-nctn` redirected to APS behind Cloudflare and was not bypassed; its PRL citation metadata was verified via `arXiv:2606.09288` `library.bib`, and the combined $^{76}\mathrm{Ge}$ limit $T_{1/2}^{0\nu} > 1.9 \times 10^{26}\,\mathrm{yr}$ is quoted from `arXiv:2606.09288`.)

**Quantitative checks passing:**
- **Belley et al., `arXiv:2308.15634` (PRL 132, 182502, 2024):** $M^{0\nu} = 2.60^{+1.28}_{-1.36}$ gives GERDA ($T_{1/2} > 1.8 \times 10^{26}\,\mathrm{yr}$) $m_{\beta\beta} = 186.56^{+204.62}_{-61.55}\,\mathrm{meV}$ (matches reported $187^{+205}_{-62}\,\mathrm{meV}$) and LEGEND-1000 ($1.3 \times 10^{28}\,\mathrm{yr}$) $21.95^{+24.08}_{-7.24}\,\mathrm{meV}$ (matches reported $22^{+24}_{-7}\,\mathrm{meV}$). The many-body truncation error $\epsilon_{\mathrm{MBT}} = (2.94 + 0.08) - (2.25 - 0.11) = 0.88$ is exact.
- **Horoi & Neacsu, `arXiv:2605.21657` (2026):** BMA mixture weights $(4/6, 1/6, 1/6)$ on Table I's `GCN2850`, `JUN45`, `JJ44b` ensembles yield mean $2.4627$, raw mixture std $0.2348$, and Silverman-KDE-broadened std ($n=200$) $0.2458$ — matching the reported $2.46 \pm 0.25$ (fixed shell-model space, Miller–Spencer SRC, no LO contact term).
- **Nomura, `arXiv:2508.20323` (PLB 871, 139995, 2025):** All **20/20** rows of Tables I and II ($0^+_1 \to 0^+_1$ and $0^+_1 \to 0^+_2$, five isotopes $\times$ RHB/HFB EDFs) satisfy $M^{0\nu} = M_{\mathrm{GT}} - (g_V/g_A)^2 M_{\mathrm{F}} + M_{\mathrm{T}}$ ($g_A = 1.269, g_V = 1$) to $\max |\Delta| = 0.0109$ (2-decimal rounding). For $^{76}\mathrm{Ge}$ ($0^+_1 \to 0^+_1$), configuration mixing shifts $M^{0\nu}$ by $-47.3\%$ (RHB: $2.81 \to 1.48$) and $-23.5\%$ (HFB: $4.05 \to 3.10$).
- **Castillo et al., `arXiv:2408.03373` (2024):** In Table II ($^{76}\mathrm{Ge}$, Argonne SRC, $g_\nu^{\mathrm{NN}} = -1.03\,\mathrm{fm}^2, \Lambda = 349\,\mathrm{MeV}$), the soft-loop sums are $\mathrm{VV} + \mathrm{AA} + \mathrm{CT} = +0.44$ (pnQRPA; total $\mathrm{N^2LO}/\mathrm{LO} = +14.22\%$) and $+0.12$ (NSM; total $\mathrm{N^2LO}/\mathrm{LO} = -4.08\%$), confirming the opposite-sign $\mathrm{N^2LO}$ discrepancy between many-body methods.
- **Jensen inequality & cross-model spread:** For any non-degenerate positive $M^{0\nu}$ distribution, $\mathbb{E}[1/M^{0\nu}] > 1/\mathbb{E}[M^{0\nu}]$ strictly (e.g., ratio $1.0127$ for $\mathrm{Uniform}[2.09, 3.09]$). Across $^{76}\mathrm{Ge}$ models compiled here (`1.48` RHB-IBMCM in `2508.20323` up to `9.02` pnQRPA+SR in `2606.09288` Table I), the spread spans a factor of **$6.095$** in $M^{0\nu}$ and **$37.14$** in $T_{1/2}^{0\nu}$.
- **Exact $^1S_0$ Pauli identity (`arXiv:2612.04528` L1252):** For a contact operator acting on an $S$-wave $nn \to pp$ ($T=1, S=0$) pair, $\boldsymbol{\sigma}_1 \cdot \boldsymbol{\sigma}_2 = -3$, so $M^{\mathrm{AA}}_{\mathrm{GT},sd} = -3\,M_{\mathrm{F},sd}$ identically.

**Seven verbatim upstream typos and inconsistencies documented:**
1. **`arXiv:2308.15634` (`main.tex`, L240):** Prints $G_{0\nu} = 0.237 \times 10^{14}\,\mathrm{yr}^{-1}$ (missing minus sign; should be $10^{-14}\,\mathrm{yr}^{-1}$, a factor of $10^{28}$ exponent typo).
2. **`arXiv:2408.03373` (`main-PLB.tex`, L257):** Lists the $A=124,130,136$ valence orbitals as $0g_{7/2}$, $1d_{5/2}$, $1d_{5/2}$, $2s_{1/2}$ and $0h_{11/2}$ (verbatim LaTeX duplicates $1d_{5/2}$ instead of $1d_{3/2}$).
3. **`arXiv:2606.09288` (`main.tex`, L527, Table II):** Reports `119--139` meV for $^{76}\mathrm{Ge}$ `VS-IMSRG [Belley2024]` at $T_{1/2} > 1.9 \times 10^{26}\,\mathrm{yr}$. Direct conversion of $2.76^{+1.26}_{-1.44} = [1.32, 4.02]$ yields **`117.4–357.7` meV** (off by **$218.7\,\mathrm{meV}$** at the upper edge; even central $M = 2.76$ gives $171.1\,\mathrm{meV}$), while Table III ($1.3 \times 10^{28}\,\mathrm{yr}$) reports `14--42` meV matching direct conversion (`14.2–43.2` meV).
4. **`arXiv:2606.09288` (`main.tex`, L223):** Writes $M_S^{0\nu}$ with prefactor $2 g_\nu^{\mathrm{NN}} / g_A$ (with $g_A^4$ inside $h_S$), differing in $g_A$-power convention from $g_A^{-2}$ in `arXiv:2408.03373` Eq. (117) and `arXiv:2612.04528` Eq. (1238).
5. **`arXiv:2606.09288` (`main.tex`, L162 & L453):** Minor prose typos: `"only constrain only"` and `"the Nat[PDF-587464-2024]"`.
6. **`arXiv:2605.21657` (`76Ge.tex`, L115 vs. L203; L74 vs. L169):** Reports $M_{0\nu}$–$M_{2\nu}$ correlation `"exceeding 0.8"` in Sec. III versus $\rho > 0.9$ in Sec. IV; L74 already states $e_p = 1.5, e_n = 1.1$ for Table I while L169 speaks of `"adjusting effective charges to e_p=1.5 and e_n=1.1"` and lists smaller modified $B(E2)$ values (`0.2127` vs. `0.242` for `GCN2850`).
7. **`arXiv:2612.04528` (`encyclopedia_0nbb.tex`, L1410):** States that VS-IMSRG and IM-GCM on the same Hamiltonian differ by `"approximately 15%"`, whereas `arXiv:2308.15634` L222 reports $2.94(8)$ vs. $2.25(11)$ — a difference of **$23.5\%$** (rel. to VS-IMSRG), **$26.6\%$** (rel. to mean), or **$30.7\%$** (rel. to IM-GCM); even LR-only values ($2.14$ vs. $1.67$) differ by $22.0\%$–$28.1\%$.

---

## 6. Verification Scope and Remaining Open Problem

All checks execute reproducibly via `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (emitting `check_output.txt`) and `PYTHONDONTWRITEBYTECODE=1 bash verify.sh --tamper` (**14/14** assertion-specific rejections). The core open problem of `PC-013862` — obtaining controlled, quantified agreement across different nuclear interactions and many-body methods for $^{76}\mathrm{Ge}$ $0\nu\beta\beta$ decay (including consistent higher-order chiral forces, many-body truncations, and nonperturbative matching of $g_\nu^{\mathrm{NN}}$) — remains unresolved.
