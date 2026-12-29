# PC-768: Exact Spherical SFT Dipole Theory, MMSE/Power Bounds, Live SILSO/WSO Cycle 21–25 Benchmark, and Primary-Source Audits

**Problem:** `PC-768` (`PC-000768`) — *Physics-based prediction of the next solar cycle's peak amplitude*  
**Claim:** `partial result` (the full open problem remains unsolved)

---

## 1. Honest Scope and Open Problem Statement

`PC-768` asks whether a physics-based solar-dynamo forecasting system initialized with observed solar magnetism and transport can produce repeatable, calibrated predictions of the next cycle's peak smoothed sunspot number before that cycle begins, despite incomplete observations and surface flux-emergence fluctuations.

This work is strictly a **partial result**. It does **not** build or validate a 3D operational solar-dynamo forecasting system with assimilated magnetograms. Remaining open requirements include:

1. Direct high-latitude / polar-orbit magnetograph measurements to suppress line-of-sight projection and Zeeman-saturation biases near the poles.
2. Continuous helioseismic measurements of cycle-to-cycle variations in the deep meridional return flow.
3. Assimilation of full non-bipolar / $\delta$-spot active-region morphology beyond symmetric bipoles.
4. Additional independent solar cycles (Cycle 26 and beyond) to achieve adequate statistical power and narrow out-of-sample prediction intervals.

---

## 2. Theorem 1 — Exact Spherical Sturm–Liouville / Kramers Theory of the 1D SFT Asymptotic Dipole Factor

### 2.1 Self-Adjoint Reduction and Signed Flux Conservation

Consider the azimuthally averaged 1D spherical surface flux transport (SFT) equation without radial decay ($\tau = \infty$) for $B(\lambda, t) = \langle B_r \rangle(\lambda, t)$ on heliographic latitude $\lambda \in [-\pi/2, \pi/2]$ with antisymmetric poleward meridional flow $u(-\lambda) = -u(\lambda)$ and supergranular diffusivity $\eta > 0$:

$$\frac{\partial B}{\partial t} = \mathcal{L} B = \frac{1}{\cos\lambda}\frac{\partial}{\partial\lambda}\!\left[\cos\lambda\left(-\frac{u(\lambda)}{R_\odot} B + \frac{\eta}{R_\odot^2}\frac{\partial B}{\partial\lambda}\right)\right].$$

Define the dimensionless meridional-flow potential

$$\Phi_u(\lambda) = \frac{R_\odot}{\eta}\int_0^\lambda u(s)\,\mathrm{d}s, \qquad \Phi_u(0) = 0, \qquad \Phi_u(-\lambda) = \Phi_u(\lambda).$$

**Proof (verified symbolically in SymPy `T1.1`–`T1.3`, `T1.8a`–`T1.8b`, zero residual):**

1. Since $\Phi_u'(\lambda) = R_\odot u(\lambda)/\eta$, the flux equals $\frac{\eta}{R_\odot^2} e^{\Phi_u(\lambda)}\partial_\lambda(e^{-\Phi_u(\lambda)} B)$.
2. Setting $B(\lambda, t) = e^{\Phi_u(\lambda)}\psi(\lambda, t)$ transforms the PDE into the self-adjoint Sturm–Liouville form
   $$w(\lambda)\frac{\partial\psi}{\partial t} = \frac{\eta}{R_\odot^2}\frac{\partial}{\partial\lambda}\!\left[w(\lambda)\frac{\partial\psi}{\partial\lambda}\right], \qquad w(\lambda) = \cos\lambda\,e^{\Phi_u(\lambda)}.$$
3. The operator is negative semi-definite in $L^2(w\,\mathrm{d}\lambda)$ with exact even equilibrium eigenfunction $\psi_0 \equiv 1$ ($B_0 = e^{\Phi_u(\lambda)}$, decay rate $\gamma_0 = 0$).
4. Because $\cos(\pm\pi/2) = 0$, the signed global flux is conserved identically: $\frac{\mathrm{d}}{\mathrm{d}t}\int_{-\pi/2}^{\pi/2} B\cos\lambda\,\mathrm{d}\lambda = 0$.

### 2.2 Zero-Free-Parameter Kramers Formula for Arbitrary $u(\lambda)$

For the fundamental odd (dipolar) eigenmode $\psi_1(-\lambda) = -\psi_1(\lambda)$ with decay rate $\gamma_1 > 0$, integrating the Sturm–Liouville equation from $\lambda$ to $\pi/2$ with zero-flux polar boundary condition gives

$$w(\lambda)\psi_1'(\lambda) = \frac{\gamma_1 R_\odot^2}{\eta}\int_\lambda^{\pi/2} w(s)\psi_1(s)\,\mathrm{d}s.$$

In the high-$\mathrm{Rm}_0$ regime ($\mathrm{Rm}_0 = R_\odot^2\Delta_u/\eta$, $\Delta_u = R_\odot^{-1}u'(0)$), $w(s)$ concentrates strongly in the polar cap where $\psi_1(s) \simeq 1$. Defining $J(\lambda) = \int_\lambda^{\pi/2} \cos s\,e^{\Phi_u(s)}\,\mathrm{d}s$, $J_0 = J(0)$, and $D_{\mathrm{den}} = \int_0^{\pi/2} \sec\lambda\,e^{-\Phi_u(\lambda)} J(\lambda)\,\mathrm{d}\lambda$ (convergent at $\lambda \to \pi/2$ because $J(\lambda) = O((\pi/2-\lambda)^2)$), we obtain closed-form, zero-free-parameter expressions for both the fundamental dipolar decay rate and the asymptotic axial-dipole amplification factor $f_\infty = \delta D_\infty / \delta D_1$:

$$\gamma_1^{\mathrm{KM}} = \frac{\eta}{R_\odot^2}\frac{J_0}{D_{\mathrm{den}}}, \qquad c_{\mathrm{cap}} = \frac{3\int_0^{\pi/2} e^{\Phi_u(\lambda)}\sin\lambda\cos\lambda\,\mathrm{d}\lambda}{J_0},$$

$$f_\infty^{\mathrm{KM}}(\lambda_0) = \frac{c_{\mathrm{cap}}}{3\cos^2\lambda_0}\,\frac{e^{-\Phi_u(\lambda_0)} J(\lambda_0)}{D_{\mathrm{den}}}.$$

In the low-latitude Cartesian limit ($u = R_\odot\Delta_u\lambda$, $\cos\lambda \to 1$, $J(\lambda) \simeq J_0$ inside the equatorial layer), $D_{\mathrm{den}}/J_0 \to \int_0^\infty e^{-\mathrm{Rm}_0\lambda^2/2}\,\mathrm{d}\lambda = \sqrt{\pi/(2\mathrm{Rm}_0)}$, recovering Petrovay, Nagy & Yeates (2020) `arXiv:2009.02299v1` Eq. (25) with $n \to \infty$ (SymPy `T1.5`–`T1.7b`, zero residual).

### 2.3 Cross-Check Against Independent ISO C++17 Conservative SFT PDE

We solved the 1D spherical SFT PDE independently in ISO C++17 using a conservative Scharfetter–Gummel finite-volume discretization ($N = 360$ uniform $0.5^\circ$ cells, damped Crank–Nicolson $\theta = 0.55$, $\Delta t = 0.02\,\mathrm{yr}$, narrow bipole $\sigma_0 = 1^\circ$, separation $2^\circ$, evolved to $t = 12\,\mathrm{yr}$). All four flow profiles from Petrovay, Nagy & Yeates (2020) were tested:

- **Flow 1:** $u(\lambda) = u_0\sin(2\lambda)$, exact $\Phi_u(\lambda) = (R_\odot u_0/\eta)\sin^2\lambda$.
- **Flow 2:** Dead-zone profile $u(\lambda) = u_0\sin(\pi\lambda/75^\circ)$ for $|\lambda| < 75^\circ$, else $0$.
- **Flow 3:** Lemerle & Charbonneau (2017), $u(\lambda) = (u_0/0.82)\,\mathrm{erf}(7\cos\lambda)\,\mathrm{erf}(\sin\lambda)$.
- **Flow 4:** Wang (2017), $u(\lambda) = 1.08\,u_0\tanh(\lambda/6^\circ)\cos^2\lambda$.

| Flow ($u_0$ [m/s], $\eta$ [$\mathrm{km^2/s}$]) | $\mathrm{Rm}_0$ | Max rel. flux err | $\tau_1^{\mathrm{KM}}$ [yr] | PNY20 Eq. (25) $f(0^\circ)$ | $f^{\mathrm{KM}}(0^\circ)$ | $f^{\mathrm{PDE}}(0^\circ)$ | Rel. diff $0^\circ$ | Rel. diff $5^\circ$ | Rel. diff $10^\circ$ | Rel. diff $20^\circ$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Flow 1 ($11.0, 250$) | $61.222$ | $9.55\times10^{-15}$ | $1.97\times10^{14}$ | $6.2430$ | $6.0335$ | $5.9623$ | $-1.18\%$ | $-0.61\%$ | $+1.05\%$ | $+6.96\%$ |
| Flow 1 alt ($14.5, 300$) | $67.251$ | $1.87\times10^{-15}$ | $3.18\times10^{15}$ | $6.5432$ | $6.3439$ | $6.2614$ | $-1.30\%$ | $-0.62\%$ | $+1.38\%$ | $+8.55\%$ |
| Flow 2 ($11.0, 250$) | $73.466$ | $5.36\times10^{-15}$ | $1.09\times10^{12}$ | $6.8389$ | $6.3898$ | $6.2989$ | $-1.42\%$ | $-0.61\%$ | $+1.75\%$ | $+9.70\%$ |
| Flow 3 ($17.0, 600$) | $27.124$ | $6.14\times10^{-15}$ | $5.96\times10^{9}$ | $4.1555$ | $3.9740$ | $3.9539$ | $-0.51\%$ | $-0.39\%$ | $-0.06\%$ | $+1.16\%$ |
| Flow 4 ($11.0, 250$) | $315.697$ | $1.47\times10^{-14}$ | $8.15\times10^{10}$ | $14.1767$ | $12.2304$ | $11.5156$ | $-5.85\%$ | $+6.07\%$ | $+18.57\%$ | $+33.88\%$ |

Two physical consequences follow immediately:

1. **Flow 4 breakdown explained:** At $0^\circ$, PNY20 Eq. (25) overestimates the spherical PDE by $+23.1\%$ for Wang's low-latitude flow, whereas our zero-free-parameter Kramers formula captures the rapid curvature suppression to within $-5.8\%$ (the remaining difference comes from finite source width $\sigma_0 = 1^\circ$ vs $\lambda_R^{\mathrm{cart}} = 3.225^\circ$, since $\lambda_R/\sqrt{\lambda_R^2 + \sigma_0^2} = 0.955$).
2. **Virtually infinite $\tau = \infty$ dipole memory:** Across Flows 1–4, $\tau_1^{\mathrm{KM}} \ge 5.96\times10^9\,\mathrm{yr}$ (for Flow 1, $\tau_1^{\mathrm{KM}} \approx 2\times10^{14}\,\mathrm{yr}$). Over $t \in [12, 20]\,\mathrm{yr}$, the true decay $e^{-\gamma_1 t} - 1 \sim 10^{-14}$ falls below IEEE-754 double round-off in the PDE solver, which is why the raw 8-yr PDE decay estimate hits round-off noise (recorded faithfully in `data/cpp17_crosscheck.json`).

---

## 3. Theorem 2 — Illustrative Linear-Gaussian MMSE Algebra (Assumed Parameters; Structural Dependence Sensitivity)

> **Scope clarification (Revision 2):** This section is strictly an **illustrative linear-Gaussian calculation with assumed parameters**, **not** an empirical or calibrated solar-cycle forecasting bound. Earlier claims of an operational "irreducible error floor," a "lead-time horizon," unshrunk regression being "worse than persistence" at $\sigma_{\mathrm{rem}} = 1.2\,\mathrm{G}$, and the Section 5.3 Cycle 26 inference from Theorem 2 are **withdrawn**. As shown empirically in Section 5.3, the WSO record has only $N = 4$ cycles (Cycles 22–25) with lead-profile coverage at $\tau = 1\text{–}5\,\mathrm{yr}$, which is far too small to calibrate $\sigma_{\mathrm{rem}}(\tau)$ or distinguish between competing independence assumptions.

Consider two competing linear-Gaussian covariance structures relating the polar field observed at lead time $\tau$, the final minimum dipole $D_{\min}$ (assumed mean $\mu_D$, variance $\sigma_D^2$), and the next peak $S_{n+1} = \beta D_{\min} + \varepsilon_{\mathrm{dyn}}$ (variance $\sigma_S^2 = \beta^2\sigma_D^2 + \sigma_{\mathrm{dyn}}^2$, independent $\varepsilon_{\mathrm{dyn}}$ and $\eta_{\mathrm{obs}}$):

- **Model A — Errors-in-variables (EIV; original `T2`):** $D_{\mathrm{obs}}(t) = D_{\min} - \Delta D_{\mathrm{rem}} + \eta_{\mathrm{obs}}$ with $\mathrm{Cov}(D_{\min}, \Delta D_{\mathrm{rem}}) = 0$ (which implies $\mathrm{Cov}(D_{\mathrm{obs}}, \Delta D_{\mathrm{rem}}) = -\sigma_{\mathrm{rem}}^2$). SymPy (`T2.1`–`T2.5`, zero residual) yields:
  $$w_A^* = \frac{\beta\sigma_D^2}{\sigma_D^2 + \sigma_{\mathrm{rem}}^2 + \sigma_{\mathrm{obs}}^2}, \qquad \frac{\partial^2\mathrm{MSE}_A}{\partial w^2} = 2(\sigma_D^2 + \sigma_{\mathrm{rem}}^2 + \sigma_{\mathrm{obs}}^2) > 0,$$
  $$\rho_{\max,A} = \frac{\rho_0}{\sqrt{1 + (\sigma_{\mathrm{rem}}^2 + \sigma_{\mathrm{obs}}^2)/\sigma_D^2}}, \qquad \mathrm{MSE}_A(w_A^*) = \sigma_S^2(1 - \rho_{\max,A}^2), \qquad \mathrm{MSE}_A(\beta) - \mathrm{MSE}_A(w_A^*) = \frac{\beta^2(\sigma_{\mathrm{rem}}^2 + \sigma_{\mathrm{obs}}^2)^2}{\sigma_D^2 + \sigma_{\mathrm{rem}}^2 + \sigma_{\mathrm{obs}}^2},$$
  where $\rho_0^2 = \beta^2\sigma_D^2/\sigma_S^2$. For lag-1 autocorrelation $\rho_1$ ($\mathrm{MSE}_{\mathrm{pers}} = 2\sigma_S^2(1 - \rho_1)$), $\mathrm{MSE}_A(w_A^*) < \mathrm{MSE}_{\mathrm{pers}} \iff \rho_{\max,A}^2 > 2\rho_1 - 1$.
- **Model B — Independent forward build-up (Berkson-type):** $D_{\min} = D_{\mathrm{true}}(t) + \Delta D_{\mathrm{rem}}$ and $D_{\mathrm{obs}}(t) = D_{\mathrm{true}}(t) + \eta_{\mathrm{obs}}$ with $\mathrm{Cov}(D_{\mathrm{true}}(t), \Delta D_{\mathrm{rem}}) = 0$ and $V_T = \mathrm{Var}(D_{\mathrm{true}}(t)) = \sigma_D^2 - \sigma_{\mathrm{rem}}^2 > 0$ (feasible only for $\sigma_{\mathrm{rem}} \le \sigma_D$). SymPy (`T2.6`–`T2.9`, zero residual) yields:
  $$w_B^* = \frac{\beta V_T}{V_T + \sigma_{\mathrm{obs}}^2}, \qquad \rho_{\max,B}^2 = \frac{\beta^2 V_T^2/(V_T + \sigma_{\mathrm{obs}}^2)}{\sigma_S^2}, \qquad \mathrm{MSE}_B(\beta) - \mathrm{MSE}_B(w_B^*) = \frac{\beta^2\sigma_{\mathrm{obs}}^4}{V_T + \sigma_{\mathrm{obs}}^2},$$
  with the unshrunk MSE matching Model A identically: $\mathrm{MSE}_B(\beta) = \mathrm{MSE}_A(\beta) = \beta^2(\sigma_{\mathrm{rem}}^2 + \sigma_{\mathrm{obs}}^2) + \sigma_{\mathrm{dyn}}^2$. Under Model B, $\sigma_{\mathrm{rem}}$ drops out of the shrinkage attenuation altogether, so the penalty for not shrinking depends only on $\sigma_{\mathrm{obs}}$.

For **assumed illustrative parameters** ($\sigma_D = 1.0\,\mathrm{G}$, $\beta = 50\,\mathrm{SSN/G}$, $\sigma_{\mathrm{dyn}} = 20\,\mathrm{SSN}$) and using the **measured SILSO V2.0 Cycles 1–25 lag-1 autocorrelation** $\rho_1 = 0.258006$ (giving illustrative persistence RMSE $\sigma_S\sqrt{2(1-\rho_1)} = \mathbf{65.60\,\mathrm{SSN}}$), 80-digit Arb certification yields:

| $\sigma_{\mathrm{rem}}$ [G] | $\sigma_{\mathrm{obs}}$ [G] | Model A $w_A^*$ | Model A $\rho_{\max,A}$ | Model A $\mathrm{RMSE}_{\min,A}$ | Model B $w_B^*$ | Model B $\rho_{\max,B}$ | Model B $\mathrm{RMSE}_{\min,B}$ | Unshrunk $\mathrm{RMSE}(\beta)$ (both) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $0.0$ | $0.05$ | $49.8753$ | $0.92732$ | $20.1553$ | $49.8753$ | $0.92732$ | $20.1553$ | $20.1556$ |
| $0.2$ | $0.10$ | $47.6190$ | $0.90610$ | $22.7826$ | $49.4845$ | $0.90502$ | $22.9073$ | $22.9129$ |
| $0.4$ | $0.10$ | $42.7350$ | $0.85838$ | $27.6269$ | $49.4118$ | $0.84594$ | $28.7177$ | $28.7228$ |
| $0.6$ | $0.15$ | $36.1664$ | $0.78966$ | $33.0406$ | $48.3019$ | $0.73006$ | $36.8014$ | $36.8273$ |
| $0.8$ | $0.15$ | $30.0752$ | $0.72010$ | $37.3663$ | $47.0588$ | $0.54045$ | $45.3094$ | $45.3459$ |
| $1.0$ | $0.20$ | $24.5098$ | $0.65006$ | $40.9208$ | $0.0000$ | $0.00000$ | $53.8516$ | $54.7723$ |
| $1.2$ | $0.20$ | $20.1613$ | $0.58958$ | $43.4964$ | — ($V_T < 0$) | — | — | $64.0312$ |

Cross-check against independent $200{,}000$-draw C++17 Monte Carlo ensembles at $(\sigma_{\mathrm{rem}}, \sigma_{\mathrm{obs}}) = (0.6, 0.15)$: Model A gives $\mathrm{RMSE}_{\mathrm{MMSE}} = 33.0568$ (theory $33.0406$), $\mathrm{RMSE}(\beta) = 36.8773$ (theory $36.8273$), $\rho_{\mathrm{obs}} = 0.78912$ (theory $0.78966$), and i.i.d. persistence ($\rho_1 = 0$) $75.9813$ vs $\sqrt{2}\sigma_S = 76.1577$; Model B gives $\mathrm{RMSE}_{\mathrm{MMSE}} = 36.8078$ (theory $36.8014$), $\mathrm{RMSE}(\beta) = 36.8393$ (theory $36.8273$; shrinkage penalty only $0.0259\,\mathrm{SSN}$!), and $\rho_{\mathrm{obs}} = 0.72901$ (theory $0.73006$). Using the measured SILSO lag-1 autocorrelation ($\rho_1 = 0.258006$) rather than the previously assumed $\rho_1 = 0.45$ raises the model's persistence RMSE from $56.48$ to **$65.60\,\mathrm{SSN}$**, which lies **above** Model A's unshrunk $64.03\,\mathrm{SSN}$ at $(1.2, 0.20)\,\mathrm{G}$; accordingly, the previous "worse than persistence" remark is withdrawn. Moreover, at $\sigma_{\mathrm{rem}} = 1.2\,\mathrm{G} > \sigma_D = 1.0\,\mathrm{G}$, Model B is infeasible ($V_T < 0$).

---

## 4. Theorem 3 — Nonlinear Babcock–Leighton Saturation, Bifurcation, Multi-Cycle Memory, and Jensen Bias

Compare two canonical one-cycle dynamo amplitude maps $S_{n+1} = f(S_n)$ with supercritical dynamo number $R_0 > 1$ (SymPy `T3.1a`–`T3.3b`, zero residual):

1. **Algebraic $p=2$ saturation** $f_{\mathrm{alg}}(S) = R_0 S/(1 + S^2)$:
   - Fixed point $S^* = \sqrt{R_0 - 1}$.
   - Floquet multiplier $f_{\mathrm{alg}}'(S^*) = (2 - R_0)/R_0 \in (-1, 1)$ for **all** $R_0 > 1$ (no period-doubling bifurcation!).
   - Second derivative $f_{\mathrm{alg}}''(S^*) = 2(R_0 - 4)\sqrt{R_0 - 1}/R_0^2$, with exact inflection at **$R_0 = 4$** (concave for $1 < R_0 < 4$, convex for $R_0 > 4$).
2. **Gaussian latitude quenching** $f_{\mathrm{gau}}(S) = R_0 S e^{-\gamma S^2}$ (motivated by Theorem 1 + rising emergence latitude with amplitude):
   - Fixed point $S^* = \sqrt{(\ln R_0)/\gamma}$.
   - Floquet multiplier $f_{\mathrm{gau}}'(S^*) = 1 - 2\ln R_0$, undergoing an **exact period-doubling bifurcation at $R_0 = e = 2.718281828459045\ldots$**.
   - Second derivative $f_{\mathrm{gau}}''(S^*) = 2\sqrt{\gamma\ln R_0}(2\ln R_0 - 3)$, strictly concave for $1 < R_0 < e^{3/2} \approx 4.48169$.
   - Independent C++17 iteration confirms: at $R_0 = 3.0 > e$, Gaussian latitude quenching settles onto a period-2 alternation with amplitude ratio **$1.73205081$** ($\sqrt{3}$), while algebraic $p=2$ at $R_0 = 3.5$ remains strictly locked at ratio **$1.00000000$**.
3. **Second-order Jensen calibration bias:** Under zero-mean perturbation $\delta S$ with relative SD $\sigma_{\mathrm{rel}} = 0.20$ at $R_0 = 2.5$ ($\gamma = 1$), $\frac{1}{2}f''(S^*)\mathrm{Var}(\delta S)/S^* = -4.2788\%$ (Arb 80-dps) vs **$-4.2000\%$** ($200{,}000$-draw C++17 Monte Carlo). Concave saturation systematically biases the mean peak amplitude downward under emergence fluctuations.
4. **Multi-cycle memory decay:** For the linearized AR(1) map around $S^*$ with multiplier $\lambda_J = f_{\mathrm{gau}}'(S^*)$, exact dynamical autocorrelation decays as $\rho_k^{\mathrm{AR(1)}} = \lambda_J^k$ (SymPy `T3.3a`–`T3.3b`). At $R_0 = 2.0$ ($\lambda_J = -0.38629$), $\rho_1 = -0.3863$, $\rho_2 = +0.1492$, $\rho_3 = -0.0576$; C++17 nonlinear Monte Carlo with $15\%$ multiplicative noise gives **$-0.2864, +0.0658, -0.0147$**, explaining quantitatively why predictability collapses beyond one cycle even in weakly supercritical dynamos. (For completeness, `data/arb_cert.json` also records the separate fixed-relative-shock factor $(|\lambda_J|/\sqrt{\lambda_J^2 + 0.25^2})^k$.)

---

## 5. Theorem 4 — Finite-Sample ($N=4,5$) Power, Critical Values, and Real SILSO V2.0 + WSO 1976–2026 Benchmark

### 5.1 Exact Small-Sample Penalties (80-dps Arb Certified)

Using the exact trigonometric substitution $u = \sin\theta$ in the regularized incomplete Beta integral (entire holomorphic integrand, zero endpoint branch points), Arb certifies the exact two-sided $95\%$ Student-$t$ critical values:

- $\mathrm{df} = 1$ ($N=3$ OLS / $N=4$ LOOCV-OLS): $t_{0.975} = 12.7062047362$
- $\mathrm{df} = 2$ ($N=4$ OLS / $N=4$ zero-int): $t_{0.975} = 4.3026527297$
- $\mathrm{df} = 3$ ($N=5$ OLS / $N=5$ zero-int): $t_{0.975} = 3.1824463053$
- $\mathrm{df} = 4$: $t_{0.975} = 2.7764451052$
- $\mathrm{df} = 5$: $t_{0.975} = 2.5705818356$

(During development, an initial $\sqrt{1-z^2}$ endpoint substitution drifted by $-1.20\times10^{-4}$ at $\mathrm{df}=5$ due to the branch point at $z=1$; switching to $z = \sin\theta$ restored full precision, matching SciPy to $<10^{-14}$ across all $\mathrm{df}$.)

Under the Fisher-$z$ approximation, the minimum population $|\rho|$ detectable at $80\%$ power (two-sided $\alpha = 0.05$) is **`0.9927`** at $N=4$, **`0.9627`** at $N=5$, **`0.8491`** at $N=8$, **`0.7324`** at $N=12$, **`0.5912`** at $N=20$, and **`0.4924`** at $N=30$.

### 5.2 Live SILSO V2.0 (1749–2026) and WSO Polar Field (1976–2026) Benchmark

From official live observatory series (`SN_ms_tot_V2.0.csv`, 3,323 valid smoothed months `1749-07` to `2026-05`, last definitive `2025-12`; `WSO_Polar.html`, 1,795 valid 10-day records `1976-05-31` to `2026-01-09`, header updated `2026-08-10`):

- **SILSO V2.0 Cycles 1–25:** mean peak `178.00`, SD `56.66`, lag-1 autocorrelation $r = 0.2580$ ($p = 0.2235$). Scoring climatology by leave-one-out cross-validation (each target cycle excluded from the 25-cycle mean) gives LOOCV RMSE **`57.83`** on Cycles 1–25 and **`58.58`** on target Cycles 2–25 (in-sample climatology RMSE `56.24` includes each target cycle in the mean), vs persistence RMSE **`68.69`** on matching target Cycles 2–25.
- **Modern WSO era (Cycles 21–25):** Cycle 24 definitive peak = **`116.4 ± 8.2`** (`2014-04`), Cycle 25 definitive peak = **`160.9 ± 22.5`** (`2024-10`). On matching target **Cycles 21–25 ($N = 5$)**, LOOCV climatology RMSE (each target cycle left out of the C21–25 mean, exact $\frac{5}{4}\times$ the biased in-sample SD `40.65`) is **`50.81` SSN**, and persistence RMSE (using official SILSO Cycle 20 peak `156.6` to predict Cycle 21) is **`51.65` SSN**. Restricting to **Cycles 22–25 ($N = 4$)** without Cycle 20, persistence RMSE is **`43.35` SSN** (Cycle 25 error `+44.5`), vs LOOCV climatology RMSE **`46.47` SSN** (same C21–25 leave-one-out folds; `46.40` SSN leaving each target out of C22–25 only). For Cycle 25 specifically, causal C21–24 mean climatology predicts `185.53` (error `-24.63`), vs persistence `116.4` (error `+44.5`).
- **WSO 20 nHz filtered polar field precursor (Cycles 21–25, $N = 5$):**

| Precursor / baseline | Pearson $r$ | $p_{\text{two}}$ | LOOCV RMSE C21–25 (zero-int / OLS) | LOOCV RMSE C22–25 (zero-int / OLS) | Causal C25 pred (zero-int, 95% PI) | Causal C25 pred (OLS, 95% PI) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Peak $|B_{\mathrm{avg,f}}|$ near min | $0.7946$ | $0.1082$ | $40.86$ / $40.31$ | $37.37$ / $36.25$ | $119.78 \pm 108.51$ | $136.71 \pm 207.54$ |
| $|B_{\mathrm{avg,f}}|$ at SILSO min | $0.8519$ | $0.0669$ | $40.61$ / $39.58$ | $40.30$ / $37.54$ | $121.83 \pm 101.85$ | $141.12 \pm 172.61$ |
| $\pm 0.5\,\mathrm{yr}$ mean $|B_{\mathrm{avg,f}}|$ | $0.8392$ | $0.0755$ | $41.82$ / $39.79$ | $40.76$ / $37.05$ | $121.41 \pm 107.09$ | $141.92 \pm 180.75$ |
| LOOCV climatology (mean of others) | — | — | $50.81$ | $46.47$ ($46.40$ C22–25 only) | $185.53$ (err $-24.63$) | — |
| Persistence (previous cycle peak) | — | — | $51.65$ (uses C20 $=156.6$) | $43.35$ | $116.40$ (err $+44.50$) | — |

On both matched target-cycle windows (Cycles 21–25 and Cycles 22–25), the WSO LOOCV RMSEs are numerically lower than LOOCV climatology and persistence. However, all three WSO metrics fail $p < 0.05$ ($p = 0.0669\text{–}0.1082$), their causal Cycle 25 95% prediction intervals span `204–415` SSN, and **five cycles are far too few to establish (or rule out) genuine predictive skill relative to climatology or persistence either way**. (By Section 5.1, 80% power at $N = 5$ requires $|\rho| \ge 0.9627$.)

### 5.3 Empirical Remaining Build-Up Check (Cycles 22–25) and Cycle 26 Observational Status

From the WSO 20 nHz `lead_profile_abs_Avgf_G` series (`data/observation_audit.json`, `lead0` reference $|B_{\mathrm{avg,f}}(t_{\min})|$ vs $|B_{\mathrm{avg,f}}(t_{\min}-\tau)|$, $N = 4$ cycles: 22–25; `at_min` reference is nearly identical), the empirical remaining build-up $\Delta D_{\mathrm{rem}}(\tau) = D_{\min} - D(\tau)$ behaves as follows:

| Lead $\tau$ [yr] | Mean $\Delta D_{\mathrm{rem}}$ [G] | SD $\Delta D_{\mathrm{rem}}$ (`ddof=1`) [G] | `Var(D_tau)` [$\mathrm{G}^2$] | $r(D_{\min}, \Delta D_{\mathrm{rem}})$ ($p$) [Model A test] | $r(D_\tau, \Delta D_{\mathrm{rem}})$ ($p$) [Model B test] | $r(D_\tau, D_{\min})$ ($p$) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| $1$ | $-0.0274$ | $0.0391$ | $0.1262$ | $-0.4806$ ($0.5194$) | $-0.5630$ ($0.4370$) | $+0.9953$ ($0.0047$) |
| $2$ | $-0.0357$ | $0.0582$ | $0.0948$ | $+0.5309$ ($0.4691$) | $+0.3884$ ($0.6116$) | $+0.9871$ ($0.0129$) |
| $3$ | $+0.0639$ | $0.1466$ | $0.0725$ | $+0.6229$ ($0.3771$) | $+0.2305$ ($0.7695$) | $+0.9048$ ($0.0952$) |
| $4$ | $+0.1627$ | $0.2905$ | $0.0442$ | $+0.7829$ ($0.2171$) | $-0.1347$ ($0.8653$) | $+0.5110$ ($0.4890$) |
| $5$ | $+0.4061$ | $0.3724$ | $0.0329$ | $+0.8738$ ($0.1262$) | $-0.4399$ ($0.5601$) | $+0.0523$ ($0.9477$) |

With only $N = 4$ cycles (`df = 2`), **none** of the independence tests reach statistical significance ($p \in [0.1262, 0.8653]$ across $\tau = 1\text{–}5\,\mathrm{yr}$ for both Model A and Model B), so the data cannot distinguish the two covariance structures or calibrate a forecasting horizon. Qualitatively, the rise in $\mathrm{SD}(\Delta D_{\mathrm{rem}})$ from $0.039\,\mathrm{G}$ ($\tau = 1$) to $0.372\,\mathrm{G}$ ($\tau = 5$), the growth of `Var(D_tau)` toward `Var(D_min) = 0.1121 G^2`, and the positive point estimates $r(D_{\min}, \Delta D_{\mathrm{rem}}) = +0.62\text{ to }+0.87$ at $\tau = 3\text{–}5\,\mathrm{yr}$ are at least as suggestive of forward build-up (Model B) as of Model A.

**Cycle 26 observational status (WSO through `2026-01-09`):** In the WSO 20 nHz filtered record, Cycle 25's polar fields reversed in mid-to-late 2023 (South crossing `0.00 G` on `2023-09-12`; North hovering near `0.00 G` through `2023-05` to `2024-01` before turning cleanly negative). The post-reversal peak magnitude reached `-0.28 G` (`2025-06-13`), and the latest valid record (`2026-01-09`) stands at `Nf = -0.32 G`, `Sf = +0.16 G`, `Avgf = -0.24 G`. Across Cycles 22–25 (`N = 4`), at $\tau = 4\,\mathrm{yr}$ before minimum the polar field spanned `53.8%–104.9%` of its minimum value (`37.3%–119.1%` at $\tau = 5\,\mathrm{yr}$). No quantitative Theorem 2 horizon inference is drawn for Cycle 26; Cycle 26's polar-field evolution remains an open observational datum.

### 5.4 Published Cycle 25 Forecast Calibration Audit (`arXiv:2604.16183v2` Table 2)

Parsing all `134` rows of Karak (2026) Table 2 (`128` numeric, `6` non-numeric; `13` pre-2016 entries scaled by `1.43` to convert V1.0 to V2.0):

- **Ensemble summary:** Raw mean `127.76` (SD `34.54`, `ddof=1`); scaled mean **`132.21`** (SD `34.53` `ddof=0` / `34.67` `ddof=1`), RMSE **`44.90`** vs Cycle 25 definitive `160.9`. Deduplicating the exact duplicate `Dani2019` `159.4 ± 22.3` entry gives `n = 127`, scaled mean `131.99`, SD `34.72`.
- **Systematic underprediction:** Raw `111/128` (`86.7%`) and scaled `106/128` (`82.8%`) fell below `160.9`.
- **By method class (scaled):**

| Method class | $n$ | Mean | SD (`ddof=1`) | RMSE vs `160.9` | Underpredicted |
| --- | ---: | ---: | ---: | ---: | ---: |
| `physics_sft_dynamo` | $9$ | $112.27$ | $11.78$ | $49.88$ | $9/9$ |
| `polar_precursor` | $10$ | $140.69$ | $31.65$ | $36.20$ | $9/10$ |
| `other_precursor` | $12$ | $123.05$ | $31.00$ | $48.10$ | $11/12$ |
| `ml` | $29$ | $130.81$ | $38.01$ | $47.96$ | $24/29$ |
| `statistical_extrapolation` | $67$ | $135.60$ | $35.89$ | $43.70$ | $52/67$ |
| `hybrid_dynamo_ml` | $1$ | $150.00$ | $0.00$ | $10.90$ | $1/1$ |

- **Empirical interval coverage (`97` numeric entries reporting uncertainties):** claimed $1\sigma$ (nominal `68.3%`) hit **`30/97` (`30.93%`)** (pred-only) and **`40/97` (`41.24%`)** (quadrature with SILSO `22.5` SD); claimed $2\sigma$ (nominal `95.4%`) hit **`49/97` (`50.52%`)**.

---

## 6. Theorem 5 — Rogue Active-Region Dipole Perturbation Budget

From Theorem 1 and the initial bipole dipole moment $\delta D_1 = \frac{3\Phi d_{\mathrm{sep}}\sin\Delta\gamma\cos\lambda_0}{4\pi R_\odot^2}$ (SymPy `T5.1`–`T5.2`, zero residual), a single anomalous (e.g., anti-Hale) active region perturbs the minimum dipole moment by

$$\frac{\Delta D_{\mathrm{BMR}}}{D_{\min}} = \frac{3\Phi d_{\mathrm{sep}}\sin\Delta\gamma}{4\pi R_\odot^2 D_{\min}}\,f_\infty^{\mathrm{KM}}(\lambda_0)\cos\lambda_0.$$

For Flow 1 ($u_0 = 11\,\mathrm{m/s}$, $\eta = 250\,\mathrm{km^2/s}$):
- Relative equatorial sensitivity of identical bipoles (dipole-perturbation ratios carrying $\cos\lambda_0$, equal to $\Phi_{\mathrm{crit}}(\lambda_2)/\Phi_{\mathrm{crit}}(\lambda_1)$): $[f_\infty^{\mathrm{KM}}(5^\circ)\cos 5^\circ]/[f_\infty^{\mathrm{KM}}(20^\circ)\cos 20^\circ] = \mathbf{26.84}$, $[f_\infty^{\mathrm{KM}}(5^\circ)\cos 5^\circ]/[f_\infty^{\mathrm{KM}}(30^\circ)\cos 30^\circ] = \mathbf{1451.2}$, and $[f_\infty^{\mathrm{KM}}(15^\circ)\cos 15^\circ]/[f_\infty^{\mathrm{KM}}(20^\circ)\cos 20^\circ] = \mathbf{4.49}$ (transfer-factor ratios alone: $f_\infty^{\mathrm{KM}}(5^\circ)/f_\infty^{\mathrm{KM}}(20^\circ) = 25.317$, $f_\infty^{\mathrm{KM}}(5^\circ)/f_\infty^{\mathrm{KM}}(30^\circ) = 1261.6$, and $f_\infty^{\mathrm{KM}}(15^\circ)/f_\infty^{\mathrm{KM}}(20^\circ) = 4.372$).
- Critical flux of a *single* anti-Hale AR ($\sin\Delta\gamma = 1$, $d_{\mathrm{sep}} = 0.05\,\mathrm{rad} \approx 2.9^\circ$, $D_{\min} = 2.5\,\mathrm{G}$) to cause a $20\%$ dipole shift: **`4.22 × 10²² Mx`** at $5^\circ$, `8.33 × 10²² Mx` at $10^\circ$, `2.52 × 10²³ Mx` at $15^\circ$, `1.13 × 10²⁴ Mx` at $20^\circ$, and `6.13 × 10²⁵ Mx` at $30^\circ$.

---

## 7. Primary-Source Audit (`9` Calculated Checks, `9` Manual-Reading Items)

All equation numbers below are verified directly against the compiled arXiv PDFs (`data/primary_source_audit.json`).

### 7.1 Checked by Calculation (`9` entries; `7` discrepancies/rounding notes)

| ID | Source & PDF Locator | Finding |
| --- | --- | --- |
| `CALC-Y1` | `arXiv:2303.01209v2` §4.1, Eq. (35) | Eq. (13)–(14) define $\Phi_0$ as flux of *each* polarity (used in $b_{1,0}(0)$), but text above Eq. (35) halves each polarity to $\Phi_0/2$ without halving $b_{1,0}(0)$. Eq. (35) is therefore exactly **`0.5x`** of PNY20 Eq. (25) when $a = \frac{3}{4\pi}\frac{n+1}{n+2}$ (`PS.Y23a`). |
| `CALC-Y2` | `arXiv:2303.01209v2` §5.1, Eq. (48) | Drops the factor $a$ entirely: $\frac{\sqrt{8\pi\mathrm{Rm}_0}}{3} = 1.6711\sqrt{\mathrm{Rm}_0}$ vs topknot exact $\sqrt{2/\pi}\sqrt{\mathrm{Rm}_0} = 0.7979\sqrt{\mathrm{Rm}_0}$ (**`2.0944x` = $2\pi/3$** overestimate; **`4.1888x` = $4\pi/3$** vs Eq. (35) at $n\to\infty$; `PS.Y23b`–`c`). |
| `CALC-Y3` | `arXiv:2303.01209v2` §4.3, Eq. (38) | Drops the cubic exponent in Hathaway et al. (1994), writing $a(t-t_{\min})(\exp[(t-t_{\min})^2/b^2]-c)^{-1}$ instead of $(t-t_{\min})^3$, underestimating amplitude by $(t-t_{\min})^2$ (`16x` at $4\,\mathrm{yr}$; `PS.Y23d`). |
| `CALC-J1` | `arXiv:1807.01543v1` Eq. (22) text & Fig. 10 (p. 34) | Reports $r = 0.99$, $N = 4$, $p = 0.045$. Exact Student-$t$ ($t = 9.924843$, $\mathrm{df} = 2$) gives **`p_two = 0.010000`** (`p_one = 0.005000`); `0.045053` matches **one-sided $N = 3$** ($\mathrm{df} = 1$; `T4.1`–`T4.2`). |
| `CALC-K1` | `arXiv:2604.16183v2` §2 & Fig. 3 (pp. 5–6) [`settled[1]`] | Reports Cycle 24 smoothed V2.0 peak as **`113.3`** (`113` in Fig. 1 caption); live official definitive SILSO V2.0 (`2014-04`) is **`116.4 ± 8.2`** (`-3.1`, `-2.66%`). |
| `CALC-K2` | `arXiv:2604.16183v2` §12 vs Fig. 4 vs Table 2 [`settled[1]`] | §12 prints `mu = 132, sigma = 39`, contradicting Fig. 4 (`mu = 132.35, sigma = 34.87`) and Table 2 recomputation (`mean = 132.21`, `SD = 34.53 ddof=0 / 34.67 ddof=1`). Table 2 also has duplicate citation keys (`Dani2019` $\times 4$ incl. two identical `159.4 ± 22.3`; `Hawkes2018` $\times 2$; `Okoh2018` $\times 2$). |
| `CALC-P1` | `arXiv:2009.02299v1` §4.2 after Eq. (25) | Minor degree-conversion rounding: $n=8$ exact `41.1439°` vs printed `41.16°`; $n=7$ exact `40.6359°` vs printed `40.66°`; $n\to\infty$ exact `45.7154°` vs printed `45.7°`. |
| `CALC-PT1` | `arXiv:1907.02107v2` Table 1 | All four zero-intercept slopes and scatter values match exactly using biased `ddof=0` ($N=4$), which understates residual SD by $\sqrt{3}/2 = 0.8660$ (`15.5%` narrower than `ddof=1`; `T4.3`). |
| `CALC-CJS1` | `arXiv:1604.05405v1` §2.3 (p. 3) | Text writes `eps_{N-S} = eps` for "error differences between the hemispheres"; exact variance algebra gives $\mathrm{rms}(\bar{B}_N-\bar{B}_S) = 2\varepsilon$ and $\mathrm{rms}((\bar{B}_N-\bar{B}_S)/2) = \varepsilon$. Initializing $\pm\varepsilon$ matches the half-difference (`PS.CJS16a`–`b`). |

### 7.2 Manual Reading Only (`9` items)

Includes the variance-convention ambiguity in `arXiv:2303.12648v1` (`settled[0]`) PDF-printed Eq. (5) ($D_f = D_i e^{-\lambda^2/\lambda_R^2}$ vs PNY20/Yeates $e^{-\lambda^2/(2\lambda_R^2)}$, a $\sqrt{2}$ convention difference matching Jiang et al. 2014's $e^{-\lambda^2/110}$), the reversed limits $\int_{\pi/2}^{-\pi/2}$ in `arXiv:1604.05405v1` Eq. (2), five editorial typos/cross-refs in `arXiv:2604.16183v2` (`"Cycle 24"` for `25` in §12 ML count; `"n+2 (d)"` for `n+3`; `"bottom...bottom"`; `\Eq{eq:pol}` for `\Eq{eq:tor}`; skipped `(ii)` in §2), qualitative reading of `arXiv:1012.5513` (`posed`), and abstract-only context checks of `arXiv:2512.17359` and `arXiv:2607.03178`.

---

## 8. Reproduction

Run `bash verify.sh` (requires Python 3.13 with `sympy`, `python-flint`, `numpy`, `scipy`, and `g++` supporting ISO C++17). The verifier refuses `python3 -O` and `PYTHONOPTIMIZE=1`, enforces `PYC_COUNT=0`, checks SHA-256 `manifest.json`, compiles ISO C++17 with `-Wall -Wextra -Wpedantic -Werror` and diffs output byte-for-byte, replays all SymPy/Arb/observational/primary-source audits, executes all `28` adversarial tamper tests, scans for leaks and forbidden files, verifies balanced `$`/`$$` delimiters, and prints `ALL_CHECKS_PASSED`.
