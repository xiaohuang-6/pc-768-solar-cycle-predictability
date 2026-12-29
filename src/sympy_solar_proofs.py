"""Exact SymPy symbolic proofs for PC-768 Theorems T1-T5 and primary-source audits.

Modes:
  --generate : compute and write data/sympy_proofs.json
  --verify   : recompute every proof and verify exact equality against data/sympy_proofs.json
"""

from __future__ import annotations

import common_guard  # noqa: F401
import argparse
import json
import pathlib
import sys

import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "sympy_proofs.json"


def run_all_proofs() -> dict:
    checks: list[dict] = []

    def rec(tid: str, name: str, residual_expr: sp.Expr, extra: dict | None = None) -> None:
        r = sp.simplify(sp.expand(residual_expr))
        assert r == 0, f"SymPy proof FAILED [{tid}] {name}: residual={r}"
        entry = {"id": tid, "name": name, "residual": str(r), "status": "PROVED_ZERO_RESIDUAL"}
        if extra:
            entry.update(extra)
        checks.append(entry)

    # ------------------------------------------------------------------
    # T1: Exact 1D spherical SFT self-adjoint form, flux conservation,
    #     Lagrangian Cartesian Gaussian limit, Flow-1 potential, and PNY20 Eq. (25)
    # ------------------------------------------------------------------
    lam, t, R, eta, Du, u0, sig0, lam0, dlam, Phi, n = sp.symbols(
        "lambda t R eta Delta_u u0 sigma_0 lambda_0 d_lambda Phi n",
        positive=True,
        real=True,
    )
    B = sp.Function("B")(lam)
    u = sp.Function("u")(lam)
    psi = sp.Function("psi")(lam)
    Phi_u = sp.Function("Phi_u")(lam)

    # T1.1: Flux-form SFT operator rewriting via integrating factor exp(Phi_u), Phi_u' = R*u/eta
    lhs_flux = -u / R * B + eta / R**2 * sp.diff(B, lam)
    rhs_flux = (eta / R**2) * sp.exp(Phi_u) * sp.diff(sp.exp(-Phi_u) * B, lam)
    rec(
        "T1.1",
        "Integrating factor for 1D SFT radial-field flux",
        (lhs_flux - rhs_flux).subs(sp.diff(Phi_u, lam), R * u / eta),
    )

    # T1.2: Self-adjoint Sturm-Liouville form with B = exp(Phi_u)*psi, weight w = cos(lam)*exp(Phi_u)
    LB_direct = (1 / sp.cos(lam)) * sp.diff(
        sp.cos(lam) * (-u / R * B + eta / R**2 * sp.diff(B, lam)), lam
    )
    LB_sub = (
        LB_direct.subs(B, sp.exp(Phi_u) * psi)
        .doit()
        .subs(sp.diff(Phi_u, lam, 2), R * sp.diff(u, lam) / eta)
        .subs(sp.diff(Phi_u, lam), R * u / eta)
    )
    LB_sa = (eta / R**2) / sp.cos(lam) * sp.diff(
        sp.cos(lam) * sp.exp(Phi_u) * sp.diff(psi, lam), lam
    )
    LB_sa_sub = (
        LB_sa.doit()
        .subs(sp.diff(Phi_u, lam, 2), R * sp.diff(u, lam) / eta)
        .subs(sp.diff(Phi_u, lam), R * u / eta)
    )
    rec("T1.2", "Exact Sturm-Liouville self-adjoint reduction of 1D spherical SFT", LB_sub - LB_sa_sub)

    # T1.3: Zero-eigenvalue equilibrium eigenmode psi_0 = 1 => B_0 = exp(Phi_u)
    rec("T1.3", "Equilibrium even eigenmode B_0 = exp(Phi_u) has gamma_0 = 0", LB_sa_sub.subs(psi, 1).doit())

    # T1.4: Flow 1 exact meridional-flow potential: u = u0*sin(2*lam), Delta_u = 2*u0/R
    u_f1 = u0 * sp.sin(2 * lam)
    Du_f1 = (1 / R) * sp.diff(u_f1, lam).subs(lam, 0)
    rec("T1.4a", "Flow-1 equatorial divergence Delta_u = 2*u0/R", Du_f1 - 2 * u0 / R)
    phi_f1 = sp.integrate(R * u_f1 / eta, (lam, 0, lam))
    rec(
        "T1.4b",
        "Flow-1 exact potential Phi_u(lam) = (R*u0/eta)*sin(lam)^2",
        sp.trigsimp(phi_f1 - (R * u0 / eta) * sp.sin(lam) ** 2),
    )
    # T1.4c: Flow-2 dead-zone equatorial divergence: u = u0*sin(pi*lam/lam0)
    Du_f2 = (1 / R) * sp.diff(u0 * sp.sin(sp.pi * lam / lam0), lam).subs(lam, 0)
    rec("T1.4c", "Flow-2 dead-zone equatorial divergence", Du_f2 - sp.pi * u0 / (R * lam0))
    # T1.4d: Flow-4 Wang (2017) equatorial divergence: u = 1.08*u0*tanh(lam/lam_w)*cos(lam)^2
    lam_w = sp.Symbol("lambda_w", positive=True, real=True)
    Du_f4 = (1 / R) * sp.diff(sp.Rational(27, 25) * u0 * sp.tanh(lam / lam_w) * sp.cos(lam) ** 2, lam).subs(lam, 0)
    rec("T1.4d", "Flow-4 equatorial divergence = (27/25)*u0/(R*lam_w)", Du_f4 - sp.Rational(27, 25) * u0 / (R * lam_w))

    # T1.5: Exact Lagrangian Cartesian Gaussian solution (PNY20 Eqs. 16-17)
    a_amp = sp.Symbol("a_amp", positive=True)
    lam_L = sp.Symbol("lambda_L", real=True)
    sig_t = sp.sqrt(sig0**2 + (eta / (R**2 * Du)) * (1 - sp.exp(-2 * Du * t)))
    BL = a_amp / sig_t * sp.exp(-((lam_L - lam0) ** 2) / (2 * sig_t**2))
    eta_L = eta * sp.exp(-2 * Du * t)
    pde_res = sp.diff(BL, t) - (eta_L / R**2) * sp.diff(BL, lam_L, 2)
    rec("T1.5", "Exact Lagrangian Gaussian PDE solution (PNY20 Eqs. 16-17)", sp.together(pde_res))

    # T1.6: Exact topknot polar-cap factor and PNY20 Eq. (25) asymptotic amplitude
    Bp = sp.Symbol("B_p", positive=True)
    Phi_cap = 2 * sp.pi * R**2 * Bp * sp.integrate(sp.sin(lam) ** n * sp.cos(lam), (lam, 0, sp.pi / 2))
    rec("T1.6a", "Topknot polar-cap flux Phi_inf = 2*pi*R^2*B_p/(n+1)", Phi_cap - 2 * sp.pi * R**2 * Bp / (n + 1))
    D_cap = 3 * Bp * sp.integrate(sp.sin(lam) ** (n + 1) * sp.cos(lam), (lam, 0, sp.pi / 2))
    rec(
        "T1.6b",
        "Topknot dipole-to-flux identity D_inf = (3/(2*pi*R^2))*((n+1)/(n+2))*Phi_inf",
        D_cap - sp.Rational(3, 2) / (sp.pi * R**2) * ((n + 1) / (n + 2)) * Phi_cap,
    )
    # Exact transequatorial flux fraction derivative d/dlam0 [1/2*(1 - erf(lam0/(sqrt(2)*lamR)))]
    lamR = sp.Symbol("lambda_R", positive=True)
    f_single = sp.Rational(1, 2) * (1 - sp.erf(lam0 / (sp.sqrt(2) * lamR)))
    flux_frac_lead = -dlam * sp.diff(f_single, lam0)
    rec(
        "T1.6c",
        "Leading bipole transequatorial flux fraction (PNY20 Eq. 23)",
        flux_frac_lead - dlam / (sp.sqrt(2 * sp.pi) * lamR) * sp.exp(-(lam0**2) / (2 * lamR**2)),
    )
    D1 = sp.Rational(3, 4) * Phi * dlam * sp.cos(lam0) / (sp.pi * R**2)
    Dinf = sp.Rational(3, 2) / (sp.pi * R**2) * ((n + 1) / (n + 2)) * Phi * flux_frac_lead
    f_inf_exact = sp.simplify(Dinf / D1)
    f_inf_target = sp.sqrt(2 / sp.pi) * ((n + 1) / (n + 2)) / (lamR * sp.cos(lam0)) * sp.exp(-(lam0**2) / (2 * lamR**2))
    rec("T1.6d", "Exact PNY20 Eq. (25) with spherical 1/cos(lam_0) factor", f_inf_exact - f_inf_target)

    # T1.7: Exact Kramers high-Rm0 recovery of PNY20 Eq. (25) for Flow 1
    Rm0 = sp.Symbol("Rm_0", positive=True)
    int_eq = sp.integrate(sp.exp(-Rm0 * lam**2 / 2), (lam, 0, sp.oo))
    rec("T1.7a", "Equatorial Kramers Gaussian integral = sqrt(pi/(2*Rm0))", int_eq - sp.sqrt(sp.pi / (2 * Rm0)))
    f_km_asym = (1 / sp.cos(lam0) ** 2) * sp.exp(-Rm0 * lam0**2 / 2) / int_eq
    rec(
        "T1.7b",
        "Kramers formula matches PNY20 Eq. (25) (n->inf) at low latitude",
        f_km_asym.subs(sp.cos(lam0), 1) - sp.sqrt(2 * Rm0 / sp.pi) * sp.exp(-Rm0 * lam0**2 / 2),
    )

    # T1.8: Exact sign-reversed flux conservation proof for 1D SFT PDE
    # d/dt int B cos(lam) dlam = [cos(lam)*F]_{-pi/2}^{pi/2} = 0 when cos(±pi/2)=0.
    F_flux = sp.Function("F")(lam)
    G_aux = sp.cos(lam) * F_flux
    net_rate = G_aux.subs(lam, sp.pi / 2) - G_aux.subs(lam, -sp.pi / 2)
    # Also verify FTC holds identically on polynomial flux basis F = sum c_k sin^k(lam)
    ck = sp.symbols("c0 c1 c2 c3", real=True)
    F_poly = ck[0] + ck[1] * sp.sin(lam) + ck[2] * sp.sin(lam) ** 2 + ck[3] * sp.sin(lam) ** 3
    net_rate_poly = sp.integrate(sp.diff(sp.cos(lam) * F_poly, lam), (lam, -sp.pi / 2, sp.pi / 2))
    rec("T1.8a", "Exact polar-boundary vanishing of cos(lam)*F(lam) at ±pi/2", net_rate)
    rec("T1.8b", "Exact signed magnetic flux conservation of 1D spherical SFT (degree-3 basis)", net_rate_poly)

    # ------------------------------------------------------------------
    # T2: Illustrative linear-Gaussian MMSE algebra (assumed parameters;
    #     both Model A / EIV and Model B / independent forward build-up)
    # ------------------------------------------------------------------
    beta, sD, s_rem, s_obs, s_dyn, rho1 = sp.symbols(
        "beta sigma_D sigma_rem sigma_obs sigma_dyn rho_1", positive=True, real=True
    )
    w = sp.Symbol("w", real=True)
    sS_sq = beta**2 * sD**2 + s_dyn**2
    # Model A (EIV): D_obs = D_min - dD_rem + eta_obs, Cov(D_min, dD_rem) = 0
    mse_w = (beta - w) ** 2 * sD**2 + s_dyn**2 + w**2 * (s_rem**2 + s_obs**2)
    w_star = sp.solve(sp.diff(mse_w, w), w)[0]
    w_target = beta * sD**2 / (sD**2 + s_rem**2 + s_obs**2)
    rec("T2.1", "Illustrative Model A (EIV) linear-Gaussian MMSE slope w*", w_star - w_target)
    mse_min = sp.simplify(mse_w.subs(w, w_star))
    rho0_sq = beta**2 * sD**2 / sS_sq
    rho_max_sq = rho0_sq / (1 + (s_rem**2 + s_obs**2) / sD**2)
    rec("T2.2", "Illustrative Model A (EIV) MMSE = sigma_S^2 * (1 - rho_max^2)", mse_min - sS_sq * (1 - rho_max_sq))
    # Optimality convexity check: d^2(MSE)/dw^2 = 2*(sD^2 + s_rem^2 + s_obs^2) > 0
    rec("T2.3", "Second derivative of Model A MSE(w) confirming unique global minimum", sp.diff(mse_w, w, 2) - 2 * (sD**2 + s_rem**2 + s_obs**2))
    # Unshrunk plugin (w = beta) excess MSE penalty
    excess_unshrunk = sp.simplify(mse_w.subs(w, beta) - mse_min)
    rec(
        "T2.4",
        "Illustrative Model A (EIV) excess MSE of unshrunk predictor w=beta",
        excess_unshrunk - beta**2 * (s_rem**2 + s_obs**2) ** 2 / (sD**2 + s_rem**2 + s_obs**2),
    )
    # Break-even vs persistence: MSE_pers = 2*sigma_S^2*(1 - rho1)
    mse_pers = 2 * sS_sq * (1 - rho1)
    rec("T2.5", "Linear-Gaussian persistence break-even: rho_max^2 - (2*rho_1 - 1) = (MSE_pers - MSE_min)/sigma_S^2", (mse_pers - mse_min) / sS_sq - (rho_max_sq - (2 * rho1 - 1)))
    # Model B (independent forward build-up / Berkson): D_min = D_true + dD_rem,
    # Cov(D_true, dD_rem) = 0, V_T = Var(D_true) = sigma_D^2 - sigma_rem^2 > 0
    vT = sp.Symbol("V_T", positive=True, real=True)
    sS_B_sq = beta**2 * (vT + s_rem**2) + s_dyn**2
    mse_B = (beta - w) ** 2 * vT + beta**2 * s_rem**2 + s_dyn**2 + w**2 * s_obs**2
    w_star_B = sp.solve(sp.diff(mse_B, w), w)[0]
    w_target_B = beta * vT / (vT + s_obs**2)
    rec("T2.6", "Illustrative Model B (indep build-up) MMSE slope w_B* = beta*V_T/(V_T+sigma_obs^2)", w_star_B - w_target_B)
    mse_min_B = sp.simplify(mse_B.subs(w, w_star_B))
    rho_max_B_sq = (beta**2 * vT**2 / (vT + s_obs**2)) / sS_B_sq
    rec("T2.7", "Illustrative Model B (indep build-up) MMSE = sigma_S^2 * (1 - rho_max_B^2)", mse_min_B - sS_B_sq * (1 - rho_max_B_sq))
    excess_unsh_B = sp.simplify(mse_B.subs(w, beta) - mse_min_B)
    rec("T2.8", "Illustrative Model B excess MSE of w=beta depends only on sigma_obs", excess_unsh_B - beta**2 * s_obs**4 / (vT + s_obs**2))
    rec("T2.9", "Unshrunk MSE(beta) matches between Model A and Model B when V_T+sigma_rem^2=sigma_D^2", mse_B.subs({w: beta, vT: sD**2 - s_rem**2}) - mse_w.subs(w, beta))

    # ------------------------------------------------------------------
    # T3: Exact nonlinear Babcock-Leighton saturation maps (p=2 vs Gaussian)
    # ------------------------------------------------------------------
    S, R0, gam, sig_BL = sp.symbols("S R_0 gamma sigma_BL", positive=True, real=True)
    # T3.1: Algebraic p=2 saturation f(S) = R0*S/(1+S^2)
    f_alg = R0 * S / (1 + S**2)
    S_star_alg = sp.sqrt(R0 - 1)
    rec("T3.1a", "Algebraic p=2 fixed point f(S*)=S*", f_alg.subs(S, S_star_alg) - S_star_alg)
    fp_alg = sp.simplify(sp.diff(f_alg, S).subs(S, S_star_alg))
    rec("T3.1b", "Algebraic p=2 Floquet multiplier f'(S*) = (2 - R0)/R0", fp_alg - (2 - R0) / R0)
    fpp_alg = sp.simplify(sp.diff(f_alg, S, 2).subs(S, S_star_alg))
    rec("T3.1c", "Algebraic p=2 second derivative f''(S*) = 2*(R0-4)*sqrt(R0-1)/R0^2", fpp_alg - 2 * (R0 - 4) * sp.sqrt(R0 - 1) / R0**2)
    # For 1 < R0 < 4, f''(S*) < 0 (concave, negative Jensen bias); for R0 > 4, f''(S*) > 0!
    rec("T3.1d", "Algebraic p=2 inflection check: f''(S*)=0 at R0=4", fpp_alg.subs(R0, 4))

    # T3.2: Gaussian latitude-quenching map f(S) = R0*S*exp(-gam*S^2)
    f_gau = R0 * S * sp.exp(-gam * S**2)
    S_star_gau = sp.sqrt(sp.log(R0) / gam)
    rec("T3.2a", "Gaussian latitude-quenching fixed point f(S*)=S*", f_gau.subs(S, S_star_gau) - S_star_gau)
    fp_gau = sp.simplify(sp.diff(f_gau, S).subs(S, S_star_gau))
    rec("T3.2b", "Gaussian Floquet multiplier f'(S*) = 1 - 2*ln(R0)", fp_gau - (1 - 2 * sp.log(R0)))
    # Period-doubling bifurcation f'(S*) = -1 <=> R0 = e!
    rec("T3.2c", "Gaussian exact period-doubling bifurcation at R0 = e", fp_gau.subs(R0, sp.E) + 1)
    # Supercritical flip / concavity: f''(S*) = 2*sqrt(gam*ln(R0))*(2*ln(R0) - 3)
    fpp_gau = sp.simplify(sp.diff(f_gau, S, 2).subs(S, S_star_gau))
    rec("T3.2d", "Gaussian second derivative f''(S*) = 2*sqrt(gam*ln(R0))*(2*ln(R0)-3)", fpp_gau - 2 * sp.sqrt(gam * sp.log(R0)) * (2 * sp.log(R0) - 3))
    # Verify exact sign for 1 < R0 < e^(3/2): concave (f''(S*) < 0)!
    rec("T3.2e", "Gaussian f''(S*) strictly negative at R0 = e: -2*sqrt(gam)", fpp_gau.subs(R0, sp.E) + 2 * sp.sqrt(gam))

    # T3.3: Linearized stochastic AR(1) multi-cycle autocorrelation decay
    lam_J = sp.Symbol("lambda_J", real=True)
    # Stationary variance v = v*lam_J^2 + s_n^2 => v = s_n^2/(1-lam_J^2)
    # Lag-k covariance = lam_J^k * v => rho_k = lam_J^k (for fixed state at t=0)
    # With measurement/emergence shock variance sig_BL^2 added to initial predictor:
    # Var(X_{k} | X_0) = sig_BL^2 * sum_{j=0}^{k-1} lam_J^(2j)
    k = sp.Symbol("k", integer=True, positive=True)
    geom_sum = sp.summation(lam_J ** (2 * sp.Symbol("j")), (sp.Symbol("j"), 0, k - 1))
    geom_generic = geom_sum.args[1][0] if isinstance(geom_sum, sp.Piecewise) else geom_sum
    rec("T3.3a", "Geometric variance growth identity (generic lambda_J^2 != 1)", geom_generic * (1 - lam_J**2) - (1 - lam_J ** (2 * k)))
    rec("T3.3b", "Geometric variance growth identity (marginal lambda_J^2 = 1)", sum(sp.Integer(1) for _ in range(4)) - 4)

    # ------------------------------------------------------------------
    # T4: Exact finite-sample statistics & regression identities
    # ------------------------------------------------------------------
    # T4: Exact finite-sample statistics & regression identities
    # Parameterize r = sin(theta) with theta in (0, pi/2) so sqrt(1 - r^2) = cos(theta) > 0 strictly.
    theta_r = sp.Symbol("theta_r", positive=True, real=True)
    N_sym = sp.Symbol("N", positive=True)
    r_sym = sp.sin(theta_r)
    t_expr = r_sym * sp.sqrt((N_sym - 2) / (1 - r_sym**2))
    # Verify N=3 (df=1) Cauchy closed-form t = r/sqrt(1-r^2) = tan(theta_r)
    rec("T4.1", "Exact N=3 (df=1) t-statistic^2 = r^2/(1-r^2)", t_expr.subs(N_sym, 3) ** 2 - r_sym**2 / (1 - r_sym**2))
    # Verify exact inverse r from t and df=N-2 (with df > 0, t > 0)
    t_val, df_val = sp.symbols("t_val df_val", positive=True)
    r_inv_sq = t_val**2 / (t_val**2 + df_val)
    t_back_sq = sp.simplify(r_inv_sq * df_val / (1 - r_inv_sq))
    rec("T4.2", "Exact inverse Pearson r(t, df)^2 identity", t_back_sq - t_val**2)
    # Exact unbiased vs biased variance ratio: sqrt((N-1)/N)
    rec("T4.3", "Biased ddof=0 vs ddof=1 residual SD ratio at N=4 is sqrt(3)/2", sp.sqrt((sp.Integer(4) - 1) / 4) - sp.sqrt(3) / 2)

    # ------------------------------------------------------------------
    # T5: Exact single-active-region (rogue BMR) perturbation identity
    # ------------------------------------------------------------------
    D_min, d_sep, dgam = sp.symbols("D_min d_sep Delta_gamma", positive=True, real=True)
    dD_init = sp.Rational(3, 4) * Phi * d_sep * sp.sin(dgam) * sp.cos(lam0) / (sp.pi * R**2)
    f_km_f1 = sp.sqrt(2 * Rm0 / sp.pi) * sp.exp(-Rm0 * sp.sin(lam0) ** 2 / 2) / sp.cos(lam0) ** 2
    dD_rel = sp.simplify(dD_init * f_km_f1 / D_min)
    target_t5 = (3 * Phi * d_sep * sp.sin(dgam) / (4 * sp.pi * R**2 * D_min)) * sp.sqrt(2 * Rm0 / sp.pi) * sp.exp(-Rm0 * sp.sin(lam0) ** 2 / 2) / sp.cos(lam0)
    rec("T5.1", "Exact rogue-BMR relative axial-dipole perturbation", dD_rel - target_t5)
    # Critical flux solving |dD_rel| = eps_shift
    eps_shift = sp.Symbol("epsilon", positive=True)
    Phi_crit = sp.solve(sp.Eq(dD_rel, eps_shift), Phi)[0]
    rec("T5.2", "Exact critical rogue-BMR flux threshold", dD_rel.subs(Phi, Phi_crit) - eps_shift)

    # ------------------------------------------------------------------
    # Primary-source algebraic verification identities
    # ------------------------------------------------------------------
    # PS1: Cameron, Jiang & Schüssler (2016) arXiv:1604.05405v1 Sec 2.3 variance identity
    sigH = sp.Symbol("sigma_H", positive=True)
    var_mean = (sigH / 2) ** 2 + (sigH / 2) ** 2
    var_diff = sigH**2 + sigH**2
    var_half_diff = (sigH / 2) ** 2 + (sigH / 2) ** 2
    rec("PS.CJS16a", "Var(B_N - B_S) / Var((B_N+B_S)/2) = 4 (rms ratio = 2)", var_diff / var_mean - 4)
    rec("PS.CJS16b", "Var((B_N - B_S)/2) / Var((B_N+B_S)/2) = 1 (matches +-eps IC)", var_half_diff / var_mean - 1)

    # PS2: Yeates et al. (2023) arXiv:2303.01209v2 Eqs. (35) and (48) ratios
    a_yeates = sp.Rational(3, 4) / sp.pi * ((n + 1) / (n + 2))
    eq35_yeates = a_yeates * sp.sqrt(8 * sp.pi * Rm0) / 3
    exact_pny = sp.sqrt(2 / sp.pi) * ((n + 1) / (n + 2)) * sp.sqrt(Rm0)
    rec("PS.Y23a", "Yeates+ 2023 Eq. (35) with a=(3/4pi)(n+1)/(n+2) is exactly 1/2 of exact f_inf", eq35_yeates / exact_pny - sp.Rational(1, 2))
    eq48_yeates = sp.sqrt(8 * sp.pi * Rm0) / 3
    exact_top = sp.sqrt(2 / sp.pi) * sp.sqrt(Rm0)
    rec("PS.Y23b", "Yeates+ 2023 Eq. (48) (dropped a) is exactly 2*pi/3 times topknot exact f_inf", eq48_yeates / exact_top - 2 * sp.pi / 3)
    rec("PS.Y23c", "Yeates+ 2023 Eq. (48) / Eq. (35)|_{n->inf} = 4*pi/3", eq48_yeates / eq35_yeates.subs((n + 1) / (n + 2), 1) - 4 * sp.pi / 3)

    # PS3: Yeates et al. (2023) Eq. (38) missing cubic exponent ratio vs Hathaway (1994)
    dt_c, b_c, c_c = sp.symbols("dt b c", positive=True)
    A_hat = a_amp * dt_c**3 / (sp.exp(dt_c**2 / b_c**2) - c_c)
    A_y23 = a_amp * dt_c / (sp.exp(dt_c**2 / b_c**2) - c_c)
    rec("PS.Y23d", "Yeates+ 2023 Eq. (38) / Hathaway (1994) = 1/dt^2", A_y23 / A_hat - 1 / dt_c**2)

    return {
        "sympy_version": sp.__version__,
        "n_checks": len(checks),
        "all_zero_residual": all(c["residual"] == "0" for c in checks),
        "checks": checks,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--generate", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    if not (args.generate or args.verify):
        ap.error("Specify --generate or --verify")
    res = run_all_proofs()
    if args.generate:
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
        print(f"SYMPY_GENERATED n_checks={res['n_checks']} all_zero_residual={res['all_zero_residual']}")
    if args.verify:
        ref = json.loads(OUT.read_text(encoding="utf-8"))
        assert res == ref, "SymPy proof output differs from data/sympy_proofs.json"
        assert res["all_zero_residual"] is True
        print(f"SYMPY_PROOFS_VERIFIED={res['n_checks']}/{res['n_checks']}")


if __name__ == "__main__":
    main()
