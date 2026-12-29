# PC-768 Development Log

Chronological record of research steps, caught bugs, fixes, and verification stages. Raw logs and private backups remain outside the public repository.

## 1. Collision Check and Primary Sources

- Verified zero accepted or active `PC-768` solution issues on `OpenRSI-Foundation/physics-commons` across all GraphQL and REST search pages (`per_page=100`, single page covering all results: `PC-000768` = 0 hits; `solar cycle` = 18 hits, zero `PC-768`; `sunspot` = 0; `peak amplitude solar` = 0; `Babcock` = 4, none `PC-768`; `polar field solar` = 2, none `PC-768`).
- Noted related upheld challenge `#8308` on `PC-1152` regarding `arXiv:2604.16183v2`, reinforcing direct source verification of every claim and equation.
- Downloaded official live observatory series (`SILSO` `SN_ms_tot_V2.0.csv`, `WSO_Polar.html` updated `2026-08-10`) and primary arXiv sources/PDFs (`1012.5513`, `1406.5564`, `1604.05405`, `1807.01543`, `1907.02107`, `2009.02299`, `2303.01209`, `2303.12648`, `2604.16183`), plus abstract checks of `2512.17359` and `2607.03178`. Extracted PDF text with Ghostscript `txtwrite` to verify exact PDF-printed equation numbers. Confirmed HTTP `200` on all cited URLs; replaced Springer URL (`503` bot-wall) with open-access `https://arxiv.org/abs/2303.12648` (`200`).
- Kept zero third-party PDFs, `.tex` sources, tarballs, or raw observatory dumps inside the public repository; only compact derived tables were written to `data/`.

## 2. Bugs Caught and Fixed During Derivation and Implementation

1. **Karak Table 2 `Kleeorin24` method string:** The ampersand in `Dynamo model \& neural network` caused column splitting during initial parsing; fixed explicitly in `src/build_data.py` as `hybrid_dynamo_ml`.
2. **Karak Table 2 `1.43×` V1.0-to-V2.0 scaling catch:** Initial unscaled Table 2 mean (`127.76`) differed from Karak's printed `132.20`. Checking the caption revealed `1.43×` scaling for pre-2016 entries (`13` rows), which shifted the recomputed mean to `132.2068` (matching text `132.20` and Fig. 4 `132.35`), while exposing the true §12 SD discrepancy (`39` vs Fig. 4 `34.87` and recomputed `34.53 ddof=0 / 34.67 ddof=1`).
3. **Bhowmik et al. (2023) Eq. (5) convention check:** Initially flagged `exp(-lambda^2/lambda_R^2)` as a potential missing factor of `2`; downloading `arXiv:1406.5564` confirmed Jiang et al. (2014) used `exp(-lambda^2/110)` directly. Reclassified honestly under `manual_reading_only` as a convention/notation ambiguity ($\sqrt{2}$ difference relative to PNY20/Yeates).
4. **SymPy `T1.2` `.subs()`/`.doit()` ordering bug:** Caught on the first batch compute run (`RC=1` in 12 s); calling `.subs(Derivative(Phi_u, lambda), ...)` before `.doit()` left derivatives hidden inside `exp(Phi_u)*psi`. Fixed by calling `.doit()` first and substituting second- then first-order derivatives.
5. **SymPy `T1.8`, `T3.3`, `T4.1` algebraic hygiene:** Rewrote `T1.8` using explicit polar-boundary vanishing plus degree-3 polynomial FTC check; split `T3.3` into generic ($\lambda_J^2 \ne 1$) and marginal ($\lambda_J^2 = 1$) cases; parameterized `T4.1` with $r = \sin\theta_r$ so $\sqrt{1-r^2} > 0$ strictly without `force=True`.
6. **SymPy `T3.1c` REAL algebra catch:** Mental algebra wrote $f''(S^*) = -2(R_0-3)\sqrt{R_0-1}/R_0^2$ (inflection at $R_0=3$); SymPy caught the residual $\sqrt{R_0-1}(4R_0-14)/R_0^2$, establishing the exact formula $2(R_0-4)\sqrt{R_0-1}/R_0^2$ (exact inflection at $R_0 = 4$). Updated `src/arb_solar_cert.py` to match.
7. **Arb `enc()` outward-rounding edge case:** `arb(pi.lower().str(18, radius=False)) <= pi` evaluated to `False` when nearest-decimal rounding crept above `pi.lower()`. Replaced with a scale-aware widening loop guaranteeing strict `arb(s_lo) <= x <= arb(s_hi)`.
8. **Arb `GL32` interval blow-up & `acb.integral` 2-arg callback:** First `arb_solar_cert.py` run produced `nan` in Flows 1–2 because running Legendre Newton iteration directly on interval balls blew up recurrence widths, and failed in Flows 3–4 because `python-flint 0.9.0` `acb.integral` calls `fn(z, analytic)` with 2 arguments. Fixed with midpoint Newton refinement plus verified sign-change root bracketing (`sum(w) = 2.0 +/- 1.26e-48`) and 2-argument callbacks.
9. **Arb `student_t_p_two` `df=5` branch-point drift:** Comparing certified `t_crit` values against SciPy revealed `df=1..4` matched to $<10^{-14}$ while `df=5` drifted by `-1.20e-4` due to the square-root endpoint branch point of $(1-z^2)^{3/2}$ at $z=1$. Fixed using the entire holomorphic trigonometric substitution $z = \sin\theta$, reducing the integrand to $\cos^{\mathrm{df}-1}\theta$.
10. **T3 AR(1) vs fixed-shock correlation clarification & C++17 `rho_1=0` MC note:** Separated exact dynamical AR(1) autocorrelation $\rho_k^{\mathrm{AR(1)}} = [f'(S^*)]^k$ from the fixed-relative-shock signal factor in `arb_solar_cert.py`, and explicitly noted that the C++17 T2 Monte Carlo draws are i.i.d. ($\rho_1 = 0$, persistence RMSE $75.98$ vs $\sqrt{2}\sigma_S = 76.16$) while the Arb T2 table uses $\rho_1 = 0.45$ (superseded in Revision 2 by measured SILSO lag-1 `0.258006`).

## 3. Verification Stages

- **SymPy 1.14.0:** `47/47` proofs verified with exact zero residual (including Revision 2 `T2.6`–`T2.9` for Model B).
- **Arb 0.9.0 (80 dps):** All T1–T5 certifications and primary-source ratios generated and verified with strict outward-rounded `[lo, hi]` enclosures.
- **ISO C++17 (`-std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror`):** Zero-warning build, signed magnetic flux conserved to `1.87e-15–1.47e-14` across Flows 1–4 (+ Flow 1 alt), independent 200,000-draw MC cross-check for T2/T3, and independent Student-$t$ / Table 1 checks.
- **Observational & Primary-Source Audits:** Live SILSO V2.0 (25 cycles), WSO 20 nHz (1,795 records, Cycles 21–25 + Cycle 26 status through `2026-01-09`), Petrovay (2020) Table 1, Karak (2026) Table 2 (`134` rows), and `9` calculated / `9` manual-reading primary-source checks.
- **Adversarial Tamper & Hygiene Suite:** `28/28` copy-and-corrupt tamper tests rejected (including `python3 -O` and `PYTHONOPTIMIZE=1/2` refusal across 6 scripts), `PYC_COUNT=0`, `FORBIDDEN_FILES=0`, `LEAK_HITS=0`, balanced `$$` and `$` delimiters in all Markdown files.
- **Determinism & Clean-Clone Replay:** Double-run `verify.sh` byte-identical, followed by fresh remote clean-clone replay matching byte-for-byte.

## 4. Revision 1 (Review Fixes)

1. **Matched LOOCV climatology & persistence benchmark (`src/audit_observations.py`, `proof.md` §5.2, `README.md`):**
   - Previous text quoted the in-sample Cycles 21–25 SD (`40.65` SSN, target included in mean) against LOOCV WSO precursors and compared Cycles 22–25 persistence (`43.35` SSN) without explicitly matching target cycles.
   - Added exact LOOCV climatology (each target excluded from its own mean): `50.81` SSN on Cycles 21–25 (exact $\frac{5}{4}\times 40.6515$, asserted in code), `57.83` on Cycles 1–25, `58.58` on Cycles 2–25, and `46.47` (`46.40` C22–25 only) on Cycles 22–25.
   - Added matched target-cycle persistence on Cycles 21–25 (`51.65` SSN using official SILSO Cycle 20 peak `156.6` for Cycle 21) alongside Cycles 22–25 persistence (`43.35` SSN) and WSO LOOCV RMSEs restricted to target Cycles 22–25 (`37.37/36.25`, `40.30/37.54`, `40.76/37.05`). Added causal Cycle 25 climatology (`185.53`, err `-24.63`).
   - Replaced the "tie climatology" phrasing with an explicit statistical caveat that all three WSO metrics fail $p < 0.05$ (`0.0669–0.1082`), span `204–415` SSN in causal 95% PIs, and five cycles are far too few to establish or rule out skill either way.
2. **Rogue active-region dipole-perturbation ratios including $\cos\lambda$ (`src/arb_solar_cert.py`, `proof.md` §6, `README.md`):**
   - Clarified that `25.317` ($5^\circ/20^\circ$), `1261.6` ($5^\circ/30^\circ$), and `4.372` ($15^\circ/20^\circ$) are ratios of the transfer factor $f_\infty^{\mathrm{KM}}$ alone.
   - Added 80-dps Arb certified dipole-perturbation ratios for identical bipoles carrying $\cos\lambda_0$ (asserted equal to $\Phi_{\mathrm{crit}}(\lambda_2)/\Phi_{\mathrm{crit}}(\lambda_1)$): `26.84×` ($5^\circ/20^\circ$), `1451.2×` ($5^\circ/30^\circ$), and `4.49×` ($15^\circ/20^\circ$).

## 5. Revision 2 (Review Fixes)

1. **Relabeled Theorem 2 as illustrative linear-Gaussian algebra & withdrew overstated forecasting claims (`src/sympy_solar_proofs.py`, `src/arb_solar_cert.py`, `src/cpp17_solar_crosscheck.cpp`, `src/audit_observations.py`, `src/tamper_and_leak_checks.py`, `proof.md` §3/§5.3, `README.md`):**
   - Withdrew all claims of an empirical "irreducible error floor," a "lead-time horizon," unshrunk regression being "worse than persistence" at $\sigma_{\mathrm{rem}} = 1.2\,\mathrm{G}$, and the Section 5.3 Cycle 26 horizon inference from Theorem 2.
   - Added empirical WSO remaining build-up and independence tests on Cycles 22–25 ($N = 4$, `df = 2`, $\tau = 1\text{–}5\,\mathrm{yr}$) in `src/audit_observations.py` (`lead0` and `at_min` references). All tests are non-significant ($p \in [0.1262, 0.8653]$), so $N = 4$ cannot distinguish Model A ($\mathrm{Cov}(D_{\min}, \Delta D_{\mathrm{rem}}) = 0$) from Model B ($\mathrm{Cov}(D_{\mathrm{true}}, \Delta D_{\mathrm{rem}}) = 0$); point estimates of $r(D_{\min}, \Delta D_{\mathrm{rem}})$ at $\tau = 3\text{–}5\,\mathrm{yr}$ are `+0.62` to `+0.87`.
   - Added Model B (independent forward build-up / Berkson) alongside Model A in SymPy (`T2.6`–`T2.9`, bringing total to `47/47`), 80-dps Arb (`T2_illustrative_gaussian_indep_buildup_grid`, feasible for $\sigma_{\mathrm{rem}} \le \sigma_D = 1.0\,\mathrm{G}$), and ISO C++17 200,000-draw MC (`w_B* = 48.30 SSN/G`, `RMSE_min = 36.80` theory / `36.81` MC, unshrunk `36.83` theory / `36.84` MC, penalty only `0.026 SSN` at `0.6 / 0.15 G`).
   - Replaced the superseded assumed $\rho_1 = 0.45$ (`56.48 SSN` persistence RMSE) in `src/arb_solar_cert.py` with the measured SILSO V2.0 Cycles 1–25 lag-1 autocorrelation (`0.258006`), raising model persistence RMSE to `65.60 SSN`, above Model A's unshrunk `64.03 SSN` at `(1.2, 0.20) G`.
   - Renamed `T2_mmse_horizon_grid` to `T2_illustrative_gaussian_eiv_grid` and updated tamper test `T19`.
