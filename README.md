# PC-768: Physics-Based Prediction of the Next Solar Cycle's Peak Amplitude (`partial result`)

Certified, reproducible **partial result** for Physics Commons problem **PC-768** (`PC-000768`, *Physics-based prediction of the next solar cycle's peak amplitude*).

## Honest Scope

This repository is strictly a **partial result**. It does **not** demonstrate an operational, multi-cycle-calibrated 3D solar-dynamo forecasting system capable of reliable pre-cycle prediction of the next smoothed sunspot peak. The open problem still requires:

- high-latitude / polar-orbit magnetograph observations resolving projection and Zeeman-saturation errors in the polar caps,
- helioseismic constraints on cycle-to-cycle variations in the deep meridional circulation,
- realistic non-bipolar / $\delta$-spot emergence assimilation beyond symmetric bipoles, and
- additional independent solar cycles (Cycle 26 and beyond) to tighten out-of-sample calibration and statistical power.

## Key Verified Results

1. **Theorem 1 — Exact Spherical Sturm–Liouville / Kramers SFT Theory vs C++17 PDE:** Reduces the arbitrary-flow 1D spherical surface flux transport (SFT) equation to self-adjoint Sturm–Liouville form with weight $w(\lambda) = \cos\lambda\,e^{\Phi_u(\lambda)}$ ($\Phi_u(\lambda) = \frac{R_\odot}{\eta}\int_0^\lambda u(s)\,ds$), deriving zero-free-parameter Kramers expressions for both the asymptotic dipole amplification factor $f_\infty^{\mathrm{KM}}(\lambda_0)$ and the fundamental dipolar decay rate $\gamma_1^{\mathrm{KM}}$. Verified against an independent zero-warning ISO C++17 conservative Scharfetter–Gummel finite-volume PDE (signed flux conserved to $1.87\times10^{-15}\text{–}1.47\times10^{-14}$) across all four Petrovay, Nagy & Yeates (2020) flows:
   - Flow 3 (Lemerle & Charbonneau 2017, $u_0=17\,\mathrm{m/s}$, $\eta=600\,\mathrm{km^2/s}$): **$-0.51\%$** at $0^\circ$, **$-0.39\%$** at $5^\circ$, **$-0.06\%$** at $10^\circ$, **$+0.48\%$** at $15^\circ$, **$+1.16\%$** at $20^\circ$ (vs $+5.1\%$ error at $0^\circ$ for PNY20 Eq. (25)).
   - Flow 4 (Wang 2017 low-latitude flow, where PNY20 Eq. (25) errs by $+23.1\%$ at $0^\circ$): Kramers gives $12.230$ vs PDE $11.516$ ($-5.8\%$ at $0^\circ$).
   - Without radial decay ($\tau = \infty$), $\tau_1^{\mathrm{KM}} \in [5.96\times10^9,\;3.18\times10^{15}]\,\mathrm{yr}$ across Flows 1–4.
2. **Theorem 2 — Illustrative Linear-Gaussian MMSE Algebra (Assumed Parameters; Not an Empirical Forecast Bound):** Contrasts two covariance assumptions at assumed $(\sigma_D, \beta, \sigma_{\mathrm{dyn}}) = (1.0\,\mathrm{G}, 50\,\mathrm{SSN/G}, 20\,\mathrm{SSN})$ and $(\sigma_{\mathrm{rem}}, \sigma_{\mathrm{obs}}) = (0.6, 0.15)\,\mathrm{G}$: Model A (errors-in-variables, $\mathrm{Cov}(D_{\min}, \Delta D_{\mathrm{rem}}) = 0$) gives $w_A^* = 36.17\,\mathrm{SSN/G}$ and $\mathrm{RMSE}_{\min,A} = 33.04\,\mathrm{SSN}$ (C++17 200k MC: `33.06`), whereas Model B (independent forward build-up, $\mathrm{Cov}(D_{\mathrm{true}}, \Delta D_{\mathrm{rem}}) = 0$) gives $w_B^* = 48.30\,\mathrm{SSN/G}$ and $\mathrm{RMSE}_{\min,B} = 36.80\,\mathrm{SSN}$ (MC: `36.81`) with unshrunk $\mathrm{RMSE}(\beta) = 36.83\,\mathrm{SSN}$ in both (penalty only `0.026 SSN` under Model B). With the measured SILSO lag-1 autocorrelation (`0.2580`), the model's persistence RMSE is **`65.60 SSN`**, above Model A's unshrunk `64.03 SSN` at `(1.2, 0.20) G`. All prior claims of an empirical error floor, lead-time horizon, "worse than persistence" remark, and Section 5.3 Cycle 26 inference are withdrawn (`N = 4` WSO build-up checks give $p \in [0.126, 0.865]$ for both models).
3. **Theorem 3 — Nonlinear Babcock–Leighton Saturation & Multi-Cycle Memory:** Contrasts algebraic $p=2$ saturation ($f'(S^*) = (2-R_0)/R_0 > -1$ for all $R_0 > 1$, inflection at $R_0 = 4$) with Gaussian latitude quenching ($f'(S^*) = 1 - 2\ln R_0$, exact period-doubling bifurcation at $R_0 = e \approx 2.7182818$, verified in C++17 at $R_0 = 3.0$ with period-2 ratio $\sqrt{3} = 1.7320508$ vs fixed-point ratio $1.0000000$ for algebraic $p=2$ at $R_0 = 3.5$), plus exact Jensen downward bias ($-4.279\%$ theory vs $-4.200\%$ MC at $R_0 = 2.5$, $20\%$ perturbation SD) and rapid alternating multi-cycle memory loss ($\rho_1^{\mathrm{AR(1)}} = -0.3863$, $\rho_2 = +0.1492$ at $R_0 = 2.0$; C++17 nonlinear MC: $-0.286, +0.066, -0.015$).
4. **Theorem 4 — Finite-Sample ($N=4,5$) Power & Live SILSO V2.0 + WSO 1976–2026 Audit:**
   - Official live SILSO V2.0 definitive peaks: Cycle 24 = **`116.4 ± 8.2`** (`2014-04`), Cycle 25 = **`160.9 ± 22.5`** (`2024-10`). On Cycles 21–25 ($N=5$), LOOCV climatology RMSE (each target left out of its own mean) = **`50.81`** SSN (vs non-comparable in-sample SD `40.65`), and persistence RMSE = **`51.65`** SSN (using Cycle 20 peak `156.6` for Cycle 21). On Cycles 22–25 ($N=4$) without Cycle 20, persistence RMSE = **`43.35`** SSN vs LOOCV climatology **`46.47`** SSN (C21–25 folds; `46.40` C22–25 only).
   - Live WSO 20 nHz filtered polar field at SILSO minima (Cycles 21–25, $N=5$): $r = 0.8519$, $p = 0.0669$ (not significant at $p < 0.05$), LOOCV RMSE = `40.61` (zero-int) / `39.58` (OLS) on C21–25 (`40.30` / `37.54` on C22–25), causal Cycle 25 prediction = `121.83 ± 101.85` (zero-int, 95% PI) and `141.12 ± 172.61` (OLS, 95% PI). Although numerically below LOOCV climatology and persistence, five cycles are far too few to establish (or rule out) genuine predictive skill either way.
   - Fisher-$z$ 80%-power minimum detectable $|\rho|$: `0.9927` ($N=4$), `0.9627` ($N=5$), `0.8491` ($N=8$), `0.5912` ($N=20$).
   - **Karak (2026) Table 2 (`134` rows, `128` numeric, `13` pre-2016 scaled $\times 1.43$):** mean **`132.21`**, SD **`34.67`**, RMSE **`44.90`** vs `160.9`. Raw `111/128` (`86.7%`) and scaled `106/128` (`82.8%`) underpredicted Cycle 25; all `9/9` `physics_sft_dynamo` entries underpredicted (mean `112.27`, RMSE `49.88`). Among `97` numeric rows with uncertainty ranges, claimed $1\sigma$ covered `30/97` (`30.9%`) and $2\sigma$ covered `49/97` (`50.5%`).
   - **Cycle 26 observational status (WSO through `2026-01-09`, header updated `2026-08-10`):** `Nf = -0.32 G`, `Sf = +0.16 G`, `Avgf = -0.24 G` (post-reversal peak `-0.28 G` in `2025-06`). Empirical remaining build-up on Cycles 22–25 (`N = 4`, $\tau = 1\text{–}5\,\mathrm{yr}$) spans $p \in [0.126, 0.865]$ for both Model A and Model B independence tests; no Theorem 2 horizon inference is drawn.
5. **Theorem 5 — Rogue Active-Region Perturbation Budget:** For Flow 1 ($u_0=11\,\mathrm{m/s}$, $\eta=250\,\mathrm{km^2/s}$), an identical BMR at $5^\circ$ exerts **`26.84×`** the axial-dipole perturbation of one at $20^\circ$ (**`1451.2×`** vs $30^\circ$, including $\cos\lambda$, consistent with the critical fluxes; transfer-factor ratios $f_\infty^{\mathrm{KM}}$ alone are `25.32` and `1261.6`); a single $5^\circ$ anti-Hale region ($d=0.05\,\mathrm{rad}$, $D_{\min}=2.5\,\mathrm{G}$) shifts Cycle 26's dipole by $20\%$ at critical flux **`4.22 × 10²² Mx`**.
6. **Primary-Source Audit (`9` calculated checks with `7` discrepancies/rounding notes + `9` manual-reading items):** Verified calculated discrepancies in `arXiv:2303.01209v2` (Eqs. (35), (38), (48)), `arXiv:1807.01543v1` (Eq. (22) $p$-value: exact $N=4$ two-sided $0.010000$ vs printed $0.045$), `arXiv:2604.16183v2` (Cycle 24 peak `113.3` vs SILSO `116.4`, §12 $\sigma=39$ vs Fig. 4 `34.87` / Table 2 `34.67`, duplicate rows), and rounding/ddof/notation notes in `arXiv:2009.02299v1`, `arXiv:1907.02107v2`, and `arXiv:1604.05405v1`.

## Repository Contents

| Path | Description |
| --- | --- |
| [`proof.md`](proof.md) | Complete derivations, certified numeric tables, observational audit, errata matrix, and honest scope |
| [`log.md`](log.md) | Chronological development log documenting caught bugs, fixes, and verification runs |
| [`verify.sh`](verify.sh) | Deterministic offline verifier (refuses `-O` / `PYTHONOPTIMIZE=1`, builds ISO C++17 `-Werror`, replays all proofs/audits and 28 tamper tests) |
| [`manifest.json`](manifest.json) | SHA-256 manifest covering all tracked repository files (except `manifest.json` and `check_output.txt`) |
| [`check_output.txt`](check_output.txt) | Byte-identical output from double-run verification and fresh remote clean-clone replay |
| `src/common_guard.py` | Optimization-mode refusal guard (`python3 -O`, `PYTHONOPTIMIZE>=1`) |
| `src/sympy_solar_proofs.py` | 47 exact SymPy 1.14.0 proofs (zero residual) |
| `src/arb_solar_cert.py` | 80-digit outward-rounded `python-flint` Arb certifications for T1–T5 |
| `src/cpp17_solar_crosscheck.cpp` | Zero-warning ISO C++17 Scharfetter–Gummel 1D SFT PDE, BL Monte Carlo, and statistical cross-checks |
| `src/build_data.py` | Offline extractor used once against local observatory downloads to build compact derived JSONs |
| `src/audit_observations.py` | Reproducible audit of SILSO V2.0, WSO 1976–2026, Petrovay (2020) Table 1, and Karak (2026) Table 2 |
| `src/audit_primary_sources.py` | Primary-source audit split strictly into `checked_by_calculation` and `manual_reading_only` |
| `src/tamper_and_leak_checks.py` | 28 adversarial copy-and-corrupt tamper tests plus leak, forbidden-file, and Markdown math-balance checks |
| `src/build_manifest.py` | Deterministic SHA-256 manifest builder and verifier |
| `src/build_trace.py` | Redacted `pc-trace/1` trajectory extractor |
| `data/*.json` | Compact derived tables and certified outputs (zero raw PDFs, `.tex`, or observatory dumps redistributed) |
| `trace/events.jsonl` | Redacted `pc-trace/1` tool-call research trajectory |

## Reproduction

Requires Python 3.13 (`sympy`, `python-flint`, `numpy`, `scipy`) and `g++` (ISO C++17).

```bash
bash verify.sh
```

Expected final line: `ALL_CHECKS_PASSED`.

## Relation to Earlier Submissions

Builds on **none**. A live GitHub search across `OpenRSI-Foundation/physics-commons` confirmed zero prior accepted or active solution issues for `PC-768`.

## License

Code under Apache-2.0; text and derived data under CC BY 4.0 (see [`LICENSE`](LICENSE)).
