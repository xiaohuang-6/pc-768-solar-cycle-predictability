"""Offline observational audit of SILSO V2.0 (Cycles 1-25), WSO (1976-2026),
Petrovay (2020) Table 1, and Karak (2026) Table 2 (Cycle 25 forecasts).

Modes:
  --generate : compute and write data/observation_audit.json
  --verify   : recompute and assert exact match against data/observation_audit.json
"""

from __future__ import annotations

import common_guard  # noqa: F401
import argparse
import json
import math
import pathlib
from collections import Counter

import numpy as np
from scipy import stats

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
OUT = DATA / "observation_audit.json"


def compute_audit() -> dict:
    sw = json.loads((DATA / "silso_wso_summary.json").read_text(encoding="utf-8"))
    k2 = json.loads((DATA / "karak_table2_audit.json").read_text(encoding="utf-8"))
    cycles = sw["cycles_1_to_25"]
    assert len(cycles) == 25

    peaks_all = np.array([c["max_ssn"] for c in cycles], dtype=float)
    assert math.isclose(peaks_all[23], 116.4, abs_tol=1e-9), "Cycle 24 peak mismatch"
    assert math.isclose(peaks_all[24], 160.9, abs_tol=1e-9), "Cycle 25 peak mismatch"

    # Long-record climatology & persistence benchmark (Cycles 2-25, N=24)
    y_next = peaks_all[1:]
    y_prev = peaks_all[:-1]
    clim_mean = float(np.mean(peaks_all))
    clim_sd = float(np.std(peaks_all, ddof=1))
    rho1_all, p_rho1_all = stats.pearsonr(y_prev, y_next)
    pers_rmse_all = float(np.sqrt(np.mean((y_next - y_prev) ** 2)))
    clim_rmse_all = float(np.sqrt(np.mean((y_next - np.mean(peaks_all)) ** 2)))
    # LOOCV climatology (each target cycle left out of the 25-cycle mean)
    clim_loo_err_all_25 = np.array([peaks_all[i] - np.mean(np.delete(peaks_all, i)) for i in range(25)])
    clim_loocv_rmse_c1_25 = float(np.sqrt(np.mean(clim_loo_err_all_25 ** 2)))
    clim_loocv_rmse_c2_25 = float(np.sqrt(np.mean(clim_loo_err_all_25[1:] ** 2)))

    # Modern WSO era (Cycles 21-25, N=5)
    peaks_21_25 = peaks_all[20:25]
    peaks_20_24 = peaks_all[19:24]  # preceding peaks for C21-C25 (uses C20=156.6 for C21)
    assert math.isclose(peaks_all[19], 156.6, abs_tol=1e-9), "Cycle 20 peak mismatch"
    pers_rmse_21_25 = float(np.sqrt(np.mean((peaks_21_25 - peaks_20_24) ** 2)))
    pers_rmse_22_25 = float(np.sqrt(np.mean((peaks_21_25[1:] - peaks_21_25[:-1]) ** 2)))
    clim_rmse_21_25 = float(np.sqrt(np.mean((peaks_21_25 - np.mean(peaks_21_25)) ** 2)))
    # Strict LOOCV climatology: each target cycle left out of its own mean
    clim_loo_err_21_25 = np.array([peaks_21_25[i] - np.mean(np.delete(peaks_21_25, i)) for i in range(5)])
    clim_loocv_rmse_21_25 = float(np.sqrt(np.mean(clim_loo_err_21_25 ** 2)))
    assert math.isclose(clim_loocv_rmse_21_25, (5.0 / 4.0) * clim_rmse_21_25, rel_tol=0.0, abs_tol=1e-12)
    # Matching target Cycles 22-25 (N=4) using same C21-25 leave-one-out fold structure
    clim_loocv_21_25_on_22_25 = float(np.sqrt(np.mean(clim_loo_err_21_25[1:] ** 2)))
    # Also LOOCV climatology strictly within Cycles 22-25 (N=4, 3-cycle mean)
    peaks_22_25 = peaks_21_25[1:]
    clim_loo_err_22_25_only = np.array([peaks_22_25[i] - np.mean(np.delete(peaks_22_25, i)) for i in range(4)])
    clim_loocv_rmse_22_25_only = float(np.sqrt(np.mean(clim_loo_err_22_25_only ** 2)))
    # Causal Cycle 25 climatology prediction (mean of Cycles 21-24)
    clim_causal_c25_pred = float(np.mean(peaks_21_25[:4]))
    clim_causal_c25_err = float(peaks_21_25[4] - clim_causal_c25_pred)

    # WSO live series precursor audit (Cycles 21-25, N=5)
    wso_c = sw["wso"]["cycles_21_to_25"]
    wso_peak_abs = np.array([c["peak_abs_Avgf_G"] for c in wso_c], dtype=float)
    wso_at_min = np.array([c["at_min_abs_Avgf_G"] for c in wso_c], dtype=float)
    wso_pm05 = np.array([c["pm05yr_mean_abs_Avgf_G"] for c in wso_c], dtype=float)

    def eval_precursor(name: str, x: np.ndarray, y: np.ndarray) -> dict:
        n = len(x)
        r, p = stats.pearsonr(x, y)
        # Zero-intercept fit on all N
        c0 = float(np.dot(x, y) / np.dot(x, x))
        resid0 = y - c0 * x
        rms0_ddof0 = float(np.sqrt(np.mean(resid0 ** 2)))
        rms0_ddof1 = float(np.sqrt(np.sum(resid0 ** 2) / (n - 1)))
        # OLS with intercept on all N
        sl, ic, _, _, _ = stats.linregress(x, y)
        resid_ols = y - (sl * x + ic)
        rms_ols_df = float(np.sqrt(np.sum(resid_ols ** 2) / (n - 2)))
        # Strict LOOCV (zero-intercept and OLS)
        loo_err0, loo_err_ols = [], []
        for i in range(n):
            mask = np.arange(n) != i
            xm, ym = x[mask], y[mask]
            c_m = float(np.dot(xm, ym) / np.dot(xm, xm))
            loo_err0.append(float(y[i] - c_m * x[i]))
            sl_m, ic_m, _, _, _ = stats.linregress(xm, ym)
            loo_err_ols.append(float(y[i] - (sl_m * x[i] + ic_m)))
        loo_rmse0 = float(np.sqrt(np.mean(np.array(loo_err0) ** 2)))
        loo_rmse_ols = float(np.sqrt(np.mean(np.array(loo_err_ols) ** 2)))
        loo_rmse0_22_25 = float(np.sqrt(np.mean(np.array(loo_err0[1:]) ** 2)))
        loo_rmse_ols_22_25 = float(np.sqrt(np.mean(np.array(loo_err_ols[1:]) ** 2)))
        # Strict causal prediction of Cycle 25 trained ONLY on Cycles 21-24
        c24_m = float(np.dot(x[:4], y[:4]) / np.dot(x[:4], x[:4]))
        pred25_0 = c24_m * float(x[4])
        sl24, ic24, _, _, _ = stats.linregress(x[:4], y[:4])
        pred25_ols = sl24 * float(x[4]) + ic24
        # 95% out-of-sample prediction interval half-width for Cycle 25 (trained on 21-24)
        s0_24 = float(np.sqrt(np.sum((y[:4] - c24_m * x[:4]) ** 2) / 3.0))
        pi95_hw_0 = float(stats.t.ppf(0.975, df=3) * s0_24 * math.sqrt(1.0 + x[4] ** 2 / float(np.sum(x[:4] ** 2))))
        s_ols_24 = float(np.sqrt(np.sum((y[:4] - (sl24 * x[:4] + ic24)) ** 2) / 2.0))
        xbar24 = float(np.mean(x[:4]))
        pi95_hw_ols = float(stats.t.ppf(0.975, df=2) * s_ols_24 * math.sqrt(1.0 + 0.25 + (x[4] - xbar24) ** 2 / float(np.sum((x[:4] - xbar24) ** 2))))
        return {
            "name": name,
            "n": n,
            "pearson_r": round(float(r), 6),
            "p_two_sided": round(float(p), 6),
            "zero_int_slope": round(c0, 4),
            "zero_int_rms_ddof0": round(rms0_ddof0, 4),
            "zero_int_rms_ddof1": round(rms0_ddof1, 4),
            "ols_slope": round(float(sl), 4),
            "ols_intercept": round(float(ic), 4),
            "ols_se_resid": round(rms_ols_df, 4),
            "loocv_rmse_zero_int": round(loo_rmse0, 4),
            "loocv_rmse_ols": round(loo_rmse_ols, 4),
            "loocv_rmse_zero_int_c22_to_c25": round(loo_rmse0_22_25, 4),
            "loocv_rmse_ols_c22_to_c25": round(loo_rmse_ols_22_25, 4),
            "causal_c25_pred_zero_int": round(pred25_0, 2),
            "causal_c25_err_zero_int": round(float(y[4] - pred25_0), 2),
            "causal_c25_pi95_hw_zero_int": round(pi95_hw_0, 2),
            "causal_c25_pred_ols": round(pred25_ols, 2),
            "causal_c25_err_ols": round(float(y[4] - pred25_ols), 2),
            "causal_c25_pi95_hw_ols": round(pi95_hw_ols, 2),
        }

    wso_eval = [
        eval_precursor("WSO_20nHz_peak_abs_Avgf_G", wso_peak_abs, peaks_21_25),
        eval_precursor("WSO_20nHz_at_SILSO_min_G", wso_at_min, peaks_21_25),
        eval_precursor("WSO_20nHz_pm05yr_mean_G", wso_pm05, peaks_21_25),
    ]

    # Petrovay (2020) LRSP Table 1 exact reproduction (N=4: Cycles 21-24)
    pt1 = sw["petrovay2020_table1_c21_to_c24"]
    y4 = np.array(pt1["ssn_v2"], dtype=float)
    pt1_pub = {
        "wso_max_G": (177.4, 25.9),
        "wso_min_G": (188.8, 24.8),
        "D_max_G": (51.3, 16.8),
        "D_min_G": (57.5, 21.9),
    }
    pt1_audit = {}
    for col, (pub_c, pub_s) in pt1_pub.items():
        x4 = np.array(pt1[col], dtype=float)
        c0 = float(np.dot(x4, y4) / np.dot(x4, x4))
        res0 = y4 - c0 * x4
        rms0_n = float(np.sqrt(np.mean(res0 ** 2)))
        rms0_n1 = float(np.sqrt(np.sum(res0 ** 2) / 3.0))
        r4, p4 = stats.pearsonr(x4, y4)
        # LOOCV zero-int & OLS at N=4
        e0, eo = [], []
        for i in range(4):
            m = np.arange(4) != i
            cm = float(np.dot(x4[m], y4[m]) / np.dot(x4[m], x4[m]))
            e0.append(float(y4[i] - cm * x4[i]))
            slm, icm, _, _, _ = stats.linregress(x4[m], y4[m])
            eo.append(float(y4[i] - (slm * x4[i] + icm)))
        pt1_audit[col] = {
            "coef_exact": round(c0, 4),
            "coef_published": pub_c,
            "rms_ddof0_exact": round(rms0_n, 4),
            "rms_ddof0_published": pub_s,
            "rms_ddof1_unbiased": round(rms0_n1, 4),
            "pearson_r": round(float(r4), 6),
            "p_two_sided": round(float(p4), 6),
            "loocv_rmse_zero_int": round(float(np.sqrt(np.mean(np.array(e0) ** 2))), 4),
            "loocv_rmse_ols": round(float(np.sqrt(np.mean(np.array(eo) ** 2))), 4),
        }

    # Audit Karak (2026) Table 2 (Cycle 25 forecasts)
    c25_obs = 160.9
    c25_obs_sd = 22.5
    entries = k2["entries"]
    num_raw = []
    num_scaled = []
    num_dedup_scaled = []
    seen_exact = set()
    by_class: dict[str, list[float]] = {}
    cov_1sig_pred_only = []
    cov_2sig_pred_only = []
    cov_1sig_quad = []
    for e in entries:
        v = e["value"]
        if v is None:
            continue
        fac = 1.43 if e["scale_v1_to_v2_le2015"] else 1.0
        vs = v * fac
        num_raw.append(v)
        num_scaled.append(vs)
        sig_key = (e["key"], v, e["err_lo"], e["err_hi"])
        if sig_key not in seen_exact:
            seen_exact.add(sig_key)
            num_dedup_scaled.append(vs)
        by_class.setdefault(e["method_class"], []).append(vs)
        if e["err_lo"] is not None and e["err_hi"] is not None:
            elo = e["err_lo"] * fac
            ehi = e["err_hi"] * fac
            cov_1sig_pred_only.append((vs - elo) <= c25_obs <= (vs + ehi))
            cov_2sig_pred_only.append((vs - 2 * elo) <= c25_obs <= (vs + 2 * ehi))
            elo_q = math.sqrt(elo ** 2 + c25_obs_sd ** 2)
            ehi_q = math.sqrt(ehi ** 2 + c25_obs_sd ** 2)
            cov_1sig_quad.append((vs - elo_q) <= c25_obs <= (vs + ehi_q))

    arr_raw = np.array(num_raw)
    arr_sc = np.array(num_scaled)
    arr_dd = np.array(num_dedup_scaled)
    class_stats = {}
    for cls, vals in sorted(by_class.items()):
        a = np.array(vals)
        class_stats[cls] = {
            "n": len(vals),
            "mean_scaled": round(float(a.mean()), 2),
            "std_ddof1_scaled": round(float(a.std(ddof=1)) if len(a) > 1 else 0.0, 2),
            "rmse_vs_160p9": round(float(np.sqrt(np.mean((a - c25_obs) ** 2))), 2),
            "n_underpredicted": int(np.sum(a < c25_obs)),
        }

    # Check exact Cycle 25->26 WSO buildup fraction vs Cycles 21-25 lead-time curve
    lead_means = {}
    for tau in ["0", "1", "2", "3", "4", "5"]:
        vals = [c["lead_profile_abs_Avgf_G"][tau] for c in wso_c if tau in c["lead_profile_abs_Avgf_G"]]
        lead_means[tau] = round(float(np.mean(vals)), 4)

    # Empirical fraction of final min polar field achieved at tau=3, 4 yr before minimum (C22-C25)
    frac_at_tau = {}
    for tau in ["0", "1", "2", "3", "4", "5"]:
        fr = [
            c["lead_profile_abs_Avgf_G"][tau] / c["at_min_abs_Avgf_G"]
            for c in wso_c
            if tau in c["lead_profile_abs_Avgf_G"]
        ]
        frac_at_tau[tau] = {
            "n_cycles": len(fr),
            "mean_frac": round(float(np.mean(fr)), 4),
            "min_frac": round(float(np.min(fr)), 4),
            "max_frac": round(float(np.max(fr)), 4),
        }

    # Empirical test of remaining build-up uncertainty & independence (Cycles 22-25, N=4)
    wso_c_lead = [c for c in wso_c if "4" in c["lead_profile_abs_Avgf_G"]]
    buildup_audit = {}
    for ref_key in ("lead0", "at_min"):
        d_min = np.array([
            c["lead_profile_abs_Avgf_G"]["0"] if ref_key == "lead0" else c["at_min_abs_Avgf_G"]
            for c in wso_c_lead
        ], dtype=float)
        rows = {}
        for tau in ("1", "2", "3", "4", "5"):
            d_tau = np.array([c["lead_profile_abs_Avgf_G"][tau] for c in wso_c_lead], dtype=float)
            rem = d_min - d_tau
            r_dmin, p_dmin = stats.pearsonr(d_min, rem)
            r_dtau, p_dtau = stats.pearsonr(d_tau, rem)
            sl_d, ic_d, r_xy, p_xy, _ = stats.linregress(d_tau, d_min)
            rows[tau] = {
                "n_cycles": len(wso_c_lead),
                "mean_rem_G": round(float(rem.mean()), 4),
                "sd_rem_ddof0_G": round(float(rem.std(ddof=0)), 4),
                "sd_rem_ddof1_G": round(float(rem.std(ddof=1)), 4),
                "var_d_min_ddof1": round(float(np.var(d_min, ddof=1)), 4),
                "var_d_tau_ddof1": round(float(np.var(d_tau, ddof=1)), 4),
                "var_rem_ddof1": round(float(np.var(rem, ddof=1)), 4),
                "cov_d_min_rem_ddof1": round(float(np.cov(d_min, rem, ddof=1)[0, 1]), 4),
                "r_d_min_rem": round(float(r_dmin), 4),
                "p_d_min_rem": round(float(p_dmin), 4),
                "cov_d_tau_rem_ddof1": round(float(np.cov(d_tau, rem, ddof=1)[0, 1]), 4),
                "r_d_tau_rem": round(float(r_dtau), 4),
                "p_d_tau_rem": round(float(p_dtau), 4),
                "r_d_tau_d_min": round(float(r_xy), 4),
                "p_d_tau_d_min": round(float(p_xy), 4),
                "ols_slope_d_min_on_d_tau": round(float(sl_d), 4),
                "ols_intercept_d_min_on_d_tau": round(float(ic_d), 4),
            }
        buildup_audit[ref_key] = rows

    # Check SILSO lag-1 autocorrelation & Cycle 25 persistence error
    c25_pers_err = float(peaks_all[24] - peaks_all[23])

    return {
        "silso_v2_climatology_and_persistence": {
            "n_cycles": 25,
            "mean_peak_ssn": round(clim_mean, 4),
            "sd_peak_ssn_ddof1": round(clim_sd, 4),
            "lag1_autocorr_r": round(float(rho1_all), 6),
            "lag1_autocorr_p": round(float(p_rho1_all), 6),
            "persistence_rmse_c2_to_c25": round(pers_rmse_all, 4),
            "climatology_rmse_c2_to_c25": round(clim_rmse_all, 4),
            "climatology_loocv_rmse_c1_to_c25": round(clim_loocv_rmse_c1_25, 4),
            "climatology_loocv_rmse_c2_to_c25": round(clim_loocv_rmse_c2_25, 4),
            "persistence_rmse_c21_to_c25_using_c20": round(pers_rmse_21_25, 4),
            "persistence_rmse_c22_to_c25": round(pers_rmse_22_25, 4),
            "climatology_rmse_c21_to_c25": round(clim_rmse_21_25, 4),
            "climatology_loocv_rmse_c21_to_c25": round(clim_loocv_rmse_21_25, 4),
            "climatology_loocv_c21_25_rmse_on_c22_to_c25": round(clim_loocv_21_25_on_22_25, 4),
            "climatology_loocv_rmse_c22_to_c25_only": round(clim_loocv_rmse_22_25_only, 4),
            "climatology_causal_c25_pred_c21_to_c24": round(clim_causal_c25_pred, 4),
            "climatology_causal_c25_err_c21_to_c24": round(clim_causal_c25_err, 4),
            "climatology_insample_note": "climatology_rmse_c2_to_c25 and climatology_rmse_c21_to_c25 include the target cycle in the mean (in-sample); use *_loocv_* for fair comparison with LOOCV precursors.",
            "cycle20_peak_ssn": 156.6,
            "cycle24_peak_ssn": 116.4,
            "cycle25_peak_ssn": 160.9,
            "cycle25_peak_sd": 22.5,
            "cycle25_persistence_err": round(c25_pers_err, 1),
        },
        "wso_precursor_audit_c21_to_c25": wso_eval,
        "wso_lead_time_buildup_abs_Avgf_G": lead_means,
        "wso_lead_time_fraction_of_min_field": frac_at_tau,
        "wso_remaining_buildup_audit_c22_to_c25": {
            "cycles": [c["cycle"] for c in wso_c_lead],
            "sample_size_note": "Only N=4 cycles (Cycles 22-25, df=2) have WSO coverage at tau=1..5 yr; power is far too low to distinguish Cov(D_min, rem)=0 (Model A / EIV) from Cov(D_tau, rem)=0 (Model B / independent forward build-up) or to calibrate a forecasting horizon.",
            "by_reference": buildup_audit,
        },
        "wso_c25_to_c26_latest": sw["wso"]["cycle_25_to_26_status"]["latest_valid_record"],
        "wso_c25_to_c26_post_rev_peak": sw["wso"]["cycle_25_to_26_status"]["post_reversal_peak_Avgf"],
        "petrovay2020_table1_audit": pt1_audit,
        "karak2026_table2_audit": {
            "n_total_rows": k2["n_rows"],
            "n_numeric": k2["n_numeric"],
            "n_non_numeric": k2["n_non_numeric"],
            "n_scaled_le2015": sum(1 for e in entries if e["value"] is not None and e["scale_v1_to_v2_le2015"]),
            "duplicate_keys": k2["duplicate_keys"],
            "raw_mean": round(float(arr_raw.mean()), 4),
            "raw_std_ddof0": round(float(arr_raw.std(ddof=0)), 4),
            "raw_std_ddof1": round(float(arr_raw.std(ddof=1)), 4),
            "scaled_mean": round(float(arr_sc.mean()), 4),
            "scaled_std_ddof0": round(float(arr_sc.std(ddof=0)), 4),
            "scaled_std_ddof1": round(float(arr_sc.std(ddof=1)), 4),
            "scaled_rmse_vs_160p9": round(float(np.sqrt(np.mean((arr_sc - c25_obs) ** 2))), 4),
            "dedup_exact_n": len(num_dedup_scaled),
            "dedup_exact_scaled_mean": round(float(arr_dd.mean()), 4),
            "dedup_exact_scaled_std_ddof1": round(float(arr_dd.std(ddof=1)), 4),
            "n_underpredicted_raw": int(np.sum(arr_raw < c25_obs)),
            "n_underpredicted_scaled": int(np.sum(arr_sc < c25_obs)),
            "coverage_1sigma_pred_only": {
                "hits": int(sum(cov_1sig_pred_only)),
                "total": len(cov_1sig_pred_only),
                "fraction": round(sum(cov_1sig_pred_only) / len(cov_1sig_pred_only), 4),
            },
            "coverage_2sigma_pred_only": {
                "hits": int(sum(cov_2sig_pred_only)),
                "total": len(cov_2sig_pred_only),
                "fraction": round(sum(cov_2sig_pred_only) / len(cov_2sig_pred_only), 4),
            },
            "coverage_1sigma_quad_with_obs_sd": {
                "hits": int(sum(cov_1sig_quad)),
                "total": len(cov_1sig_quad),
                "fraction": round(sum(cov_1sig_quad) / len(cov_1sig_quad), 4),
            },
            "by_method_class_scaled": class_stats,
        },
        "karak2026_claimed_vs_recomputed": {
            "claimed_mean_text": 132.20,
            "claimed_mean_fig4": 132.35,
            "claimed_sigma_fig4": 34.87,
            "claimed_sigma_sec12": 39.0,
            "recomputed_scaled_mean": round(float(arr_sc.mean()), 4),
            "recomputed_scaled_sigma_ddof1": round(float(arr_sc.std(ddof=1)), 4),
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--generate", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    if not (args.generate or args.verify):
        ap.error("Specify --generate or --verify")
    res = compute_audit()
    if args.generate:
        OUT.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
        print(f"OBS_AUDIT_GENERATED n_cycles={res['silso_v2_climatology_and_persistence']['n_cycles']} k2_rows={res['karak2026_table2_audit']['n_total_rows']}")
    if args.verify:
        ref = json.loads(OUT.read_text(encoding="utf-8"))
        assert res == ref, "Observation audit differs from data/observation_audit.json"
        print(f"OBS_AUDIT_VERIFIED scaled_mean={res['karak2026_table2_audit']['scaled_mean']} c25_obs=160.9")


if __name__ == "__main__":
    main()
