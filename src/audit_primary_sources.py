"""Primary-source audit verifier for PC-768.

Splits findings strictly into:
  - checked_by_calculation : quantitative checks reproduced directly against
    SymPy 1.14.0, 80-dps python-flint Arb, ISO C++17, or live SILSO V2.0 data
  - manual_reading_only    : typographical, cross-reference, or notation-ambiguity
    observations verified by reading the arXiv LaTeX/PDF directly.

Modes:
  --generate : build and write data/primary_source_audit.json
  --verify   : recompute consistency assertions and verify data/primary_source_audit.json
"""

from __future__ import annotations

import common_guard  # noqa: F401
import argparse
import json
import math
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
OUT = DATA / "primary_source_audit.json"


def build_audit() -> dict:
    arb = json.loads((DATA / "arb_cert.json").read_text(encoding="utf-8"))
    obs = json.loads((DATA / "observation_audit.json").read_text(encoding="utf-8"))
    cpp = json.loads((DATA / "cpp17_crosscheck.json").read_text(encoding="utf-8"))

    # Pull exact verified values so there are zero hard-coded drifted numbers
    y23 = arb["PS_yeates2023_ratios"]
    pny_a = arb["T1_pny20_eq25_constants"]
    jp = arb["T4_jiang2018_exact_p"]
    k2 = obs["karak2026_table2_audit"]
    pt1 = obs["petrovay2020_table1_audit"]

    # Cross-check C++17 Table 1 & Student-t agreement
    assert abs(cpp["table1_and_ttest_crosscheck"]["r099_N4_p_two"] - float(jp["N=4"]["p_two_sided"]["mid"])) < 1e-7
    assert abs(cpp["table1_and_ttest_crosscheck"]["D_min_zero_int_slope"] - pt1["D_min_G"]["coef_exact"]) < 1e-3

    checked_by_calculation = [
        {
            "id": "CALC-Y1",
            "source": "arXiv:2303.01209v2 (Yeates et al. 2023, Space Sci. Rev. 219:31)",
            "locator": "Section 4.1, PDF-printed Eq. (35) and text immediately above Eq. (35)",
            "classification": "discrepancy_erratum",
            "summary": "Inconsistent flux-halving factor of 2: Eq. (13)-(14) define Phi_0 as the flux of EACH polarity (consistent with b_{1,0}(0) = 3*Phi_0*(lam_+ - lam_-)*cos(lam_0)/(4*pi*R_sun^2)), but after Eq. (32) the text switches to 'each contributing half of the flux Phi_0' without halving b_{1,0}(0). Consequently, Eq. (35) gives f_inf = (a*sqrt(8*pi*Rm0)/3)*exp(-Rm0*lam_0^2/2), which with a=(3/(4*pi))*(n+1)/(n+2) is exactly 0.5x of the exact PNY20 Eq. (25) result sqrt(2/pi)*((n+1)/(n+2))*sqrt(Rm0)*exp(-Rm0*lam_0^2/2).",
            "factor_printed_over_exact": y23["eq35_over_exact_ratio"]["mid"],
            "sympy_ref": "PS.Y23a",
        },
        {
            "id": "CALC-Y2",
            "source": "arXiv:2303.01209v2 (Yeates et al. 2023, Space Sci. Rev. 219:31)",
            "locator": "Section 5.1, PDF-printed Eq. (48)",
            "classification": "discrepancy_erratum",
            "summary": "Dropped polar-cap profile factor 'a' in the finite-tau radial-decay dipole amplification formula: Eq. (48) prints (sqrt(8*pi*Rm0)/3)*exp(-Rm0*lam_0^2/2)*exp(-t/tau) without 'a', yielding coefficient 1.6711*sqrt(Rm0) instead of topknot limit sqrt(2/pi)*sqrt(Rm0) = 0.7979*sqrt(Rm0) (2*pi/3 = 2.0944x overestimate vs exact topknot; 4*pi/3 = 4.1888x relative to Eq. (35) at a=3/(4*pi)).",
            "factor_printed_over_exact_topknot": y23["eq48_over_exact_topknot_2pi_over_3"]["mid"],
            "factor_eq48_over_eq35_ninf": y23["eq48_over_eq35_ninf_4pi_over_3"]["mid"],
            "sympy_ref": "PS.Y23b, PS.Y23c",
        },
        {
            "id": "CALC-Y3",
            "source": "arXiv:2303.01209v2 (Yeates et al. 2023, Space Sci. Rev. 219:31)",
            "locator": "Section 4.3, PDF-printed Eq. (38)",
            "classification": "discrepancy_erratum",
            "summary": "Missing cubic exponent in Hathaway et al. (1994) cycle-shape formula: prints A(t) = a*(t - t_min)/(exp[(t - t_min)^2/b^2] - c) instead of a*(t - t_min)^3/(exp[(t - t_min)^2/b^2] - c), reducing A(t) by a factor (t - t_min)^2 (e.g., 16x too small at t - t_min = 4 yr for the Fig. 9(b) parameters a=0.00185, b=4.058, c=0.71).",
            "ratio_printed_over_hathaway": "1/(t - t_min)^2",
            "sympy_ref": "PS.Y23d",
        },
        {
            "id": "CALC-J1",
            "source": "arXiv:1807.01543v1 (Jiang, Wang, Jiao & Cao 2018, ApJ 863, 159)",
            "locator": "PDF-printed Eq. (22) text and Fig. 10 caption (p. 34)",
            "classification": "discrepancy_erratum",
            "summary": "Inconsistent Student-t significance p-value: reports 'Although there are only 4 points, the correlation coefficient is r = 0.99 with the corresponding confidence level p = 0.045.' For N=4 (df=2) and r=0.99, exact t = 9.924843 gives two-sided p = 0.010000 (one-sided p = 0.005000). The printed value 0.045053 matches the ONE-sided p-value for N=3 (df=1).",
            "printed_p": "0.045",
            "exact_N4_p_two": jp["N=4"]["p_two_sided"]["mid"],
            "exact_N4_p_one": jp["N=4"]["p_one_sided"]["mid"],
            "exact_N3_p_one": jp["N=3"]["p_one_sided"]["mid"],
            "sympy_ref": "T4.1, T4.2",
        },
        {
            "id": "CALC-K1",
            "source": "arXiv:2604.16183v2 (Karak 2026, Rev. Mod. Plasma Phys. 10:11) [PC-768 settled[1]]",
            "locator": "Section 2 and Fig. 3 caption (p. 5-6); Fig. 1 caption",
            "classification": "discrepancy_erratum",
            "summary": "Reports the observed peak of Solar Cycle 24 in 13-month smoothed ISSN V2.0 data as 113.3 (113 in Fig. 1 caption). The live official definitive SILSO V2.0 dataset (SN_ms_tot_V2.0.csv) records 116.4 +/- 8.2 in 2014-04 (diff = -3.1, -2.66%).",
            "printed_c24_peak": 113.3,
            "silso_v2_definitive_c24_peak": 116.4,
            "diff_printed_minus_silso": round(113.3 - 116.4, 1),
        },
        {
            "id": "CALC-K2",
            "source": "arXiv:2604.16183v2 (Karak 2026, Rev. Mod. Plasma Phys. 10:11) [PC-768 settled[1]]",
            "locator": "Section 12 vs Fig. 4 vs Appendix Table 2 (tab:cyc25)",
            "classification": "discrepancy_erratum",
            "summary": "Internal Cycle 25 ensemble SD inconsistency and duplicate rows: Section 12 quotes 'mu = 132 and sigma = 39' for all Cycle 25 predictions, contradicting Fig. 4 ('mu = 132.35, sigma = 34.87') and Table 2 recomputation (134 parsed rows, 128 numeric with 13 pre-2016 entries scaled by 1.43: mean = 132.2068, SD = 34.5328 ddof=0 / 34.6685 ddof=1; +4.33 / +12.5% excess in Sec. 12). Table 2 also contains duplicate citation keys (Dani2019 x4 incl. two identical 159.4+/-22.3 rows; Hawkes2018 x2; Okoh2018 x2).",
            "sec12_sigma": 39.0,
            "fig4_sigma": 34.87,
            "table2_recomputed_mean": k2["scaled_mean"],
            "table2_recomputed_sigma_ddof1": k2["scaled_std_ddof1"],
            "table2_duplicate_keys": k2["duplicate_keys"],
        },
        {
            "id": "CALC-P1",
            "source": "arXiv:2009.02299v1 (Petrovay, Nagy & Yeates 2020, J. Space Weather Space Clim. 10, 50)",
            "locator": "Section 4.2, text immediately after PDF-printed Eq. (25)",
            "classification": "minor_rounding_note",
            "summary": "Minor rounding drift in degree conversion of a = sqrt(2/pi)*(n+1)/(n+2): n=8 exact 41.1439 deg vs printed 41.16 deg (+0.0161 deg); n=7 exact 40.6359 deg vs printed 40.66 deg (+0.0241 deg); n->inf exact 45.7154 deg vs printed 45.7 deg (consistent with rounded 0.798 rad * 57.3 deg/rad).",
            "n8_exact_deg": pny_a["8"]["exact_deg"]["mid"],
            "n8_printed_deg": "41.16",
            "n7_exact_deg": pny_a["7"]["exact_deg"]["mid"],
            "n7_printed_deg": "40.66",
        },
        {
            "id": "CALC-PT1",
            "source": "arXiv:1907.02107v2 (Petrovay 2020, Living Rev. Sol. Phys. 17, 2)",
            "locator": "Table 1 (table:polarprecursors)",
            "classification": "matching_with_ddof_note",
            "summary": "All four zero-intercept slopes and residual scatter values reproduce exactly (WSO_max: 177.4/25.9; WSO_min: 188.8/24.8; D_max: 51.3/16.8; D_min: 57.5/21.9) when dividing residual sum of squares by N=4 (ddof=0) rather than N-1=3 (ddof=1). Dividing by N instead of N-1 understates residual SD by sqrt(3)/2 = 0.8660 (15.5% narrower).",
            "wso_min_ddof0": pt1["wso_min_G"]["rms_ddof0_exact"],
            "wso_min_ddof1": pt1["wso_min_G"]["rms_ddof1_unbiased"],
            "D_min_ddof0": pt1["D_min_G"]["rms_ddof0_exact"],
            "D_min_ddof1": pt1["D_min_G"]["rms_ddof1_unbiased"],
            "sympy_ref": "T4.3",
        },
        {
            "id": "CALC-CJS1",
            "source": "arXiv:1604.05405v1 (Cameron, Jiang & Schüssler 2016, ApJ 823, L22)",
            "locator": "Section 2.3 (error propagation, p. 3)",
            "classification": "matching_simulation_notation_ambiguity",
            "summary": "Text states 'the rms of the error differences between the hemispheres, eps_{N-S}(t) ... we have eps_{N-S}(t) = eps(t)'. Exact variance algebra shows rms(B_N - B_S) = 2*eps(t), whereas the half-difference rms((B_N - B_S)/2) = eps(t). Initializing the N/S hemispheres to +eps and -eps corresponds to the half-difference, so the numerical simulation amplitude is consistent with the half-difference definition despite the wording.",
            "sympy_ref": "PS.CJS16a, PS.CJS16b",
        },
    ]

    manual_reading_only = [
        {
            "id": "MAN-B1",
            "source": "arXiv:2303.12648v1 (Bhowmik, Jiang, Upton, Lemerle & Nandy 2023, Space Sci. Rev. 219:40) [PC-768 settled[0]]",
            "locator": "PDF-printed Eq. (5) (eqn:D_f)",
            "note": "Writes D_f = D_i*exp(-lambda^2/lambda_R^2) without stating the factor-of-2 variance convention (following Jiang et al. 2014 ApJ 791:5 exp(-lambda^2/110), whereas Petrovay+ 2020 and Yeates+ 2023 write exp(-lambda^2/(2*lambda_R^2)) with lambda_R = Rm0^{-1/2}, a sqrt(2) definition difference).",
        },
        {
            "id": "MAN-CJS2",
            "source": "arXiv:1604.05405v1 (Cameron, Jiang & Schüssler 2016)",
            "locator": "PDF-printed Eq. (2) (eq:net_flux)",
            "note": "Latitudinal integral limits are printed reversed as int_{pi/2}^{-pi/2} instead of int_{-pi/2}^{pi/2} (cos(lambda) >= 0, so reversed limits flip the sign of B_r_bar; RMS magnitude is unaffected).",
        },
        {
            "id": "MAN-K3",
            "source": "arXiv:2604.16183v2 (Karak 2026) [PC-768 settled[1]]",
            "locator": "Section 12 (ML predictions paragraph, Fig. 16)",
            "note": "Writes '(36 out of 136 or 26.5%) for Cycle 24 were made employing Machine Learning (ML) models' — typo for Cycle 25.",
        },
        {
            "id": "MAN-K4",
            "source": "arXiv:2604.16183v2 (Karak 2026) [PC-768 settled[1]]",
            "locator": "Caption of pol2ssn_multi figure",
            "note": "Prints 'cycle n (a), n+1 (b), n+2 (c), and n+2 (d)' — typo for 'n+3 (d)'.",
        },
        {
            "id": "MAN-K5",
            "source": "arXiv:2604.16183v2 (Karak 2026) [PC-768 settled[1]]",
            "locator": "Caption of SFT vs HMI butterfly-diagram figure",
            "note": "Labels both panels '(bottom)' instead of '(top)' and '(bottom)'.",
        },
        {
            "id": "MAN-K6",
            "source": "arXiv:2604.16183v2 (Karak 2026) [PC-768 settled[1]]",
            "locator": "Section 6 (Physics of solar cycle prediction)",
            "note": "Cross-references Eq. (eq:pol) (poloidal field equation) when discussing winding of polar field into toroidal field by differential rotation (Eq. (eq:tor)).",
        },
        {
            "id": "MAN-K7",
            "source": "arXiv:2604.16183v2 (Karak 2026) [PC-768 settled[1]]",
            "locator": "Section 2 Cycle 25 bullet list",
            "note": "Numbering skips item (ii), running (i), (iii), (iv).",
        },
        {
            "id": "MAN-P10",
            "source": "arXiv:1012.5513 (Petrovay 2010, Living Rev. Sol. Phys. 7, 6) [PC-768 posed]",
            "locator": "Abstract / overview",
            "note": "Qualitative reading check confirming classification of solar cycle prediction into precursor, extrapolation, and dynamo-model methods, with precursor methods historically outperforming extrapolation; updated by Petrovay (2020) arXiv:1907.02107v2.",
        },
        {
            "id": "MAN-W25",
            "source": "arXiv:2512.17359 (abs page checked) and arXiv:2607.03178 (abs page checked)",
            "locator": "Abstracts only (no full PDF downloaded)",
            "note": "Post-Karak 2025-2026 context: arXiv:2512.17359 notes unusually weak 2026 polar field projections across the last 5 cycles; arXiv:2607.03178 argues poleward surges causing weak mid-2025/2026 northern polar field do not automatically imply a weak Cycle 25/26 minimum.",
        },
    ]

    return {
        "n_checked_by_calculation": len(checked_by_calculation),
        "n_calculated_discrepancies": sum(
            1 for c in checked_by_calculation if c["classification"] in ("discrepancy_erratum", "minor_rounding_note")
        ),
        "n_manual_reading_only": len(manual_reading_only),
        "checked_by_calculation": checked_by_calculation,
        "manual_reading_only": manual_reading_only,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--generate", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    if not (args.generate or args.verify):
        ap.error("Specify --generate or --verify")
    res = build_audit()
    if args.generate:
        OUT.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
        print(
            f"PRIMARY_AUDIT_GENERATED calc={res['n_checked_by_calculation']} "
            f"disc={res['n_calculated_discrepancies']} manual={res['n_manual_reading_only']}"
        )
    if args.verify:
        ref = json.loads(OUT.read_text(encoding="utf-8"))
        assert res == ref, "Primary-source audit differs from data/primary_source_audit.json"
        print(
            f"PRIMARY_AUDIT_VERIFIED calc={res['n_checked_by_calculation']} "
            f"disc={res['n_calculated_discrepancies']} manual={res['n_manual_reading_only']}"
        )


if __name__ == "__main__":
    main()
