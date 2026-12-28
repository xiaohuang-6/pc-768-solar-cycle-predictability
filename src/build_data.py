"""One-time offline extractor producing compact derived JSON summaries.

Reads downloaded primary observatory data (SILSO V2.0 and WSO polar field)
and Karak (2026) arXiv:2604.16183v2 Table 2 from ``../sources/`` (never copied
into the public repository) and writes compact machine-readable tables under
``data/``.
"""

from __future__ import annotations

import common_guard  # noqa: F401
import json
import math
import pathlib
import re
from collections import Counter

ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC = ROOT.parent / "sources"
DATA = ROOT / "data"


def parse_silso_ms() -> list[dict]:
    path = SRC / "SN_ms_tot_V2.0.csv"
    rows = []
    for line in path.read_text(encoding="utf-8").splitlines():
        parts = [p.strip() for p in line.split(";")]
        if len(parts) < 7:
            continue
        val = float(parts[3])
        if val < 0.0:
            continue
        rows.append(
            {
                "year": int(parts[0]),
                "month": int(parts[1]),
                "dec_year": float(parts[2]),
                "ssn": val,
                "sd": float(parts[4]),
                "n_obs": int(parts[5]),
                "definitive": int(parts[6]),
            }
        )
    assert len(rows) > 3300, f"Unexpected SILSO row count: {len(rows)}"
    return rows


def extract_cycles(rows: list[dict]) -> list[dict]:
    # Approximate official SILSO minimum windows enclosing each cycle start
    # (1-25) and peak search windows between consecutive minima.
    min_windows = [
        (1754.0, 1756.5),  # min before C1
        (1765.0, 1767.5),  # C2
        (1774.5, 1776.8),  # C3
        (1783.5, 1786.0),  # C4
        (1796.5, 1799.5),  # C5
        (1809.0, 1812.0),  # C6
        (1822.0, 1824.5),  # C7
        (1832.5, 1835.0),  # C8
        (1842.0, 1844.8),  # C9
        (1854.5, 1857.2),  # C10
        (1866.0, 1868.5),  # C11
        (1877.5, 1880.2),  # C12
        (1888.5, 1891.5),  # C13
        (1900.5, 1903.0),  # C14
        (1912.0, 1914.8),  # C15
        (1922.5, 1924.8),  # C16
        (1932.5, 1934.8),  # C17
        (1943.0, 1945.2),  # C18
        (1953.0, 1955.5),  # C19
        (1963.5, 1966.0),  # C20
        (1975.0, 1977.5),  # C21
        (1985.5, 1988.0),  # C22
        (1995.0, 1998.0),  # C23
        (2007.5, 2010.0),  # C24
        (2018.5, 2021.0),  # C25
    ]
    mins = []
    for t0, t1 in min_windows:
        sub = [r for r in rows if t0 <= r["dec_year"] <= t1]
        assert sub, f"Empty min window {t0}-{t1}"
        # Earliest month on exact ties matches SILSO convention
        mn = min(sub, key=lambda r: (r["ssn"], r["dec_year"]))
        mins.append(mn)

    cycles = []
    for idx in range(25):
        cnum = idx + 1
        mn = mins[idx]
        t_end = mins[idx + 1]["dec_year"] if idx + 1 < 25 else 2027.0
        sub = [r for r in rows if mn["dec_year"] <= r["dec_year"] <= t_end]
        mx = max(sub, key=lambda r: (r["ssn"], -r["dec_year"]))
        rise_yr = round(mx["dec_year"] - mn["dec_year"], 4)
        length_yr = (
            round(mins[idx + 1]["dec_year"] - mn["dec_year"], 4)
            if idx + 1 < 25
            else None
        )
        cycles.append(
            {
                "cycle": cnum,
                "min_date": f"{mn['year']:04d}-{mn['month']:02d}",
                "min_dec_year": mn["dec_year"],
                "min_ssn": mn["ssn"],
                "max_date": f"{mx['year']:04d}-{mx['month']:02d}",
                "max_dec_year": mx["dec_year"],
                "max_ssn": mx["ssn"],
                "max_sd": mx["sd"],
                "max_definitive": mx["definitive"],
                "rise_years": rise_yr,
                "length_years": length_yr,
            }
        )
    return cycles


def parse_wso_polar() -> tuple[str, list[dict]]:
    txt = (SRC / "WSO_Polar.html").read_text(encoding="utf-8", errors="replace")
    m_pre = re.search(r"<pre[^>]*>(.*?)</pre>", txt, flags=re.S | re.I)
    assert m_pre is not None
    pre = m_pre.group(1)
    updated = ""
    recs = []
    for line in pre.splitlines():
        if "Last updated" in line:
            updated = line.strip()
            continue
        m = re.match(
            r"^\s*(\d{4}):(\d{2}):(\d{2})_\S+\s+"
            r"([-\d]+)N\s+([-\d]+)S\s+([-\d]+)Avg\s+"
            r"20nhz filt:\s+([-\d]+)Nf\s+([-\d]+)Sf\s+([-\d]+)Avgf",
            line,
        )
        if m:
            y, mo, d = int(m.group(1)), int(m.group(2)), int(m.group(3))
            dec_y = round(y + (mo - 1) / 12.0 + (d - 1) / 365.25, 5)
            recs.append(
                {
                    "date": f"{y:04d}-{mo:02d}-{d:02d}",
                    "dec_year": dec_y,
                    "N_raw_G": round(int(m.group(4)) / 100.0, 2),
                    "S_raw_G": round(int(m.group(5)) / 100.0, 2),
                    "Avg_raw_G": round(int(m.group(6)) / 100.0, 2),
                    "Nf_G": round(int(m.group(7)) / 100.0, 2),
                    "Sf_G": round(int(m.group(8)) / 100.0, 2),
                    "Avgf_G": round(int(m.group(9)) / 100.0, 2),
                }
            )
    assert len(recs) > 1700, f"Unexpected WSO record count: {len(recs)}"
    return updated, recs


def find_zero_crossings(recs: list[dict], field: str, t0: float, t1: float) -> list[dict]:
    sub = [r for r in recs if t0 <= r["dec_year"] <= t1]
    cross = []
    for a, b in zip(sub, sub[1:]):
        va, vb = a[field], b[field]
        if va == 0.0:
            cross.append({"date": a["date"], "dec_year": a["dec_year"], "from": va, "to": vb})
        elif va * vb < 0.0:
            frac = abs(va) / (abs(va) + abs(vb))
            t_c = round(a["dec_year"] + frac * (b["dec_year"] - a["dec_year"]), 4)
            cross.append({"date": b["date"], "dec_year": t_c, "from": va, "to": vb})
    return cross


def build_wso_summary(cycles: list[dict], updated: str, recs: list[dict]) -> dict:
    # WSO covers minima preceding Cycles 21, 22, 23, 24, 25 plus Cycle 25->26 reversal/buildup.
    min_windows = [
        (21, 1976.0, 1978.5, 1976.25),
        (22, 1984.5, 1988.0, 1986.71),
        (23, 1994.0, 1998.0, 1996.37),
        (24, 2006.0, 2010.5, 2008.96),
        (25, 2016.5, 2021.0, 2019.96),
    ]
    per_cycle = []
    for cnum, t0, t1, tmin_silso in min_windows:
        sub = [r for r in recs if t0 <= r["dec_year"] <= t1]
        pk = max(sub, key=lambda r: abs(r["Avgf_G"]))
        pk_raw = max(sub, key=lambda r: abs(r["Avg_raw_G"]))
        # Closest record to SILSO minimum
        at_min = min(recs, key=lambda r: abs(r["dec_year"] - tmin_silso))
        # +/- 0.5 yr mean around SILSO minimum
        win_min = [r for r in recs if abs(r["dec_year"] - tmin_silso) <= 0.5]
        avg_abs_pm05 = sum(abs(r["Avgf_G"]) for r in win_min) / len(win_min)
        avg_raw_pm05 = sum(abs(r["Avg_raw_G"]) for r in win_min) / len(win_min)
        # Reversal window of preceding cycle (except C20 before May 1976)
        rev_info = {}
        if cnum >= 22:
            c_prev_max = cycles[cnum - 2]["max_dec_year"]
            rn = find_zero_crossings(recs, "Nf_G", c_prev_max - 2.0, c_prev_max + 4.0)
            rs = find_zero_crossings(recs, "Sf_G", c_prev_max - 2.0, c_prev_max + 4.0)
            ra = find_zero_crossings(recs, "Avgf_G", c_prev_max - 2.0, c_prev_max + 4.0)
            rev_info = {
                "N_reversals": rn,
                "S_reversals": rs,
                "Avg_reversals": ra,
            }
        # Annual mean |Avgf| at lead times tau = 1,2,3,4,5 years before tmin_silso
        lead_profile = {}
        for tau in [0, 1, 2, 3, 4, 5]:
            ws = [r for r in recs if abs(r["dec_year"] - (tmin_silso - tau)) <= 0.25]
            if ws:
                lead_profile[str(tau)] = round(
                    sum(abs(r["Avgf_G"]) for r in ws) / len(ws), 4
                )
        per_cycle.append(
            {
                "cycle": cnum,
                "silso_min_dec_year": tmin_silso,
                "peak_abs_Avgf_G": round(abs(pk["Avgf_G"]), 2),
                "peak_signed_Avgf_G": pk["Avgf_G"],
                "peak_Avgf_date": pk["date"],
                "peak_abs_Avg_raw_G": round(abs(pk_raw["Avg_raw_G"]), 2),
                "peak_Avg_raw_date": pk_raw["date"],
                "at_min_date": at_min["date"],
                "at_min_abs_Avgf_G": round(abs(at_min["Avgf_G"]), 2),
                "at_min_signed_Avgf_G": at_min["Avgf_G"],
                "at_min_abs_Avg_raw_G": round(abs(at_min["Avg_raw_G"]), 2),
                "pm05yr_mean_abs_Avgf_G": round(avg_abs_pm05, 4),
                "pm05yr_mean_abs_Avg_raw_G": round(avg_raw_pm05, 4),
                "pm05yr_count": len(win_min),
                "lead_profile_abs_Avgf_G": lead_profile,
                "reversals": rev_info,
            }
        )

    # Cycle 25->26 status (post-2022 through latest valid WSO record)
    c25_rev_N = find_zero_crossings(recs, "Nf_G", 2022.0, 2026.5)
    c25_rev_S = find_zero_crossings(recs, "Sf_G", 2022.0, 2026.5)
    c25_rev_Avg = find_zero_crossings(recs, "Avgf_G", 2022.0, 2026.5)
    sub25 = [r for r in recs if r["dec_year"] >= 2023.5]
    pk25 = max(sub25, key=lambda r: abs(r["Avgf_G"]))
    latest = recs[-1]
    # Quarterly averages 2023 Q1 - 2026 Q1 (compact snapshot)
    q_snaps = []
    for y in [2023, 2024, 2025, 2026]:
        for q in range(4):
            t0 = y + q * 0.25
            t1 = t0 + 0.25
            qs = [r for r in recs if t0 <= r["dec_year"] < t1]
            if qs:
                q_snaps.append(
                    {
                        "quarter": f"{y}-Q{q+1}",
                        "n": len(qs),
                        "Nf_mean_G": round(sum(r["Nf_G"] for r in qs) / len(qs), 3),
                        "Sf_mean_G": round(sum(r["Sf_G"] for r in qs) / len(qs), 3),
                        "Avgf_mean_G": round(sum(r["Avgf_G"] for r in qs) / len(qs), 3),
                    }
                )
    return {
        "source_url": "http://wso.stanford.edu/Polar.html",
        "last_updated_header": updated,
        "n_valid_records": len(recs),
        "first_date": recs[0]["date"],
        "last_valid_date": latest["date"],
        "cycles_21_to_25": per_cycle,
        "cycle_25_to_26_status": {
            "N_reversals": c25_rev_N,
            "S_reversals": c25_rev_S,
            "Avg_reversals": c25_rev_Avg,
            "post_reversal_peak_Avgf": pk25,
            "latest_valid_record": latest,
            "quarterly_means_2023_2026": q_snaps,
        },
    }


def classify_method(meth: str) -> str:
    m = meth.lower()
    if any(k in m for k in ["neural", "machine learning", "deep learning", "lstm", "neuro-fuzzy"]) or re.search(r"\bml\b", m):
        return "ml"
    if any(k in m for k in ["sft", "flux transport", "dynamo", "algebraic quantification", "dipole moment"]):
        return "physics_sft_dynamo"
    if any(k in m for k in ["polar", "faculae"]):
        return "polar_precursor"
    if any(k in m for k in ["geomagnetic", "aa-index", "ap-index", "interplanetary", "helicity", "extended solar cycle", "supergranular", "spotless"]):
        return "other_precursor"
    return "statistical_extrapolation"


def parse_karak_table2() -> dict:
    txt = (SRC / "2604.16183/paper.tex").read_text(encoding="utf-8", errors="replace")
    m = re.search(r"\\begin\{longtable\}.*?\\end\{longtable\}", txt, flags=re.S)
    assert m is not None
    lt = m.group(0)
    entries = []
    for raw in lt.split(r"\\"):
        s = " ".join(
            l.strip() for l in raw.splitlines() if not l.strip().startswith("%")
        ).strip()
        if "&" not in s or "bf{Publications}" in s:
            continue
        parts = [p.strip() for p in s.split("&")]
        if len(parts) < 3 or "cite" not in parts[0]:
            continue
        cite_m = re.search(r"\\cite[tp]?\{([^}]+)\}", parts[0])
        key = cite_m.group(1).strip() if cite_m else parts[0]
        pred_raw = parts[1].replace("$", "").strip()
        meth_raw = re.sub(r"\s+", " ", parts[2]).strip()
        if meth_raw.endswith("\\"):
            meth_raw = meth_raw[:-1].strip()
        if "Dynamo model" in meth_raw and "neural network" in meth_raw.lower():
            pass
        val = None
        err_lo = None
        err_hi = None
        vm = re.match(r"^(\d+(?:\.\d+)?)\s*(?:\\pm\s*(\d+(?:\.\d+)?))?", pred_raw)
        if vm:
            val = float(vm.group(1))
            if vm.group(2):
                err_lo = err_hi = float(vm.group(2))
            else:
                am = re.search(r"\^\{?\+(\d+(?:\.\d+)?)\}?\s*_\{?-(\d+(?:\.\d+)?)\}?", pred_raw)
                if am:
                    err_hi = float(am.group(1))
                    err_lo = float(am.group(2))
        ym = re.search(r"(19\d{2}|20\d{2}|0[6-9]|1[0-9]|2[0-4])$", key)
        if not ym:
            ym = re.search(r"(20\d{2}|0[6-9]|1[0-9]|2[0-4])", key)
        yr = None
        if ym:
            ys = ym.group(1)
            yr = int(ys) if len(ys) == 4 else 2000 + int(ys)
        # Note: Kleeorin24 row has "&" in "Dynamo model \& neural network"
        if key == "Kleeorin24":
            meth_raw = "Dynamo model & neural network"
            mclass = "hybrid_dynamo_ml"
        else:
            mclass = classify_method(meth_raw)
        entries.append(
            {
                "key": key,
                "year_inferred": yr,
                "value": val,
                "err_lo": err_lo,
                "err_hi": err_hi,
                "pred_raw": pred_raw,
                "method_class": mclass,
                "scale_v1_to_v2_le2015": bool(yr is not None and yr <= 2015),
            }
        )

    counts = Counter(e["key"] for e in entries)
    dup_keys = {k: v for k, v in sorted(counts.items()) if v > 1}
    return {
        "source": "arXiv:2604.16183v2 Table 2 (tab:cyc25)",
        "n_rows": len(entries),
        "n_numeric": sum(e["value"] is not None for e in entries),
        "n_non_numeric": sum(e["value"] is None for e in entries),
        "duplicate_keys": dup_keys,
        "v1_to_v2_factor": 1.43,
        "entries": entries,
    }


def main() -> None:
    DATA.mkdir(parents=True, exist_ok=True)
    silso_rows = parse_silso_ms()
    cycles = extract_cycles(silso_rows)
    updated, wso_recs = parse_wso_polar()
    wso_sum = build_wso_summary(cycles, updated, wso_recs)

    silso_wso = {
        "silso_source_url": "https://www.sidc.be/SILSO/DATA/SN_ms_tot_V2.0.csv",
        "silso_n_valid_months": len(silso_rows),
        "silso_first_month": f"{silso_rows[0]['year']:04d}-{silso_rows[0]['month']:02d}",
        "silso_last_valid_month": f"{silso_rows[-1]['year']:04d}-{silso_rows[-1]['month']:02d}",
        "silso_last_definitive_month": max(
            (r for r in silso_rows if r["definitive"] == 1),
            key=lambda r: r["dec_year"],
        ),
        "cycles_1_to_25": cycles,
        "wso": wso_sum,
        # Verbatim homogenized data points from Petrovay (2020) LRSP Table 1 (arXiv:1907.02107v2)
        "petrovay2020_table1_c21_to_c24": {
            "cycle": [21, 22, 23, 24],
            "ssn_v2": [232.9, 212.5, 180.3, 116.4],
            "wso_max_G": [1.07, 1.31, 1.13, 0.63],
            "wso_min_G": [1.05, 1.28, 1.00, 0.52],
            "D_max_G": [4.19, 4.23, 3.96, 1.95],
            "D_min_G": [4.10, 3.98, 3.01, 1.33],
        },
        # Published Cycle 25 physics-based forecasts (verbatim from cited arXiv sources)
        "published_cycle25_physics_forecasts": [
            {"ref": "Cameron, Jiang & Schüssler (2016) arXiv:1604.05405v1", "type": "SFT (HMI CR2171 -> D_min)", "D_min_pred_G": 2.5, "D_min_2sigma_G": 1.1, "note": "SOLIS CR2171 gave 3.1±1.1 G (2σ); qualitative 'moderate' SSN"},
            {"ref": "Jiang et al. (2018) arXiv:1807.01543v1", "type": "SFT (CR2198 -> SSN)", "ssn_pred": 125.0, "sigma_1": 16.0, "note": "2σ range ±32 (93-155 in abstract; 125±32 in Sec. 6/caption; Table 2 of Karak lists 124±31)"},
            {"ref": "Bhowmik & Nandy (2018) via Karak Table 2", "type": "SFT + dynamo", "ssn_pred": 107.63, "sigma_1": 17.0, "note": "Quoted from Karak 2026 Table 2"},
            {"ref": "Upton & Hathaway (2018) via Karak Table 2", "type": "AFT SFT", "ssn_pred": 107.0, "sigma_1": 17.0, "note": "Quoted from Karak 2026 Table 2"},
            {"ref": "Labonville et al. (2019) via Petrovay Table 2", "type": "2x2D dynamo DA", "ssn_pred": 89.0, "err_lo": 14.0, "err_hi": 29.0, "note": "Karak Table 2 lists 105 (+29/-14)"},
            {"ref": "Petrovay (2020) arXiv:1907.02107v2 Table 1 (WSO min)", "type": "Polar precursor", "ssn_pred": 122.7, "sigma_1": 24.8, "note": "Zero-int coef 188.8 * 0.65 G (2019 max |Avgf|); Table 1 prints <161 from upper bound <0.72 G"},
            {"ref": "Petrovay (2020) arXiv:1907.02107v2 Table 2", "type": "Polar precursor", "ssn_pred": 117.0, "sigma_1": 15.0, "note": "Homogenized polar precursor entry in Table 2"},
            {"ref": "Svalgaard (2020) via Karak Table 2", "type": "Polar field at min", "ssn_pred": 128.0, "sigma_1": 10.0, "note": "Quoted from Karak 2026 Table 2"},
            {"ref": "Guo et al. (2021) via Karak Table 2", "type": "Dynamo + polar field", "ssn_pred": 126.0, "sigma_1": None, "note": "Quoted from Karak 2026 Table 2"},
            {"ref": "Kumar et al. (2022) via Karak Table 2", "type": "Polar field rise rate", "ssn_pred": 137.0, "sigma_1": 23.0, "note": "Quoted from Karak 2026 Table 2"},
            {"ref": "Upton & Hathaway (2023) via Karak Table 2", "type": "AFT + precursor", "ssn_pred": 134.0, "sigma_1": 8.0, "note": "Quoted from Karak 2026 Table 2"},
            {"ref": "Petrovay & Nagy (2024) via Karak Table 2", "type": "Algebraic dipole moment", "ssn_pred": 128.0, "sigma_1": 20.0, "note": "Quoted from Karak 2026 Table 2"},
        ],
    }
    # Format silso_last_definitive_month cleanly
    ld = silso_wso["silso_last_definitive_month"]
    silso_wso["silso_last_definitive_month"] = f"{ld['year']:04d}-{ld['month']:02d}"

    (DATA / "silso_wso_summary.json").write_text(
        json.dumps(silso_wso, indent=2, sort_keys=False) + "\n", encoding="utf-8"
    )
    k2 = parse_karak_table2()
    (DATA / "karak_table2_audit.json").write_text(
        json.dumps(k2, indent=2, sort_keys=False) + "\n", encoding="utf-8"
    )
    print(f"Wrote silso_wso_summary.json: {len(cycles)} cycles, {len(wso_recs)} WSO records")
    print(f"Cycle 25 max: {cycles[24]['max_ssn']} +/- {cycles[24]['max_sd']} at {cycles[24]['max_date']} (def={cycles[24]['max_definitive']})")
    print(f"Cycle 24 max: {cycles[23]['max_ssn']} +/- {cycles[23]['max_sd']} at {cycles[23]['max_date']} (def={cycles[23]['max_definitive']})")
    print(f"Wrote karak_table2_audit.json: {k2['n_rows']} rows, {k2['n_numeric']} numeric, dups={k2['duplicate_keys']}")
    print("C25->26 WSO reversals:", wso_sum["cycle_25_to_26_status"]["N_reversals"], wso_sum["cycle_25_to_26_status"]["S_reversals"])
    print("Latest valid WSO:", wso_sum["cycle_25_to_26_status"]["latest_valid_record"])


if __name__ == "__main__":
    main()
