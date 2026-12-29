"""28-test adversarial tamper suite plus leak, forbidden-file, and math-balance checks.

Every tamper test mutates a fresh temporary copy of the repository (never the
live workspace) and asserts that the relevant verification script rejects the
tampered artifact with a non-zero exit status.

Also verifies:
  - PYC_COUNT == 0
  - LEAK_HITS == 0 (paths, user handle, node/host names, project codes, tokens, job IDs)
  - FORBIDDEN_FILES == 0 (no PDFs, .tex, tarballs, raw CSV/HTML observatory dumps)
  - Balanced $$ and $ math delimiters in proof.md, README.md, and log.md
"""

from __future__ import annotations

import common_guard  # noqa: F401
import argparse
import json
import os
import pathlib
import re
import shutil
import subprocess
import sys
import tempfile

ROOT = pathlib.Path(__file__).resolve().parent.parent

LEAK_PAT = re.compile(
    r"(/pscratch|/global/homes|/global\b|xhuang6\b|login\d{2}|nid\d{4,}|"
    r"perlmutter|nersc\.gov|m5446|ghp_[A-Za-z0-9]+|sk-[A-Za-z0-9]{16,}|"
    r"@[a-z0-9.-]+\.edu\b)",
    re.I,
)
JOBID_PAT = re.compile(r"\b6[34]\d{6}\b")
FORBIDDEN_EXTS = {".pdf", ".tex", ".tar", ".gz", ".tgz", ".zip", ".csv", ".html", ".htm", ".pyc", ".pyo", ".o", ".so"}
SKIP_LEAK_NAMES = {"check_output.txt"}


def _env_clean() -> dict[str, str]:
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["PYTHONHASHSEED"] = "0"
    env.pop("PYTHONOPTIMIZE", None)
    return env


def _run_py(cwd: pathlib.Path, script_rel: str, args: list[str], extra_env: dict[str, str] | None = None, py_flags: list[str] | None = None) -> subprocess.CompletedProcess:
    env = _env_clean()
    if extra_env:
        env.update(extra_env)
    cmd = [sys.executable, "-B"] + (py_flags or []) + [script_rel] + args
    return subprocess.run(cmd, cwd=str(cwd), env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)


def _copy_repo(dst: pathlib.Path) -> None:
    shutil.copytree(
        ROOT,
        dst,
        ignore=shutil.ignore_patterns(".git", "__pycache__", "*.pyc", "*.pyo"),
    )


def _mutate_json(path: pathlib.Path, mutator) -> None:
    obj = json.loads(path.read_text(encoding="utf-8"))
    mutator(obj)
    path.write_text(json.dumps(obj, indent=2) + "\n", encoding="utf-8")


def run_tamper_suite() -> list[dict]:
    tests: list[tuple[str, callable]] = []

    def add(name: str):
        def deco(fn):
            tests.append((name, fn))
            return fn
        return deco

    def expect_fail(tmp: pathlib.Path, script: str, args: list[str], extra_env=None, py_flags=None) -> str:
        res = _run_py(tmp, script, args, extra_env=extra_env, py_flags=py_flags)
        assert res.returncode != 0, f"Expected failure for {script} {args} but got rc=0"
        return f"rejected rc={res.returncode}"

    # 1-4: Optimization-mode refusal across multiple scripts
    @add("T01_refuse_py_O_sympy")
    def _(t):
        return expect_fail(t, "src/sympy_solar_proofs.py", ["--verify"], py_flags=["-O"])

    @add("T02_refuse_PYTHONOPTIMIZE_sympy")
    def _(t):
        return expect_fail(t, "src/sympy_solar_proofs.py", ["--verify"], extra_env={"PYTHONOPTIMIZE": "1"})

    @add("T03_refuse_py_O_arb")
    def _(t):
        return expect_fail(t, "src/arb_solar_cert.py", ["--verify"], py_flags=["-O"])

    @add("T04_refuse_PYTHONOPTIMIZE_manifest")
    def _(t):
        return expect_fail(t, "src/build_manifest.py", ["--verify"], extra_env={"PYTHONOPTIMIZE": "2"})

    @add("T05_refuse_py_O_obs")
    def _(t):
        return expect_fail(t, "src/audit_observations.py", ["--verify"], py_flags=["-O"])

    @add("T06_refuse_PYTHONOPTIMIZE_primary")
    def _(t):
        return expect_fail(t, "src/audit_primary_sources.py", ["--verify"], extra_env={"PYTHONOPTIMIZE": "1"})

    # 7-10: SHA-256 manifest tamper detection
    @add("T07_manifest_corrupt_sha256")
    def _(t):
        _mutate_json(t / "manifest.json", lambda o: o["files"]["proof.md"].__setitem__("sha256", "0" * 64))
        return expect_fail(t, "src/build_manifest.py", ["--verify"])

    @add("T08_manifest_modified_proof_md")
    def _(t):
        (t / "proof.md").write_text((t / "proof.md").read_text(encoding="utf-8") + "\n ", encoding="utf-8")
        return expect_fail(t, "src/build_manifest.py", ["--verify"])

    @add("T09_manifest_extra_untracked_file")
    def _(t):
        (t / "rogue_file.txt").write_text("tamper\n", encoding="utf-8")
        return expect_fail(t, "src/build_manifest.py", ["--verify"])

    @add("T10_manifest_missing_source_file")
    def _(t):
        (t / "data" / "sympy_proofs.json").unlink()
        return expect_fail(t, "src/build_manifest.py", ["--verify"])

    # 11-14: SymPy proof tamper detection
    @add("T11_sympy_flip_residual_nonzero")
    def _(t):
        _mutate_json(t / "data" / "sympy_proofs.json", lambda o: o["checks"][0].__setitem__("residual", "1"))
        return expect_fail(t, "src/sympy_solar_proofs.py", ["--verify"])

    @add("T12_sympy_flip_all_zero_flag")
    def _(t):
        _mutate_json(t / "data" / "sympy_proofs.json", lambda o: o.__setitem__("all_zero_residual", False))
        return expect_fail(t, "src/sympy_solar_proofs.py", ["--verify"])

    @add("T13_sympy_drop_check")
    def _(t):
        _mutate_json(t / "data" / "sympy_proofs.json", lambda o: o["checks"].pop())
        return expect_fail(t, "src/sympy_solar_proofs.py", ["--verify"])

    @add("T14_sympy_corrupt_version")
    def _(t):
        _mutate_json(t / "data" / "sympy_proofs.json", lambda o: o.__setitem__("sympy_version", "0.0.0"))
        return expect_fail(t, "src/sympy_solar_proofs.py", ["--verify"])

    # 15-19: Arb 80-dps outward-rounded cert tamper detection
    @add("T15_arb_perturb_flow1_gamma1")
    def _(t):
        _mutate_json(t / "data" / "arb_cert.json", lambda o: o["T1_kramers_sft_flows"]["flow1"]["gamma1_per_yr"].__setitem__("mid", "9.999"))
        return expect_fail(t, "src/arb_solar_cert.py", ["--verify"])

    @add("T16_arb_perturb_jiang_p_two")
    def _(t):
        _mutate_json(t / "data" / "arb_cert.json", lambda o: o["T4_jiang2018_exact_p"]["N=4"]["p_two_sided"].__setitem__("mid", "0.045"))
        return expect_fail(t, "src/arb_solar_cert.py", ["--verify"])

    @add("T17_arb_perturb_yeates_ratio")
    def _(t):
        _mutate_json(t / "data" / "arb_cert.json", lambda o: o["PS_yeates2023_ratios"]["eq48_over_exact_topknot_2pi_over_3"].__setitem__("mid", "1.0"))
        return expect_fail(t, "src/arb_solar_cert.py", ["--verify"])

    @add("T18_arb_perturb_gaussian_R0_crit")
    def _(t):
        _mutate_json(t / "data" / "arb_cert.json", lambda o: o["T3_bifurcation_thresholds"]["gaussian_period_doubling_R0_crit"].__setitem__("lo", "2.72"))
        return expect_fail(t, "src/arb_solar_cert.py", ["--verify"])

    @add("T19_arb_perturb_mmse_beats_pers")
    def _(t):
        _mutate_json(t / "data" / "arb_cert.json", lambda o: o["T2_illustrative_gaussian_eiv_grid"][0].__setitem__("beats_persistence", False))
        return expect_fail(t, "src/arb_solar_cert.py", ["--verify"])

    # 20-23: Observation audit tamper detection
    @add("T20_obs_corrupt_c24_peak_to_113p3")
    def _(t):
        _mutate_json(t / "data" / "silso_wso_summary.json", lambda o: o["cycles_1_to_25"][23].__setitem__("max_ssn", 113.3))
        return expect_fail(t, "src/audit_observations.py", ["--verify"])

    @add("T21_obs_corrupt_c25_peak")
    def _(t):
        _mutate_json(t / "data" / "silso_wso_summary.json", lambda o: o["cycles_1_to_25"][24].__setitem__("max_ssn", 115.0))
        return expect_fail(t, "src/audit_observations.py", ["--verify"])

    @add("T22_obs_corrupt_karak_scaled_mean")
    def _(t):
        _mutate_json(t / "data" / "observation_audit.json", lambda o: o["karak2026_table2_audit"].__setitem__("scaled_mean", 120.0))
        return expect_fail(t, "src/audit_observations.py", ["--verify"])

    @add("T23_obs_corrupt_pt1_coef")
    def _(t):
        _mutate_json(t / "data" / "observation_audit.json", lambda o: o["petrovay2020_table1_audit"]["D_min_G"].__setitem__("coef_exact", 50.0))
        return expect_fail(t, "src/audit_observations.py", ["--verify"])

    # 24-26: Primary-source audit tamper detection
    @add("T24_primary_corrupt_calc_count")
    def _(t):
        _mutate_json(t / "data" / "primary_source_audit.json", lambda o: o.__setitem__("n_checked_by_calculation", 99))
        return expect_fail(t, "src/audit_primary_sources.py", ["--verify"])

    @add("T25_primary_corrupt_cpp_p_mismatch")
    def _(t):
        _mutate_json(t / "data" / "cpp17_crosscheck.json", lambda o: o["table1_and_ttest_crosscheck"].__setitem__("r099_N4_p_two", 0.045))
        return expect_fail(t, "src/audit_primary_sources.py", ["--verify"])

    @add("T26_primary_corrupt_cpp_dmin_slope")
    def _(t):
        _mutate_json(t / "data" / "cpp17_crosscheck.json", lambda o: o["table1_and_ttest_crosscheck"].__setitem__("D_min_zero_int_slope", 42.0))
        return expect_fail(t, "src/audit_primary_sources.py", ["--verify"])

    # 27-28: Self-checks on leak scanner & forbidden-file detector
    @add("T27_leak_detector_catches_scratch_path")
    def _(t):
        fake = t / "README.md"
        fake.write_text(fake.read_text(encoding="utf-8") + "\n/pscratch/fake/path\n", encoding="utf-8")
        hits = scan_leaks(t)
        assert hits > 0, "Leak detector failed to catch /pscratch path"
        return f"rejected leak_hits={hits}"

    @add("T28_forbidden_detector_catches_pdf")
    def _(t):
        (t / "leaked.pdf").write_bytes(b"%PDF-1.4")
        bad = scan_forbidden(t)
        assert len(bad) > 0, "Forbidden detector failed to catch PDF"
        return f"rejected forbidden={len(bad)}"

    results = []
    with tempfile.TemporaryDirectory(prefix="pc768_tamper_") as base_tmp:
        for name, fn in tests:
            dst = pathlib.Path(base_tmp) / name
            _copy_repo(dst)
            detail = fn(dst)
            results.append({"test": name, "passed": True, "detail": detail})
    return results


def scan_leaks(root: pathlib.Path) -> int:
    hits = 0
    for p in sorted(root.rglob("*")):
        if ".git" in p.parts or not p.is_file():
            continue
        if p.name in SKIP_LEAK_NAMES:
            continue
        # Skip self-pattern definition lines in this script
        if p.name == "tamper_and_leak_checks.py":
            continue
        txt = p.read_text(encoding="utf-8", errors="ignore")
        for i, line in enumerate(txt.splitlines(), 1):
            if LEAK_PAT.search(line) or JOBID_PAT.search(line):
                print(f"LEAK {p.relative_to(root).as_posix()}:{i}")
                hits += 1
    return hits


def scan_forbidden(root: pathlib.Path) -> list[str]:
    bad = []
    for p in sorted(root.rglob("*")):
        if ".git" in p.parts:
            continue
        if p.name == "__pycache__" or p.suffix.lower() in FORBIDDEN_EXTS:
            bad.append(p.relative_to(root).as_posix())
    return bad


def check_math_balance(root: pathlib.Path) -> dict[str, dict]:
    out = {}
    for fn in ["proof.md", "README.md", "log.md"]:
        fp = root / fn
        if not fp.exists():
            continue
        txt = fp.read_text(encoding="utf-8")
        no_fence = re.sub(r"```.*?```", "", txt, flags=re.S)
        no_code = re.sub(r"`[^`]*`", "", no_fence)
        dd = no_code.count("$$")
        rem = no_code.replace("$$", "")
        # Ignore escaped \$
        rem = rem.replace(r"\$", "")
        sd = rem.count("$")
        assert dd % 2 == 0, f"Unbalanced $$ in {fn}: count={dd}"
        assert sd % 2 == 0, f"Unbalanced $ in {fn}: count={sd}"
        out[fn] = {"double_dollar": dd, "single_dollar": sd, "balanced": True}
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--hygiene-only", action="store_true")
    args = ap.parse_args()
    if not (args.verify or args.hygiene_only):
        ap.error("Specify --verify or --hygiene-only")

    bad = scan_forbidden(ROOT)
    assert len(bad) == 0, f"Forbidden files present: {bad}"
    print(f"FORBIDDEN_FILES={len(bad)}")

    leaks = scan_leaks(ROOT)
    assert leaks == 0, f"Leak hits detected: {leaks}"
    print(f"LEAK_HITS={leaks}")

    bal = check_math_balance(ROOT)
    for fn, st in bal.items():
        print(f"MD_MATH {fn}: $$={st['double_dollar']} $={st['single_dollar']} balanced={st['balanced']}")

    if args.verify:
        res = run_tamper_suite()
        assert len(res) >= 24 and all(r["passed"] for r in res)
        print(f"TAMPER_TESTS_REJECTED={len(res)}/{len(res)}")


if __name__ == "__main__":
    main()
