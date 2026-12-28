"""Deterministic SHA-256 manifest builder and verifier for PC-768.

Covers all tracked repository files except ``manifest.json`` and
``check_output.txt`` (which records the output of verify.sh itself).
"""

from __future__ import annotations

import common_guard  # noqa: F401
import argparse
import hashlib
import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent.parent
MANIFEST = ROOT / "manifest.json"
EXCLUDE = {"manifest.json", "check_output.txt"}


def sha256_file(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def collect_files() -> dict[str, dict]:
    files = {}
    for p in sorted(ROOT.rglob("*")):
        if ".git" in p.parts:
            continue
        if not p.is_file():
            continue
        rel = p.relative_to(ROOT).as_posix()
        if rel in EXCLUDE:
            continue
        files[rel] = {
            "bytes": p.stat().st_size,
            "sha256": sha256_file(p),
        }
    return files


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--build", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    if not (args.build or args.verify):
        ap.error("Specify --build or --verify")
    cur = collect_files()
    if args.build:
        payload = {"n_files": len(cur), "excluded": sorted(EXCLUDE), "files": cur}
        MANIFEST.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(f"MANIFEST_BUILT n_files={len(cur)}")
    if args.verify:
        ref = json.loads(MANIFEST.read_text(encoding="utf-8"))
        assert ref["n_files"] == len(cur), f"File count mismatch: manifest={ref['n_files']} cur={len(cur)}"
        assert ref["files"] == cur, "SHA-256 manifest mismatch detected"
        print(f"MANIFEST_VERIFIED n_files={len(cur)}")


if __name__ == "__main__":
    main()
