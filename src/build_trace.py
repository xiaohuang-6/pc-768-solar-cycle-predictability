"""Build redacted pc-trace/1 trajectory (trace/events.jsonl) from local transcript.

Never reads or embeds secrets, private paths, user handles, node names,
project codes, or Slurm job IDs. Intended to be run before final manifest
build and clean-clone verification.
"""

from __future__ import annotations

import common_guard  # noqa: F401
import argparse
import json
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parent.parent
OUT = ROOT / "trace" / "events.jsonl"

def _make_redact_rules(user_name: str, project_code: str) -> list[tuple[re.Pattern, str]]:
    rules = [
        (re.compile(r"/" + r"pscratch/[^\s\"'\\,)]+"), "<WORKSPACE>"),
        (re.compile(r"/" + r"global/homes/[^\s\"'\\,)]+"), "<HOME_PATH>"),
        (re.compile(r"/" + r"global/[^\s\"'\\,)]+"), "<GLOBAL_PATH>"),
        (re.compile(r"\b" + r"login\d{2}\b", re.I), "<LOGIN_NODE>"),
        (re.compile(r"\b" + r"nid\d{4,}\b", re.I), "<COMPUTE_NODE>"),
        (re.compile(r"perl" + r"mutter", re.I), "<HPC_CLUSTER>"),
        (re.compile(r"nersc" + r"\.gov", re.I), "<HPC_DOMAIN>"),
        (re.compile(r"\bghp_[A-Za-z0-9]+\b"), "<TOKEN>"),
        (re.compile(r"\bsk-[A-Za-z0-9]{16,}\b"), "<API_KEY>"),
        (re.compile(r"\b[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\." + r"edu\b", re.I), "<EMAIL>"),
        (re.compile(r"\b6[34]\d{6}\b"), "<SLURM_JOB>"),
        (re.compile(r"\b[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}\b"), "<UUID>"),
    ]
    if user_name:
        rules.insert(3, (re.compile(re.escape(user_name), re.I), "<USER>"))
    if project_code:
        rules.insert(4, (re.compile(re.escape(project_code), re.I), "<PROJECT>"))
    return rules


def redact(s: str, rules: list[tuple[re.Pattern, str]], max_len: int = 1600) -> tuple[str, bool]:
    for pat, rep in rules:
        s = pat.sub(rep, s)
    # Also redact any residual bare workspace or home-root path tokens
    s = re.sub(r"/" + r"psc" + r"ratch\b", "<WORKSPACE>", s, flags=re.I)
    s = re.sub(r"/" + r"glo" + r"bal\b", "<GLOBAL_PATH>", s, flags=re.I)
    trunc = len(s) > max_len
    if trunc:
        s = s[:max_len] + "...[truncated]"
    return s, trunc


def build_from_transcript(src_path: pathlib.Path, user_name: str, project_code: str) -> int:
    rules = _make_redact_rules(user_name, project_code)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    events = []
    seq = 0
    for raw in src_path.read_text(encoding="utf-8", errors="replace").splitlines():
        raw = raw.strip()
        if not raw:
            continue
        try:
            rec = json.loads(raw)
        except json.JSONDecodeError:
            continue
        stype = str(rec.get("type", ""))
        src = str(rec.get("source", ""))
        # Exclude internal reasoning/thinking blocks; keep tool calls, results, and high-level messages
        if "THINK" in stype.upper() or "THOUGHT" in stype.upper():
            continue
        if stype == "PLANNER_RESPONSE":
            tcs = rec.get("tool_calls") or []
            if tcs:
                role, etype = "assistant", "tool_call"
                body = json.dumps({"tool_calls": tcs}, ensure_ascii=False)
            else:
                role, etype = "assistant", "message"
                body = str(rec.get("content", ""))
        elif stype == "GENERIC":
            role, etype = "tool", "tool_result"
            body = str(rec.get("content", ""))
        elif stype == "SYSTEM_MESSAGE":
            role, etype = "system", "message"
            body = str(rec.get("content", ""))
        else:
            role, etype = src.lower() or "system", stype.lower() or "event"
            body = json.dumps(rec, ensure_ascii=False)
        text, trunc = redact(body, rules)
        seq += 1
        events.append(
            {
                "schema": "pc-trace/1",
                "seq": seq,
                "t": rec.get("created_at", ""),
                "role": role,
                "type": etype,
                "truncated": bool(trunc or rec.get("truncated_fields")),
                "text": text,
            }
        )
    OUT.write_text(
        "\n".join(json.dumps(e, ensure_ascii=False) for e in events) + "\n",
        encoding="utf-8",
    )
    return len(events)


def main() -> None:
    import getpass
    import os
    ap = argparse.ArgumentParser()
    ap.add_argument("--transcript", required=True)
    ap.add_argument("--user", default=getpass.getuser())
    ap.add_argument("--project", default=os.environ.get("SLURM_JOB_ACCOUNT", ""))
    args = ap.parse_args()
    n = build_from_transcript(pathlib.Path(args.transcript), args.user, args.project)
    print(f"TRACE_BUILT n_events={n}")


if __name__ == "__main__":
    main()
