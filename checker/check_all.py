"""The pool's check: every witness is valid, and at least one claims something new.

    python checker/check_all.py

Exit 0 when every file in witnesses/ is VALID and at least one of them proves a
(metric, condition, observer) that RECORDS.json does not hold yet. Thinkpool runs this without and
with a contribution's diff: a real new finding fails before and passes after.
Exit 1 otherwise. Prints one JSON line per witness, then a summary line.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "checker"))

from check import judge  # noqa: E402

MAX_WITNESSES = 200


def main() -> int:
    records = json.loads((ROOT / "RECORDS.json").read_text(encoding="utf-8"))
    held = {(r["metric"], r["condition"], r["observer"]) for r in records["records"]}
    files = sorted((ROOT / "witnesses").glob("*.json"))
    if len(files) > MAX_WITNESSES:
        print(json.dumps({"summary": "too many witness files", "limit": MAX_WITNESSES}))
        return 1
    ok, new = True, []
    for f in files:
        try:
            out = judge(json.loads(f.read_text(encoding="utf-8")))
        except Exception as e:
            out = {"verdict": "MALFORMED", "reason": str(e)}
        out["file"] = f.name
        print(json.dumps(out))
        if out["verdict"] != "VALID":
            ok = False
            continue
        key = (out["metric"], out["condition"], out["observer"])
        if key not in held:
            new.append({"file": f.name, "metric": key[0], "condition": key[1], "observer": key[2]})
    print(json.dumps({"summary": "ok" if ok and new else "no new valid witness" if ok else "a witness is not valid",
                      "new": new}))
    return 0 if ok and new else 1


if __name__ == "__main__":
    sys.exit(main())
