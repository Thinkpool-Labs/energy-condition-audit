"""Judge one witness file: does it prove an energy condition fails for a catalogued metric?

    python checker/check.py witnesses/alcubierre-v2-wall.json

A witness says: at this exact point, this observer (or null direction) sees negative energy.
The checker builds the vector itself from rational inputs, computes T(v, v) in ball arithmetic,
and prints VALID only when the whole ball lies below zero. Exit code 0 = VALID, 1 = INVALID,
2 = malformed. The verdict is one JSON line on stdout.

Observer kinds:
  eulerian            v = n, the unit normal of the t = const slice            (tests WEC)
  null                v = n + s, s the unit spatial vector along `direction`   (tests NEC)
  timelike            v = (n + beta s) / sqrt(1 - beta^2), 0 <= beta < 1        (tests WEC)
"""
from __future__ import annotations

import json
import sys

from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))

import flint  # noqa: E402

from catalogue import CATALOGUE  # noqa: E402
from spacetime import PointGeometry, arb_of, rational  # noqa: E402

KEYS = {"metric", "point", "observer", "note", "author"}


def judge(w: dict) -> dict:
    extra = set(w) - KEYS
    if extra:
        raise ValueError(f"unknown keys: {sorted(extra)}")
    entry = CATALOGUE.get(w.get("metric"))
    if entry is None:
        raise ValueError(f"metric not in the catalogue: {w.get('metric')!r}")
    point = tuple(rational(c) for c in w["point"])
    if len(point) != 4:
        raise ValueError("point is (t, x, y, z)")
    obs = w["observer"]
    kind = obs.get("kind")

    geo = PointGeometry(entry["build"](), point)
    n = geo.eulerian()
    if kind == "eulerian":
        v, condition = n, "WEC"
    elif kind in ("null", "timelike"):
        d = [rational(c) for c in obs["direction"]]
        if len(d) != 3 or all(c == 0 for c in d):
            raise ValueError("direction is a nonzero (dx, dy, dz)")
        s = geo.spatial_unit(n, d)
        if kind == "null":
            v, condition = [n[a] + s[a] for a in range(4)], "NEC"
        else:
            beta = rational(obs["beta"])
            if not (0 <= beta < 1):
                raise ValueError("beta must satisfy 0 <= beta < 1")
            gamma = 1 / (1 - arb_of(beta) ** 2).sqrt()
            v, condition = [gamma * (n[a] + arb_of(beta) * s[a]) for a in range(4)], "WEC"
    else:
        raise ValueError("observer.kind is eulerian, null or timelike")

    value = geo.T(v, v)
    certified = bool(value < 0)
    return {
        "verdict": "VALID" if certified else "INVALID",
        "metric": w["metric"],
        "condition": condition,
        "observer": kind,
        "T(v,v)": value.str(12, radius=True),
        "reason": ("the whole ball is below zero: the condition fails here"
                   if certified else "the ball is not certainly below zero"),
    }


def main(argv: list[str]) -> int:
    if len(argv) != 2:
        print(__doc__)
        return 2
    try:
        w = json.loads(Path(argv[1]).read_text(encoding="utf-8"))
        out = judge(w)
    except Exception as e:  # malformed input is never a crash, always a verdict
        print(json.dumps({"verdict": "MALFORMED", "reason": str(e)}))
        return 2
    print(json.dumps(out))
    return 0 if out["verdict"] == "VALID" else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv))
