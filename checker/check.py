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
OBSERVER_KEYS = {"eulerian": {"kind"}, "null": {"kind", "direction"}, "timelike": {"kind", "direction", "beta"}}


def numbers(v, n: int, what: str):
    if not isinstance(v, list) or len(v) != n:
        raise ValueError(f"{what} is a list of {n} numbers written as strings")
    return [rational(c) for c in v]


def judge(w: dict) -> dict:
    extra = set(w) - KEYS
    if extra:
        raise ValueError(f"unknown keys: {sorted(extra)}")
    entry = CATALOGUE.get(w.get("metric"))
    if entry is None:
        raise ValueError(f"metric not in the catalogue: {w.get('metric')!r}")
    point = tuple(numbers(w.get("point"), 4, "point (t, x, y, z)"))
    obs = w.get("observer")
    kind = obs.get("kind") if isinstance(obs, dict) else None
    if kind not in OBSERVER_KEYS or set(obs) != OBSERVER_KEYS[kind]:
        raise ValueError("observer is {kind: eulerian} | {kind: null, direction} | {kind: timelike, direction, beta}")

    geo = PointGeometry(entry["build"](), point)
    n = geo.eulerian()
    if kind == "eulerian":
        v, condition = n, "WEC"
    elif kind in ("null", "timelike"):
        d = numbers(obs["direction"], 3, "direction (dx, dy, dz)")
        if all(c == 0 for c in d):
            raise ValueError("direction is a nonzero (dx, dy, dz)")
        s = geo.spatial_unit(n, d)
        if kind == "null":
            v, condition = [n[a] + s[a] for a in range(4)], "NEC"
        else:
            beta = rational(obs["beta"])
            if not (0 < beta < 1):
                raise ValueError("beta must satisfy 0 < beta < 1 (beta = 0 is the eulerian observer)")
            gamma = 1 / (1 - arb_of(beta) ** 2).sqrt()
            v, condition = [gamma * (n[a] + arb_of(beta) * s[a]) for a in range(4)], "WEC"
    value = geo.T(v, v)
    certified = bool(value < 0)
    # For a null or boosted observer, also ask what the Eulerian observer sees at the same point. A
    # violation the Eulerian observer certainly can't see (its density is proved >= 0) is a different,
    # harder finding than one it sees too, and it is credited under its own key.
    hidden = False
    if certified and kind != "eulerian":
        rho = geo.T(n, n)
        hidden = bool(rho >= 0)
    return {
        "hidden": hidden,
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
