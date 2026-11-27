"""The checker against physics we already know. Run: python -m pytest tests -q"""
from __future__ import annotations

import sys
from fractions import Fraction as F
from pathlib import Path

import flint
import pytest
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "checker"))

from catalogue import CATALOGUE  # noqa: E402
from check import judge  # noqa: E402
from spacetime import PointGeometry  # noqa: E402


def geo(metric, point):
    return PointGeometry(CATALOGUE[metric]["build"](), tuple(F(c) for c in point))


def test_minkowski_is_empty():
    g = geo("minkowski", ("0", "1", "2", "3"))
    assert all(g.einstein[a][b].contains(0) for a in range(4) for b in range(4))


def test_schwarzschild_is_vacuum():
    g = geo("schwarzschild-isotropic", ("0", "3", "1/2", "-1"))
    for a in range(4):
        for b in range(4):
            e = g.einstein[a][b]
            assert e.contains(0), (a, b, e)
            assert e.rad() < 1e-60


def alcubierre_rho(vs, sigma, R, y, z, r):
    """Alcubierre's Eulerian energy density: -vs^2 (y^2 + z^2) f'(r)^2 / (32 pi r^2)."""
    rr = sp.Symbol("rr")
    f = (sp.tanh(sigma * (rr + R)) - sp.tanh(sigma * (rr - R))) / (2 * sp.tanh(sigma * R))
    fp = sp.N(sp.diff(f, rr).subs(rr, r), 60)
    return -(vs**2) * (y**2 + z**2) * fp**2 / (32 * sp.pi * r**2)


def test_alcubierre_matches_textbook_density():
    g = geo("alcubierre-v2", ("0", "0", "1", "0"))
    rho = g.T(g.eulerian(), g.eulerian())
    expected = sp.N(alcubierre_rho(2, 8, 1, 1, 0, 1), 50)
    assert rho < 0
    assert abs(float(rho.mid()) - float(expected)) < 1e-30 + 1e-12 * abs(float(expected))


def test_alcubierre_off_axis_wall_point():
    p = ("1/3", "2/3", "3/5", "4/5")  # moving frame: x - vs t = 0, r = 1
    g = geo("alcubierre-v2", p)
    rho = g.T(g.eulerian(), g.eulerian())
    assert rho < 0
    expected = sp.N(alcubierre_rho(2, 8, 1, sp.Rational(3, 5), sp.Rational(4, 5), 1), 50)
    assert abs(float(rho.mid()) - float(expected)) < 1e-12 * abs(float(expected))


def test_witness_valid_and_controls_refuse():
    ok = judge({"metric": "alcubierre-v2", "point": ["0", "0", "1", "0"],
                "observer": {"kind": "eulerian"}})
    assert ok["verdict"] == "VALID"
    for m in ("minkowski", "schwarzschild-isotropic"):
        out = judge({"metric": m, "point": ["0", "2", "1", "0"],
                     "observer": {"kind": "null", "direction": ["1", "0", "0"]}})
        assert out["verdict"] == "INVALID", out


def test_on_axis_is_not_a_violation():
    # On the x axis Alcubierre's Eulerian density is exactly zero: no witness there.
    out = judge({"metric": "alcubierre-v2", "point": ["0", "1", "0", "0"],
                 "observer": {"kind": "eulerian"}})
    assert out["verdict"] == "INVALID"


def test_refuses_floats_and_unknowns():
    import pytest
    with pytest.raises(ValueError):
        judge({"metric": "alcubierre-v2", "point": [0.0, 0, 1, 0], "observer": {"kind": "eulerian"}})
    with pytest.raises(ValueError):
        judge({"metric": "my-metric", "point": ["0"] * 4, "observer": {"kind": "eulerian"}})
    with pytest.raises(ValueError):
        judge({"metric": "alcubierre-v2", "point": ["0", "0", "1", "0"],
               "observer": {"kind": "timelike", "direction": ["1", "0", "0"], "beta": "1"}})


def test_exponent_strings_are_refused_before_parsing():
    import time
    t0 = time.time()
    with pytest.raises(ValueError):
        judge({"metric": "alcubierre-v2", "point": ["1e300000000", "0", "1", "0"], "observer": {"kind": "eulerian"}})
    assert time.time() - t0 < 1
    for bad in ("1.5", "1_0", " 1", "1/0", "0x10"):
        with pytest.raises(ValueError):
            judge({"metric": "alcubierre-v2", "point": [bad, "0", "1", "0"], "observer": {"kind": "eulerian"}})


def test_strict_shapes():
    with pytest.raises(ValueError):
        judge({"metric": "alcubierre-v2", "point": "0010", "observer": {"kind": "eulerian"}})
    with pytest.raises(ValueError):
        judge({"metric": "alcubierre-v2", "point": ["0", "0", "1", "0"], "observer": {"kind": "eulerian", "beta": "1/2"}})
    with pytest.raises(ValueError):  # beta = 0 is the eulerian observer under another name
        judge({"metric": "alcubierre-v2", "point": ["0", "0", "1", "0"],
               "observer": {"kind": "timelike", "direction": ["1", "0", "0"], "beta": "0"}})


def test_hidden_violation_is_told_apart():
    on_axis = judge({"metric": "alcubierre-v0.1", "point": ["0", "1", "0", "0"],
                     "observer": {"kind": "null", "direction": ["1", "0", "0"]}})
    assert on_axis["verdict"] == "VALID"
    assert on_axis["hidden"] is False  # Eulerian density there is exactly 0: the ball straddles 0, not proved >= 0
    wall = judge({"metric": "alcubierre-v2", "point": ["0", "0", "1", "0"],
                  "observer": {"kind": "null", "direction": ["1", "0", "0"]}})
    assert wall["verdict"] == "VALID" and wall["hidden"] is False  # the Eulerian observer sees it too


def test_teaching_entries_are_never_credited(tmp_path):
    import shutil
    import subprocess
    root = Path(__file__).resolve().parents[1]
    copy = tmp_path / "pool"
    shutil.copytree(root, copy, ignore=shutil.ignore_patterns(".git", "__pycache__", ".pytest_cache"))
    (copy / "witnesses" / "try.json").write_text(
        '{"metric": "alcubierre-v0.1", "point": ["0", "1", "0", "0"], "observer": {"kind": "null", "direction": ["1", "0", "0"]}}')
    r = subprocess.run([sys.executable, "-I", "checker/check_all.py"], cwd=copy, capture_output=True, text=True)
    assert r.returncode == 1, r.stdout
