"""The metrics under audit. Host-locked: a change here needs a maintainer and an outside reviewer.

Every entry is an exact SymPy metric with rational parameters, the paper it comes from, and what
that paper claims about energy conditions. A witness names an entry by its id and cannot change it.

Units: G = c = 1. Coordinates (t, x, y, z).
"""
from __future__ import annotations

import sympy as sp

from spacetime import T, X, Y, Z

R_ = sp.Rational


def minkowski():
    return sp.diag(-1, 1, 1, 1)


def schwarzschild_isotropic(M=R_(1)):
    r = sp.sqrt(X**2 + Y**2 + Z**2)
    a = (1 - M / (2 * r)) / (1 + M / (2 * r))
    b = (1 + M / (2 * r)) ** 4
    return sp.diag(-a**2, b, b, b)


def alcubierre(vs=R_(2), sigma=R_(8), R=R_(1)):
    """Alcubierre (1994), gr-qc/0009013. Bubble moving along x at speed vs (vs = 2 is superluminal)."""
    xs = vs * T
    r = sp.sqrt((X - xs) ** 2 + Y**2 + Z**2)
    f = (sp.tanh(sigma * (r + R)) - sp.tanh(sigma * (r - R))) / (2 * sp.tanh(sigma * R))
    beta = -vs * f  # shift along x
    g = sp.zeros(4, 4)
    g[0, 0] = -(1 - beta**2)
    g[0, 1] = g[1, 0] = beta
    g[1, 1] = g[2, 2] = g[3, 3] = 1
    return g


def alcubierre_subluminal():
    return alcubierre(vs=R_(1, 10))


# "teaching": the answer has been known for decades. Witnesses for these entries are checked like any
# other but never credited; they are for learning the file format and the checker.
CATALOGUE = {
    "minkowski": {
        "teaching": True,
        "build": minkowski,
        "source": "flat spacetime; control entry",
        "claim": "T = 0 everywhere: no witness can be valid",
    },
    "schwarzschild-isotropic": {
        "teaching": True,
        "build": schwarzschild_isotropic,
        "source": "Schwarzschild in isotropic coordinates, M = 1; control entry (vacuum, r > 1/2)",
        "claim": "T = 0 outside the horizon: no witness can be valid",
    },
    "alcubierre-v2": {
        "teaching": True,
        "build": alcubierre,
        "source": "Alcubierre 1994, gr-qc/0009013; vs = 2, sigma = 8, R = 1",
        "claim": "Eulerian energy density is negative on the bubble wall (WEC violated)",
    },
    "alcubierre-v0.1": {
        "teaching": True,
        "build": alcubierre_subluminal,
        "source": "Alcubierre form at vs = 1/10, sigma = 8, R = 1",
        "claim": "WEC violated for any vs != 0 (Eulerian density is -vs^2 (y^2+z^2)/(32 pi r^2) f'(r)^2)",
    },
    # Open entries, each a task in TASKS.md: Natario 2002, Van Den Broeck 1999, Lentz 2021,
    # Fell-Heisenberg 2021, Bobrick-Martire 2021, Fuchs et al. 2024. They join the catalogue only
    # after a maintainer and an outside reviewer check the transcription against the paper.
}
