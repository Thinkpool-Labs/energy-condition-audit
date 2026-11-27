"""Certified curvature at a point.

Given a metric g_ab(t, x, y, z) as SymPy expressions, compute the Einstein tensor at an exact
rational point in ball arithmetic (python-flint `arb`). Every number carries a rigorous error
bound, so a sign the checker reports is a proof, not a floating-point guess.

Only first and second partial derivatives of g are taken symbolically. Everything after that
(inverse metric, Christoffel symbols, their derivatives, Ricci, Einstein) is done numerically in
balls, which keeps a check to seconds for the metrics in the catalogue.
"""
from __future__ import annotations

import re
from fractions import Fraction

import flint
import sympy as sp

PREC_BITS = 256
flint.ctx.prec = PREC_BITS

T, X, Y, Z = sp.symbols("t x y z", real=True)
COORDS = (T, X, Y, Z)


class Unsupported(Exception):
    pass


def ipow(b: flint.arb, n: int) -> flint.arb:
    """b**n by multiplication. python-flint's ** goes through log for some inputs and returns NaN
    for a ball that touches zero, e.g. (x - 2t)**2 at a point where x = 2t."""
    out, base = flint.arb(1), b
    while n:
        if n & 1:
            out *= base
        base *= base
        n >>= 1
    return out


def to_arb(expr: sp.Expr, env: dict) -> flint.arb:
    """Evaluate a SymPy expression as an arb ball. Closed list of functions on purpose."""
    if expr.is_Symbol:
        return env[expr]
    if expr.is_Integer:
        return flint.arb(int(expr))
    if expr.is_Rational:
        return flint.arb(int(expr.p)) / flint.arb(int(expr.q))
    if expr is sp.pi:
        return flint.arb.pi()
    if expr is sp.E:
        return flint.arb(1).exp()
    if expr.is_Add:
        out = flint.arb(0)
        for a in expr.args:
            out += to_arb(a, env)
        return out
    if expr.is_Mul:
        out = flint.arb(1)
        for a in expr.args:
            out *= to_arb(a, env)
        return out
    if expr.is_Pow:
        base, exp = expr.args
        b = to_arb(base, env)
        if exp.is_Integer:
            n = int(exp)
            return ipow(b, n) if n >= 0 else 1 / ipow(b, -n)
        if exp.is_Rational and int(exp.q) == 2:
            s = b.sqrt()
            p = int(exp.p)
            return ipow(s, p) if p >= 0 else 1 / ipow(s, -p)
        if exp.is_Rational:
            return b ** (flint.arb(int(exp.p)) / flint.arb(int(exp.q)))
        return (to_arb(exp, env) * b.log()).exp()
    fn = {
        sp.exp: lambda a: a.exp(),
        sp.log: lambda a: a.log(),
        sp.sin: lambda a: a.sin(),
        sp.cos: lambda a: a.cos(),
        sp.tanh: lambda a: a.tanh(),
        sp.sinh: lambda a: a.sinh(),
        sp.cosh: lambda a: a.cosh(),
        sp.atan: lambda a: a.atan(),
    }.get(expr.func)
    if fn is None or len(expr.args) != 1:
        raise Unsupported(f"function not supported by the checker: {expr.func}")
    return fn(to_arb(expr.args[0], env))


RATIONAL = re.compile(r"^-?[0-9]{1,40}(/[1-9][0-9]{0,39})?$")


def rational(s: str) -> Fraction:
    """A number written as 'p' or 'p/q', at most 40 digits each. The shape is checked before parsing:
    Fraction('1e300000000') would build a 300-million-digit integer first."""
    if not isinstance(s, str) or not RATIONAL.match(s):
        raise ValueError("numbers are strings like '3/4' or '-2', at most 40 digits each")
    return Fraction(s)


def arb_of(f: Fraction) -> flint.arb:
    return flint.arb(f.numerator) / flint.arb(f.denominator)


class PointGeometry:
    """g, g^-1 and the Einstein tensor at one point, all as arb balls."""

    def __init__(self, g: sp.Matrix, point: tuple[Fraction, ...]):
        env = {c: arb_of(v) for c, v in zip(COORDS, point)}
        n = 4
        self.g = [[to_arb(g[a, b], env) for b in range(n)] for a in range(n)]
        dg = [[[to_arb(sp.diff(g[a, b], COORDS[c]), env) for c in range(n)]
               for b in range(n)] for a in range(n)]  # dg[a][b][c] = d_c g_ab
        ddg = [[[[None] * n for _ in range(n)] for _ in range(n)] for _ in range(n)]
        for a in range(n):
            for b in range(a, n):
                for c in range(n):
                    first = sp.diff(g[a, b], COORDS[c])
                    for d in range(c, n):
                        v = to_arb(sp.diff(first, COORDS[d]), env)
                        for (i, j) in ((a, b), (b, a)):
                            ddg[i][j][c][d] = v
                            ddg[i][j][d][c] = v

        gi = flint.arb_mat(self.g).inv()
        self.ginv = [[gi[a, b] for b in range(n)] for a in range(n)]
        G, Gi = self.g, self.ginv

        # d_e g^{ad} = - g^{ap} (d_e g_pq) g^{qd}
        dginv = [[[sum((-Gi[a][p] * dg[p][q][e] * Gi[q][d]
                        for p in range(n) for q in range(n)), flint.arb(0))
                   for e in range(n)] for d in range(n)] for a in range(n)]

        def low(d, b, c):  # Gamma_{d bc} (all lower) = 1/2 (d_b g_dc + d_c g_db - d_d g_bc)
            return (dg[d][c][b] + dg[d][b][c] - dg[b][c][d]) / 2

        def dlow(d, b, c, e):  # d_e Gamma_{d bc}
            return (ddg[d][c][b][e] + ddg[d][b][c][e] - ddg[b][c][d][e]) / 2

        gam = [[[sum((Gi[a][d] * low(d, b, c) for d in range(n)), flint.arb(0))
                 for c in range(n)] for b in range(n)] for a in range(n)]
        dgam = [[[[sum((dginv[a][d][e] * low(d, b, c) + Gi[a][d] * dlow(d, b, c, e)
                        for d in range(n)), flint.arb(0))
                   for e in range(n)] for c in range(n)] for b in range(n)] for a in range(n)]

        ric = [[flint.arb(0)] * n for _ in range(n)]
        for b in range(n):
            for d in range(n):
                s = flint.arb(0)
                for a in range(n):
                    s += dgam[a][b][d][a] - dgam[a][b][a][d]
                    for e in range(n):
                        s += gam[a][a][e] * gam[e][b][d] - gam[a][d][e] * gam[e][b][a]
                ric[b][d] = s
        rs = sum((Gi[a][b] * ric[a][b] for a in range(n) for b in range(n)), flint.arb(0))
        self.ricci_scalar = rs
        self.einstein = [[ric[a][b] - rs * G[a][b] / 2 for b in range(n)] for a in range(n)]
        # T_ab = G_ab / (8 pi) in units G = c = 1
        eight_pi = 8 * flint.arb.pi()
        self.stress = [[self.einstein[a][b] / eight_pi for b in range(n)] for a in range(n)]

    def dot(self, u, v):
        return sum((self.g[a][b] * u[a] * v[b] for a in range(4) for b in range(4)), flint.arb(0))

    def T(self, u, v):
        return sum((self.stress[a][b] * u[a] * v[b] for a in range(4) for b in range(4)), flint.arb(0))

    def eulerian(self):
        """Unit normal to the t = const slice: n^a = -alpha g^{a0}, alpha = 1/sqrt(-g^{00})."""
        g00 = self.ginv[0][0]
        if not g00 < 0:
            raise ValueError("t = const is not spacelike here, or the checker could not prove it")
        alpha = 1 / (-g00).sqrt()
        return [-alpha * self.ginv[a][0] for a in range(4)]

    def spatial_unit(self, n, direction):
        """Project the coordinate vector (0, d) orthogonal to n and normalise it."""
        s = [flint.arb(0)] + [arb_of(c) for c in direction]
        sn = self.dot(s, n)
        s = [s[a] + sn * n[a] for a in range(4)]  # n.n = -1
        norm2 = self.dot(s, s)
        if not norm2 > 0:
            raise ValueError("direction is degenerate here, or the checker could not prove otherwise")
        inv = 1 / norm2.sqrt()
        return [c * inv for c in s]
