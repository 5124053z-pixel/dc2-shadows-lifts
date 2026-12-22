"""Exact two-sided South test for polynomial data (v, m, pi) over Q.

The input variable must be T defined below. Each v is a list of four
polynomials. The matrix pi is the target bracket in the SAME coordinates.
n, j and R are omitted. The test concerns the realizable data of the draft.
"""
from sympy.core.intfunc import igcdex
from functools import reduce
from itertools import combinations
from sympy import (Matrix, Poly, QQ, Rational, Symbol, expand, gcd,
                   integer_nthroot)

T = Symbol("T")
pairs = tuple(combinations(range(4), 2))


def bracket(p01, p02, p03, p12):
    return Matrix([[0, p01, p02, p03], [-p01, 0, p12, 0],
                   [-p02, -p12, 0, 0], [-p03, 0, 0, 0]])


def require(test, message):
    if not test:
        raise ValueError(message)


def poly(f):
    return Poly(f, T, domain=QQ)


def W(f, g):
    return expand(f*g.diff(T) - f.diff(T)*g)


def reduced(data):
    """Return pivots, reduced row, reduced m and transported bracket."""
    raw, m, pi = data
    require(len(raw) == 4, "expected four entries")
    pi = Matrix(pi)
    require(pi.shape == (4, 4) and all(t.is_Rational for t in pi)
            and pi == -pi.T and pi.det() != 0, "invalid bracket over Q")
    v = [poly(f) for f in raw]
    m = poly(m)
    require(any(not f.is_zero for f in v), 'zero row')
    N = int(max(f.degree() for f in v))
    require(N >= 5 and m.degree() <= N, "bad top degree")

    def row(i):
        return Matrix([[f.nth(i) for f in v]])

    top = next(i for i in range(4) if v[i].nth(N))
    e = v[top].nth(N-1)/v[top].nth(N)
    require(row(N-1) == e*row(N) and m.nth(N-1) == 1+e*m.nth(N),
            "the leading two coefficients violate (H)")
    v = [poly(f.as_expr().subs(T, T-e/N)) for f in v]
    m = poly(m.as_expr().subs(T, T-e/N))
    coefficients = Matrix.vstack(*(row(i) for i in range(N, -1, -1)))
    pivots = tuple(sorted(N-i for i in coefficients.T.rref()[1]))
    require(len(pivots) == 4, "dependent row entries")
    j = N-2-pivots[2]
    require(j >= 0 and pivots[1] == pivots[0]+j+2, "bad pivots")
    P = Matrix.vstack(*(row(i) for i in pivots))
    vn = Matrix([[f.as_expr() for f in v]]) * P.inv()
    mn = expand(m.as_expr() - (vn*Matrix([m.nth(i) for i in pivots]))[0])
    pn = P*pi*P.T
    vn = [expand(f) for f in vn]
    minors = {ij: W(vn[ij[0]], vn[ij[1]]) for ij in pairs}
    require(expand(sum(pn[i, j]*minors[i, j] for i, j in pairs)) == 0,
            "Legendrian equation failed")
    require(reduce(gcd, map(poly, minors.values())).degree() == 0, "C2 failed")
    return pivots, vn, mn, pn


def weighted(data):
    """Nonzero coordinates as a dictionary of (weight, value) pairs."""
    d, v, m, pi = reduced(data)
    N = d[3]
    out = {}
    for i, f in enumerate(v + [m]):
        degree = d[i] if i < 4 else N-1
        for (r,), val in poly(f).terms():
            if r < degree and val:
                out["poly", i, r] = degree-r, val
    for i, j in pairs:
        if pi[i, j]:
            out["pi", i, j] = 2*(N-1)-d[i]-d[j], pi[i, j]
    return d, out


def rational_power(u, g):
    if u < 0 and g % 2 == 0:
        return False
    return all(integer_nthroot(int(t), int(g))[1]
               for t in abs(u).as_numer_denom())


def equivalent(first, second, geometric=False):
    """Compare over Q, or over its algebraic closure if geometric=True."""
    d, f = weighted(first)
    e, h = weighted(second)
    if d != e or f.keys() != h.keys():
        return False
    g, u = 0, Rational(1)
    for key, (weight, val) in f.items():
        s, t, g = igcdex(g, weight)
        u = u**s * (h[key][1]/val)**t
    return (all(h[k][1]/v == u**(w//g) for k, (w, v) in f.items())
            and (geometric or rational_power(u, g)))


def parameters(data):
    """Recover (n, j, R(x)) without centering the original root variable."""
    x = Symbol("x")
    d, _, _, _ = reduced(data)
    N = d[3]
    n, j = N-2, N-2-d[2]
    if not j:
        return n, j, 0*x
    raw, m, _ = data
    V = next(poly(f).monic() for f in raw if poly(f).degree() == N)
    m = poly(m)
    M = m - V*m.nth(N)
    v = [V.nth(N-i) for i in range(j+1)]
    u = [Rational(1)]
    # v(s) U(s) = v(s)(m(s)+s m'(s)) - s m(s) v'(s)
    for i in range(1, j+1):
        val = sum((1+i-2*r)*v[r]*M.nth(N-1-i+r) for r in range(i+1))
        u.append(val-sum(v[r]*u[i-r] for r in range(1, i+1)))
    R = -u[1]/n
    for k in range(1, j):
        # Coefficients of U^(k/n) by logarithmic differentiation
        power = [Rational(1)]
        for i in range(1, k+2):
            power.append(sum(((1+Rational(k,n))*r-i)*u[r]*power[i-r]
                             for r in range(1, i+1))/i)
        R -= x**k*power[k+1]/k
    return n, j, R
