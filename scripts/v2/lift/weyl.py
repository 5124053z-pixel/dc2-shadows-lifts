"""Minimal rational Weyl algebra over GF(p) in two variables.
Coefficients: Laurent polynomials in (y1,y2) (both exponents may be negative),
stored as dict {(e1,e2): c mod p}. Operators: dict {(i,j): coeff} meaning
sum coeff * d1^i d2^j (coefficients on the left)."""
from math import comb

class Ctx:
    def __init__(self, p): self.p = p

def ladd(a, b, p):
    r = dict(a)
    for k, v in b.items():
        r[k] = (r.get(k, 0) + v) % p
        if r[k] == 0: del r[k]
    return r

def lmul(a, b, p):
    r = {}
    for (i, j), u in a.items():
        for (k, l), v in b.items():
            key = (i + k, j + l)
            r[key] = (r.get(key, 0) + u * v) % p
    return {k: v for k, v in r.items() if v}

def lder(a, var, n, p):
    """n-th partial derivative w.r.t. variable var (0 or 1)."""
    r = {}
    for e, c in a.items():
        k = e[var]; f = 1
        for s in range(n): f = f * (k - s) % p
        if f * c % p:
            e2 = list(e); e2[var] -= n
            r[tuple(e2)] = f * c % p
    return r

def oadd(A, B, p):
    r = dict(A)
    for k, v in B.items():
        r[k] = ladd(r.get(k, {}), v, p)
        if not r[k]: del r[k]
    return r

def omul(A, B, p):
    r = {}
    for (a1, a2), c in A.items():
        for (b1, b2), d in B.items():
            for g1 in range(a1 + 1):
                d1 = lder(d, 0, g1, p)
                if not d1: continue
                for g2 in range(a2 + 1):
                    d12 = lder(d1, 1, g2, p)
                    if not d12: continue
                    coef = comb(a1, g1) * comb(a2, g2) % p
                    if not coef: continue
                    t = lmul(c, {k: v * coef % p for k, v in d12.items()}, p)
                    key = (a1 - g1 + b1, a2 - g2 + b2)
                    r[key] = ladd(r.get(key, {}), t, p)
                    if not r[key]: del r[key]
    return r

def opow(A, n, p):
    R = {(0, 0): {(0, 0): 1}}
    for _ in range(n): R = omul(R, A, p)
    return R

def lpow(a, n, p):
    r = {(0, 0): 1}
    for _ in range(n): r = lmul(r, a, p)
    return r

def osub(A, B, p):
    return oadd(A, {k: {e: (-c) % p for e, c in v.items()} for k, v in B.items()}, p)
