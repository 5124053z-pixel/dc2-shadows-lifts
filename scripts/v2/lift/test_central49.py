"""Test of the (49)-analogue (Lemma lem:centralcoords) for the North coordinates
r = f = x1(z0 + x1 x2), v = x1.  In x-coordinates:
  delta_r = x1^{-2} d2,   delta_v = d1 - (z0 + 2 x1 x2) x1^{-2} d2.
Claim: delta_w^p = sum_i (dx_i/dw)^p d_i^p  in GF(p)(x)<d1,d2>.
Also tests [delta_r, delta_v] = 0 and the inverse identity
  d2^p = (x1^2)^p delta_r^p ,  d1^p = delta_v^p + (z0+2x1x2)^p x1^{-2p} ... (via delta_r).
"""
import random, sys
from weyl import *

def run(p, z0):
    one = {(0, 0): 1}
    dr = {(0, 1): {(-2, 0): 1}}
    cv = {(-2, 0): (-z0) % p, (-1, 1): (-2) % p}       # -(z0+2x1x2)/x1^2
    dv = {(1, 0): one, (0, 1): cv}
    ok = True
    # commutation
    com = osub(omul(dr, dv, p), omul(dv, dr, p), p)
    ok &= (com == {})
    # delta_r^p
    lhs = opow(dr, p, p); rhs = {(0, p): lpow({(-2, 0): 1}, p, p)}
    ok &= (osub(lhs, rhs, p) == {})
    # delta_v^p
    lhs = opow(dv, p, p); rhs = {(p, 0): one, (0, p): lpow(cv, p, p)}
    ok &= (osub(lhs, rhs, p) == {})
    # inverse: d1 = delta_v + (z0+2x1x2) delta_r ; check d1^p = delta_v^p + (z0+2x1x2)^p delta_r^p
    a = {(0, 0): z0 % p, (1, 1): 2}
    d1 = oadd(dv, {(0, 1): lmul(a, {(-2, 0): 1}, p)}, p)
    ok &= (d1 == {(1, 0): one})
    rhs = oadd(opow(dv, p, p), {k: lmul(lpow(a, p, p), c, p) for k, c in opow(dr, p, p).items()}, p)
    ok &= (osub(opow({(1, 0): one}, p, p), rhs, p) == {})
    return ok

if __name__ == "__main__":
    random.seed(1)
    for p in (5, 7, 11, 13):
        for _ in range(2):
            z0 = random.randrange(1, p)
            print("p=%d z0=%d ok=%s" % (p, z0, run(p, z0)))

def control(p, z0):
    """Negative control: a non-coordinate vector field x2*d1 has
    (x2 d1)^p = x2^p d1^p (since d1 kills x2) -> True, but (x1 d1)^p != x1^p d1^p."""
    one = {(0, 0): 1}
    X = {(1, 0): {(1, 0): 1}}
    lhs = opow(X, p, p); rhs = {(p, 0): {(p, 0): 1}}
    diff = osub(lhs, rhs, p)
    return diff  # expected: {(1,0): {(1,0):1}}  i.e. (x1 d1)^p = x1^p d1^p + x1 d1

if __name__ == "__main__":
    for p in (5, 7):
        print("control p=%d (x1 d1)^p - x1^p d1^p =" % p, control(p, 1))
