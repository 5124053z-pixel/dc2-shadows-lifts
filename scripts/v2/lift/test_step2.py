"""Test of identity (I) in Step 2 of Thm north4 for a GENERAL Laurent c.
Model D(G_m x A^1): y1 = f (Laurent), y2 = u = q - q0.
  E = f d_f + u d_u + c0 + h,
  h = lam0 f^{-3}(2 p0 u + k1/2 u^2) + sum_{e in {-3,-2,-1,1,2,..}} c_e f^e .
Claim (char p, p > max(3, top exponent)):
  E^p - E = f^p d_f^p + u^p d_u^p + h^p + (c0^p - c0).
Also checks the control: if a term f^e with p | e is added, the claim fails."""
import random
from weyl import *

def run(p, exps, seed):
    rnd = random.Random(seed)
    lam0, p0, k1, c0 = (rnd.randrange(1, p) for _ in range(4))
    inv2 = pow(2, -1, p)
    h = {(-3, 1): 2 * lam0 * p0 % p, (-3, 2): lam0 * k1 * inv2 % p}
    for e in exps:
        h[(e, 0)] = (h.get((e, 0), 0) + rnd.randrange(1, p)) % p
    h = {k: v for k, v in h.items() if v}
    E = {(1, 0): {(1, 0): 1}, (0, 1): {(0, 1): 1}, (0, 0): ladd(h, {(0, 0): c0}, p)}
    lhs = osub(opow(E, p, p), E, p)
    rhs = {(p, 0): {(p, 0): 1}, (0, p): {(0, p): 1},
           (0, 0): ladd(lpow(h, p, p), {(0, 0): (pow(c0, p, p) - c0) % p}, p)}
    return osub(lhs, rhs, p) == {}

if __name__ == "__main__":
    for p in (5, 7, 11):
        ex = [-3, -2, -1, 1, 2, 3][: (6 if p > 5 else 5)]
        ex = [e for e in ex if e % p]
        for s in range(2):
            print("p=%d exps=%s ok=%s" % (p, ex, run(p, ex, s)))
    # control: exponent divisible by p breaks the formula (E_0^{p-1} kills f^p)
    print("control p=5 with f^5 term: ok=%s (expected False)" % run(5, [-2, 5], 0))
