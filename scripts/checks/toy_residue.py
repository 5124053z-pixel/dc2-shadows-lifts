# Toy check of the residue bookkeeping (Remark rem:beta): in A_1(F_p), with [d, x] = 1,
# classical symbol F0 = x^2 p0, eta_1 = r/x, classical Phi = F0(x, p - r/x) = x^2 p - r x.
# Quantum: T_{-eta}(x^2 d) = x^2 (d - r/x) = x^2 d - r x.  Compute (x^2 d - r x)^p.
# Twisted classical would be X^2 Xi - r^p X = X^2 Xi - r X.
from math import comb
def mul(A, B, p):
    # elements: dict (i, j) -> c meaning x^i d^j (normal ordered, x left)
    R = {}
    for (i, j), a in A.items():
        for (k, l), b in B.items():
            # d^j x^k = sum_s C(j,s) k!/(k-s)! x^{k-s} d^{j-s}
            ff = 1
            for s in range(0, min(j, k) + 1):
                if s > 0: ff = ff * (k - s + 1)
                c = a * b * comb(j, s) * ff % p
                if c:
                    key = (i + k - s, j + l - s)
                    R[key] = (R.get(key, 0) + c) % p
    return {k: v for k, v in R.items() if v}
for p in (5, 7, 11):
    for r in range(p):
        E = {(2, 1): 1}
        if r: E[(1, 0)] = (-r) % p
        P = {(0, 0): 1}
        for _ in range(p): P = mul(P, E, p)
        print(p, r, sorted(P.items()))
