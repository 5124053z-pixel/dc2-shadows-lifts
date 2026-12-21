# Check of the gauge lemma (Theorem southexact, Step 3): with the decomposition
#   Yhat = y* + tau E + gamma' ahat + gamma bhat,
# changing (y*, E) -> (y* + a1 gamma + b1 gamma', E + al gamma + be gamma') and shifting d -> d + dS
# should map Yhat_old to Yhat_new.  Coefficient of gamma': S_tau = tau be + b1.
# Coefficient of gamma: need T_S(bhat_old) = bhat_new + a1 + tau al.
import sympy as sp
t, c = sp.symbols('tau c')
F = sp.Function('F')(t, c)
L, r0, r1, r2, r3, a1, b1, al, be = [sp.Function(n)(c) for n in ('L', 'r0', 'r1', 'r2', 'r3', 'a1', 'b1', 'al', 'be')]
def bhat(G, Lam, R0, R1, R2, R3, St=0, Sc=0):
    Dt = lambda H: sp.diff(H, t) + St*H
    Dc = lambda H: sp.diff(H, c) + Sc*H
    return (Dt(Lam/(2*t)*Dt(G)) - (R0/t + R1)*Dt(G) + R0/(2*t**2)*G - Dc(G)/t
            - R2*G - R3*t/2*G + 3*Lam/(8*t**3)*G)
d = lambda u: sp.diff(u, c)
R0n = r0 - L*b1
R1n = r1 - L*be
R2n = r2 + a1 + d(b1) + r1*b1 + r0*be - L*be*b1
R3n = r3 + 2*al + d(be) + 2*r1*be - L*be**2
St = t*be + b1
kp = L*b1**2/2 - r0*b1
Sc = t**2*d(be)/2 + t*d(b1) + kp
print('closed:', sp.simplify(sp.diff(St, c) - sp.diff(Sc, t)))
lhs = bhat(F, L, r0, r1, r2, r3, St, Sc)
rhs = bhat(F, L, R0n, R1n, R2n, R3n) + (a1 + t*al)*F
print('T_S(bhat_old) - bhat_new - (a1 + tau al) =', sp.simplify(sp.expand(lhs - rhs)))
# also check ahat: T_S(ahat) = ahat + S_tau  (trivial)
