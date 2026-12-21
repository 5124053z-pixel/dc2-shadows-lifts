# Check of Step 4 (projective covariance) of Theorem southexact at the level of the scalar operators:
# with the decomposition Yhat = y* + tau E + gamma' ahat + gamma bhat, the vector identity
# Theta(Yhat[gamma, y*, E]) = Yhat[gamma/lam, y*, lam E] is equivalent to
#   Theta(ahat) = ahat~ / lam   and   bhat~ = mu ahat~ + lam Theta(bhat),  mu = lam'/lam,
# with Lam~ = Lam/lam^2, rho0~ = rho0/lam, rho1~ = rho1 - 2 mu, rho2~ = lam rho2, rho3~ = lam^2 rho3.
# Theta: tau = lam(c) s (s = tau~), d_tau -> lam^{-1} d_s, d_c -> d_c - mu s d_s - mu/2.
import sympy as sp
s, c = sp.symbols('s c')
F = sp.Function('F')(s, c)
L, r0, r1, r2, r3, lam = [sp.Function(n)(c) for n in ('L', 'r0', 'r1', 'r2', 'r3', 'lam')]
mu = sp.diff(lam, c)/lam
def bhat(G, tau, Dt, Dc, Lam, R0, R1, R2, R3):
    return (Dt(Lam/(2*tau)*Dt(G)) - (R0/tau + R1)*Dt(G) + R0/(2*tau**2)*G - Dc(G)/tau
            - R2*G - R3*tau/2*G + 3*Lam/(8*tau**3)*G)
Ds = lambda H: sp.diff(H, s)
Dcs = lambda H: sp.diff(H, c)
# Theta(bhat): coefficients functions of c, tau -> lam s
ThDt = lambda H: Ds(H)/lam
ThDc = lambda H: sp.diff(H, c) - mu*s*Ds(H) - mu/2*H
Thb = bhat(F, lam*s, ThDt, ThDc, L, r0, r1, r2, r3)
bt = bhat(F, s, Ds, Dcs, L/lam**2, r0/lam, r1 - 2*mu, lam*r2, lam**2*r3)
at = Ds(F) - F/(2*s)
print('bhat~ - mu ahat~ - lam Theta(bhat) =', sp.simplify(sp.expand(bt - mu*at - lam*Thb)))
