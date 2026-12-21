"""Classical (Poisson) lift for the fold maps  p = z y + c(w),  w = g(z y)/z,  q = z + int_0^w c'(t) g'(p - c(t))/t dt
(c'(0) = 0, g(0) = 0, g'(0) = 1; Jacobian of (p, q) in (z, y) is z).  c = w^2 is the classical Airy pair.
Normalization s1 = 0 (theta = O(Z^2)), p0 = q0 = k1 = 0, lam0 = 1.  Builds, in Q[x1,x2,y1,y2] with {y_i, x_i} = 1,
  a = p/f^2, b = q/f, D = sigma + (N + n0)/f^4,  N = -3 Gamma - 3 Theta + p q + zeta f^2 V,
and checks polynomiality and the brackets {a,b} = 1, {D,f} = 1, {a,f} = {b,f} = 0, {D,a} = {D,b} = 0.
usage: python classical_lift.py "<c(w)>" v c2 [c3 ...]     (g = s + c2 s^2 + ... + last coefficient solved)"""
import sys, time, sympy as sp, flint
T0 = time.time()
z, y, w, s, t, Zs, pp = sp.symbols('z y w s t Z pp')
cw = sp.sympify(sys.argv[1], locals={'w': w}); v = sp.Rational(sys.argv[2])
cs = [sp.Rational(x) for x in sys.argv[3:] if not x.startswith('--')]; cl = sp.Symbol('cl')
g = s + sum(c*s**(i + 2) for i, c in enumerate(cs)) + cl*s**(len(cs) + 2)
gp = sp.diff(g, s); cp = sp.diff(cw, w)
R = lambda W, P: sp.integrate(sp.expand(sp.cancel(cp.subs(w, t)/t)*gp.subs(s, P - cw.subs(w, t))), (t, 0, W))
xi0 = -cw.subs(w, v)
sol = sp.solve(sp.expand(g.subs(s, xi0)/v + R(v, 0)), cl)
g = g.subs(cl, sol[0]); gp = sp.diff(g, s); z0 = g.subs(s, xi0)/v
wz = sp.expand(sp.cancel(g.subs(s, z*y)/z))
p = sp.expand(z*y + cw.subs(w, wz)); q = sp.expand(z + R(w, pp).subs({w: wz, pp: p}))
BETA = [x for x in sys.argv if x.startswith('--beta=')]
if BETA:                                   # target automorphism: p -> bp(p, q), q -> bq(p, q), e.g. --beta="P+Q**2;Q+(P+Q**2)**2"
    Ps, Qs = sp.symbols('P Q'); bp, bq = [sp.sympify(e, locals={'P': Ps, 'Q': Qs}) for e in BETA[0][7:].split(';')]
    p, q = sp.expand(bp.subs({Ps: p, Qs: q}, simultaneous=True)), sp.expand(bq.subs({Ps: p, Qs: q}, simultaneous=True))
    print('beta:', bp, ';', bq)
jac = sp.expand(sp.diff(p, y)*sp.diff(q, z) - sp.diff(p, z)*sp.diff(q, y))
form_z = sp.expand(p*sp.diff(q, z) - z*y); form_y = sp.expand(p*sp.diff(q, y))      # dGamma = p dq - xi dz
sub = lambda e: e.subs({z: t*z, y: t*y}, simultaneous=True)
Gam = sp.expand(sp.integrate(sp.expand(sub(form_z)*z + sub(form_y)*y), (t, 0, 1)))
br = lambda A, B: sp.cancel((sp.diff(A, y)*sp.diff(B, z) - sp.diff(A, z)*sp.diff(B, y))/z)
print('c =', cw, ' g =', g, ' z0 =', z0, ' xi0 =', xi0)
print('Jacobian = z:', jac == z, '  E p = p + {Gam,p}:', sp.expand(y*sp.diff(p, y) - p - br(Gam, p)) == 0,
      '  E q = {Gam,q}:', sp.expand(y*sp.diff(q, y) - br(Gam, q)) == 0, ' degrees in y:', sp.degree(p, y), sp.degree(q, y))
y0 = xi0/z0
assert sp.simplify(p.subs({z: z0, y: y0})) == 0 and sp.simplify(q.subs({z: z0, y: y0})) == 0
py, pz = sp.diff(p, y).subs({z: z0, y: y0}), sp.diff(p, z).subs({z: z0, y: y0})
dth = xi0/z0 - z0*pz/py                                  # theta'(z0) from F_0'(z0) = 0
e2, e3, tt = sp.symbols('e2 e3 tt')
th = e2*Zs**2 + e3*Zs**3
so = sp.solve([th.subs(Zs, z0) - xi0, sp.diff(th, Zs).subs(Zs, z0) - dth], [e2, e3])
th = th.subs(so) + tt*Zs**2*(Zs - z0)**2
ta = sp.solve(sp.integrate(th, (Zs, 0, z0)) + Gam.subs({z: z0, y: y0}), tt)[0]
th = sp.expand(th.subs(tt, ta)); print('theta =', th)
# ---- Poisson ring
ctx = flint.fmpq_mpoly_ctx.get(('x1', 'x2', 'y1', 'y2'), 'degrevlex')
x1, x2, y1, y2 = ctx.gens()
fq = lambda r: flint.fmpq(int(sp.Rational(r).p), int(sp.Rational(r).q))
def PB(A, B): return sum((A.derivative(2 + i)*B.derivative(i) - A.derivative(i)*B.derivative(2 + i) for i in range(2)), ctx.from_dict({}))
Z0 = fq(z0); Zp = x1*x2 + Z0; f = x1*Zp
V = x1**2*y1 - (2*x1*x2 + Z0)*y2
sig = (1/Z0 - 2/Z0**2*x1*x2)*y1 + 4/Z0**2*x2**2*y2
def ev1(e, X):                                           # univariate sympy poly in Z at X
    r = ctx.from_dict({})
    for c in sp.Poly(e, Zs).all_coeffs(): r = r*X + fq(c)
    return r
th1 = sp.expand(sp.cancel(th/Zs)); xi1 = ev1(th1, Zp) - f*x1*V
zpow = [ctx.from_dict({(0, 0, 0, 0): 1})]; ypow = [zpow[0]]
def ev2(e):
    P = sp.Poly(e, z, y); r = ctx.from_dict({})
    for (i, j), c in P.terms():
        while len(zpow) <= i: zpow.append(zpow[-1]*Zp)
        while len(ypow) <= j: ypow.append(ypow[-1]*xi1)
        r = r + zpow[i]*ypow[j]*fq(c)
    return r
P_, Q_, G_ = ev2(p), ev2(q), ev2(Gam)
print('{P,Q} = f^3:', PB(P_, Q_) == f**3, ' (%.0fs)' % (time.time() - T0), flush=True)
def divf(A, k):
    for _ in range(k):
        qq, rr = divmod(A, f)
        if rr != 0: return None
        A = qq
    return A
a, b = divf(P_, 2), divf(Q_, 1)
print('a, b polynomial:', a is not None, b is not None)
if a is None or b is None: sys.exit()
print('{a,b} = 1:', PB(a, b) == 1, '  terms', len(a), len(b), ' degrees', a.total_degree(), b.total_degree(), flush=True)
Th = sp.integrate(th, Zs); zeta = Zs*(Zs - z0)*(2*Zs - z0)/z0**2
N = G_*(-3) - ev1(Th, Zp)*3 + P_*Q_ + ev1(zeta, Zp)*f*f*V
n0 = fq(3*sp.integrate(th, (Zs, 0, z0)) + 3*Gam.subs({z: z0, y: y0}))   # = 0 by the area condition
ch = divf(N, 4)
print('N divisible by f^4:', ch is not None, flush=True)
if ch is None:
    for k in range(1, 4): print('   by f^%d:' % k, divf(N, k) is not None)
    sys.exit()
D = sig + ch
print('{D,f} = 1:', PB(D, f) == 1, ' {a,f} = 0:', PB(a, f) == 0, ' {b,f} = 0:', PB(b, f) == 0)
print('{D,a} = 0:', PB(D, a) == 0, ' {D,b} = 0:', PB(D, b) == 0, ' D terms', len(D), 'degree', D.total_degree(), ' (%.0fs)' % (time.time() - T0))
