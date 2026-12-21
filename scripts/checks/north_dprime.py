# Restriction of b_c, a_c to D' = {Z=0}: substitute x2 = -z0/x, check dependence on u = x^3 kappa only
import os, sys, runpy, sympy as sp
sys.argv = ['classical_lift.py', 'w**2'] + sys.argv[1:]
G = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'classical_lift.py'))
f, a, b, D = G['f'], G['a'], G['b'], G['D']
z0 = sp.Rational(G['z0'])
x, p1, p2, u = sp.symbols('x p1 p2 u')
def tosym(P):
    return sum(sp.Rational(int(c.p), int(c.q))*x**e[0]*(-z0/x)**e[1]*p1**e[2]*p2**e[3] for e, c in P.to_dict().items())
kap = x*p1 - (-z0/x)*p2
# p1 = (u/x^3 + x2 p2)/x  -> from kappa = u/x^3
p1sub = (u/x**3 + (-z0/x)*p2)/x
for nm, P, wgt in [('b', b, 1), ('a', a, 2)]:
    e = sp.expand(sp.together(tosym(P).subs(p1, p1sub)))
    e = sp.expand(sp.cancel(e*x**wgt))
    print(nm, '* x^%d on D\' =' % wgt, sp.factor(e), '| free symbols', e.free_symbols)
    if nm == 'b': Bu = e
    else: Au = e
c0 = sp.expand(2*Au*sp.diff(Bu, u) - sp.diff(Au, u)*Bu)
print('2AB\'-A\'B =', c0)
Rr = sp.cancel(Au/Bu**2); print('R = A/B^2 =', Rr, ' degree', max(sp.degree(sp.numer(sp.together(Rr)), u), sp.degree(sp.denom(sp.together(Rr)), u)))
