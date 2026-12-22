"""Exact PBW checks.
Run python -I check_pbw.py 2; no modular sampling. --short skips the two long D checks.
"""
import sys, time, flint, sympy as sp
FAST = '--short' in sys.argv
if not __debug__:
    raise RuntimeError("assertions must be enabled")
from flint import fmpq
T0 = time.time()
def log(*a): print('[%6.1fs]' % (time.time() - T0), *a, flush=True)
s, Zs, tau, L, t = sp.symbols('s Z tau L t')
K = int(sys.argv[1])
assert K >= 2
d = 3; Z0s = z0s = sq = sp.Integer(1); sgn = 1
gs = -(3*s**2 + 5*s**3)/2
w0 = sgn*sq
e1 = gs.subs(s, -z0s) - w0*z0s
qq = z0s + 2*sp.integrate(sp.diff(gs, s).subs(s, -tau**2), (tau, 0, w0))
assert e1 == 0 and qq == 0
log('g =', gs, '| Z0 =', Z0s)
# seed classical functions p(z,y), q(z,y) for theta slope
zz, yy = sp.symbols('zz yy')
wcl = sp.cancel(gs.subs(s, zz*yy)/zz); pcl = sp.expand(zz*yy + wcl**2)
qcl = sp.expand(zz + 2*sp.integrate(sp.diff(gs, s).subs(s, pcl - tau**2), (tau, 0, wcl)))
pt = {zz: z0s, yy: -1}
assert pcl.subs(pt) == 0 and qcl.subs(pt) == 0
pz, py = sp.diff(pcl, zz).subs(pt), sp.diff(pcl, yy).subs(pt)
assert py != 0, 'p_y = 0 at the glue point'
slope = -K*Z0s**(K-1)*pz/py
log('p_z, p_y =', pz, py, '| theta\'(Z0) =', slope)
dgs = sp.expand(s*sp.diff(gs, s) - gs/2)
Gam0 = 2*sp.integrate(dgs.subs(s, -tau**2), (tau, 0, w0))      # Gamma-hat at the glue point (p0 = 0)
e1_, e2_, e3_ = sp.symbols('e1_ e2_ e3_')
th = e1_*Zs + e2_*Zs**2 + e3_*Zs**3
eqs = [th.subs(Zs, Z0s) + 1, sp.diff(th, Zs).subs(Zs, Z0s) - slope,
       sp.integrate(K*Zs**(2*K-1)*th, (Zs, 0, Z0s)) + Gam0]
ths = sp.expand(th.subs(sp.solve(eqs, [e1_, e2_, e3_], dict=True)[0]))
log('theta =', ths)
assert slope == 3*sp.Rational(K,4) and Gam0 == sp.Rational(31,35)
assert all(sp.simplify(item.subs(dict(zip([e1_,e2_,e3_],[ths.coeff(Zs,i) for i in (1,2,3)]))))==0 for item in eqs)
gco = [sp.Poly(gs, s).coeff_monomial(s**i) for i in range(d + 1)]
hs = sp.expand(2*sp.integrate(sp.diff(gs, s).subs(s, L + t**2*(s - L)), (t, 0, 1)))
hpoly = sp.Poly(hs, L); hj = {j: sp.Poly(hpoly.coeff_monomial(L**j), s) for j in range(d)}
dgs = sp.expand(s*sp.diff(gs, s) - gs/2)
fq = lambda r: fmpq(int(sp.Rational(r).p), int(sp.Rational(r).q))
ctx = flint.fmpq_mpoly_ctx.get(('x1', 'x2'), 'lex'); x1, x2 = ctx.gens()
ZERO = ctx.from_dict({}); ONE = ZERO + 1
Z0 = fq(Z0s); Z = Z0 + x1**K*x2; f = x1*Z; dx2 = -(Z + K*x1**K*x2)
def delta(c): return c.derivative(0)*x1**(K+1) + c.derivative(1)*dx2       # V(c)
assert delta(f) == 0 and delta(Z) == -x1**K*Z
def clean(A): return {k: c for k, c in A.items() if c != 0}
def mul(A, B):
    out = {}
    for i, ai in A.items():
        for j, bj in B.items():
            dd = bj; binom = 1
            for k in range(i + 1):
                if dd == 0: break
                out[i - k + j] = out.get(i - k + j, ZERO) + ai*dd*binom
                dd = delta(dd); binom = binom*(i - k)//(k + 1)
    return clean(out)
def add(A, B, cb=1):
    out = dict(A)
    for k, c in B.items(): out[k] = out.get(k, ZERO) + c*cb
    return clean(out)
def sc(A, c): return clean({k: u*c for k, u in A.items()})
def fn(e): return clean({0: e + ZERO})
def comm(A, B): return add(mul(A, B), mul(B, A), -1)
def polyZ(expr):
    r = ZERO
    for (i,), c in sp.Poly(expr, Zs).terms(): r = r + fq(c)*Z**i
    return r
def polyop(coeffs, X):
    r = {}
    for c in reversed(coeffs):
        r = mul(r, X) if r else {}
        if c != 0: r = add(r, fn(ONE*fq(c)))
    return r
def div_f(A, k=1):
    out = {}; fk = f**k
    for o, c in A.items():
        q_, r_ = divmod(c, fk)
        if r_ != 0: return None
        out[o] = q_
    return clean(out)
def size(A): return (max(A) if A else -1, sum(len(c) for c in A.values()), max((c.total_degree() for c in A.values()), default=0))
thZ = polyZ(ths); ThZ = polyZ(sp.integrate(K*Zs**(2*K-1)*ths, Zs))
hbar = f**(2*K+1); kq = fmpq(1, K)
xit = {0: Z**K*thZ - f**(K+1)*x1**K/2, 1: -f**(K+1)*kq}                 # rho(zy) = rho(d - hbar/(2z))
xi1 = {0: thZ - x1**(2*K+1)*Z/2, 1: -x1**(K+1)*Z*kq}                       # rho(y)
assert not add(mul(fn(Z**K), xi1), xit, -1)
dop = {0: Z**K*thZ, 1: -f**(K+1)*kq}                                  # rho(d)
assert not add(comm(dop, fn(Z**K)), fn(hbar), -1)
Wop = mul(xi1, polyop(gco[1:], xit))
P = add(mul(Wop, Wop), dop)
log('W', size(Wop), 'P', size(P))
Q = fn(Z**K); WP = Wop
for j in range(d):
    cj = [hj[j].coeff_monomial(s**i) for i in range(d)]
    if any(cj): Q = add(Q, mul(polyop(cj, xit), WP))
    if j < d - 1: WP = mul(WP, P)
log('Q', size(Q))
assert comm(P,Q)==fn(hbar)
a = div_f(P, K+1); b = div_f(Q, K)
assert a and b
log('a',size(a),'b',size(b))
assert comm(a,b)==fn(1)
assert not comm(a,fn(f)) and not comm(b,fn(f))
al=(K+2)-(K+1)*Z
be=(K+1)**2*x1**(K-1)*x2**2
sig = lambda u: u.derivative(0)*al + u.derivative(1)*be
assert sig(f)==ONE
zeta = Z*(1-Z)*(1-(K+1)*Z)
assert f*sig(Z)==zeta
e_ = -(K+1)*(K+2)*x1**(K-1)*x2
for v_i,sg_i in [(x1**(K+1),al),(dx2,be)]:
    assert sig(v_i)-delta(sg_i)==e_*v_i
log('[a,b]=1, [a,f]=[b,f]=0 and sigma identities OK')
eop = {1: e_}
def ads(A):
    out = {}
    for j, c in A.items():
        vc = sig(c)
        if vc != 0: out = add(out, {j: vc})
        if j >= 1:
            acc = {}
            for i in range(j): acc = add(acc, mul(mul({i: ONE}, eop), {j - 1 - i: ONE}))
            out = add(out, mul({0: c}, acc))
    return out
dgc = [sp.Poly(dgs, s).coeff_monomial(s**i) for i in range(d + 1)]
Gam = {}; X = Wop
for k in range(d + 1):
    dk = [sp.binomial(i, k)*dgc[i] for i in range(k, d + 1)]
    Gam = add(Gam, mul(X, polyop(dk, P)), fmpq(2, 2*k + 1))
    if k < d: X = add(mul(xit, X), mul(X, P), -1)
# Reverse the Euler expression under tau. W and P are tau-fixed.
Xrev = Wop
Grev = {}
xrev = add(dop,fn(f**(K+1)*x1**K/2))
for i in range(d+1):
    coeff=[sp.binomial(j,i)*dgc[j] for j in range(i,d+1)]
    Grev=add(Grev,mul(polyop(coeff,P),Xrev),fmpq(2,2*i+1))
    if i<d:
        Xrev=add(mul(Xrev,xrev),mul(P,Xrev),-1)
log("Gamma = tau(Gamma) for this example:",Gam==Grev)
Gam=sc(add(Gam,Grev),fmpq(1,2))
N = sc(add(Gam, fn(ThZ)), fmpq(-(2*K+1)))
N = add(N, sc(add(mul(P, Q), mul(Q, P)), fmpq(K, 2)))
N = add(N, {1: f**(K+1)*zeta*Z**(K-1)})
log('N', size(N))
corrected=add(N,fn(hbar),-fmpq(K,2))
chat=div_f(corrected,2*K+2)
assert chat is not None and mul(fn(f**(2*K+2)),chat)==corrected
assert not comm(chat,fn(f))
log("N-k*h/2 divisible by f^",2*K+2,"; [D,f]=1")
if not FAST:
    for name,op in [('a',a),('b',b)]:
        assert not add(ads(op),comm(chat,op))
        log("[D,%s]=0"%name)
log("PASS",K,"short" if FAST else "all six")
