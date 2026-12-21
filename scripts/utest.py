"""Direct test of (U): T = theta0^p - theta0 = tw(theta0_c) + const, in the model
U = D(G_m x A^1): hbar = k, z = z, d = k(d_z + s) on the module F_p[z^{+-1}, k^{+-1}] twisted by s
(d_z -> d_z + s, s in F_p), theta = k d_k.  On this module Theta_1 = theta^p - theta = 0,
Z = z^p, Xi = d^p = K s (s^p = s), Hbar = K = k^p.  Claim: T.1 = -K^{-1} Gammahat(z^p, K s) + const.
usage: python utest.py p s c2 [c3 ...]   (g = t + c2 t^2 + ...)"""
import sys, numpy as np, sympy as sp
p = int(sys.argv[1]); sv = int(sys.argv[2]) % p
gco = [0, 1] + [sp.Rational(c) for c in sys.argv[3:]]
d = len(gco) - 1
t = sp.Symbol('t')
gt = sum(c*t**i for i, c in enumerate(gco))
gam = sp.expand(t*sp.diff(gt, t) - gt/2)
inv = lambda r: (int(sp.Rational(r).p) * pow(int(sp.Rational(r).q), -1, p)) % p
a_ = (d+1)*(2*d+1); m_ = d*(2*d+1)
ZL, ZH = -(a_+2)*p - 5, 5          # z exponents
KL, KH = -2*p - 5, (m_+2)*p + 5    # k exponents
NZ, NK = ZH - ZL + 1, KH - KL + 1
zi = np.arange(ZL, ZH+1, dtype=np.int64) % p
ki = np.arange(KL, KH+1, dtype=np.int64) % p
def zero(): return np.zeros((NZ, NK), dtype=np.int64)
def chk(v):
    assert not v[0].any() and not v[-1].any() and not v[:, 0].any() and not v[:, -1].any(), 'bounds'
def zsh(v, e):
    out = zero()
    if e >= 0: out[e:, :] = v[:NZ-e, :]
    else: out[:NZ+e, :] = v[-e:, :]
    return out
def ksh(v, e):
    out = zero()
    if e >= 0: out[:, e:] = v[:, :NK-e]
    else: out[:, :NK+e] = v[:, -e:]
    return out
def Dz(v): return zsh((v * zi[:, None]) % p, -1)
def Th(v): return (v * ki[None, :]) % p
h2 = inv(sp.Rational(1, 2))
def Dp(v):  # d' = d - hbar/(2z) = k(d_z + s) - k z^{-1}/2
    return ksh((Dz(v) + sv*v - h2*zsh(v, -1)) % p, 1)
def D(v): return ksh((Dz(v) + sv*v) % p, 1)
def poly(coeffs, op, v):  # sum c_i op^i v
    out = zero(); cur = v
    for i, c in enumerate(coeffs):
        if i: cur = op(cur)
        if c % p: out = (out + inv(c)*cur) % p
    return out
def W(v): return zsh(poly(gco, Dp, v), -1)
def P(v): return (W(W(v)) + D(v)) % p
gamc = [sp.Poly(gam, t).coeff_monomial(t**i) for i in range(d+1)]
def Gam(v):
    out = zero()
    for k in range(d+1):
        gk = [sp.binomial(i, k)*gamc[i] for i in range(k, d+1)]
        y = poly(gk, P, v)                      # gamma^{[k]}(P) v
        acc = zero()
        for i in range(k+1):                    # delta^k(W) = sum binom(k,i)(-1)^{k-i} d'^i W P^{k-i}
            u = y
            for _ in range(k-i): u = P(u)
            u = W(u)
            for _ in range(i): u = Dp(u)
            acc = (acc + inv(sp.binomial(k, i)*(-1)**(k-i))*u) % p
        out = (out + inv(sp.Rational(2, 2*k+1))*acc) % p
    return out
def th0(v): return (Th(v) - ksh(Gam(v), -1)) % p
# sanity: [theta0, P~] = P~ on a test vector
rng = np.random.default_rng(1)
tv = zero(); tv[-ZL-3:-ZL+1, -KL:-KL+3] = rng.integers(0, p, (4, 3))
lhs = (th0(P(tv)) - P(th0(tv)) - P(tv)) % p
print('p', p, 's', sv, 'g', gt, ' [theta0,P]=P on test vector:', not lhs.any())
one = zero(); one[-ZL, -KL] = 1
v = one
for _ in range(p): v = th0(v); chk(v)
T1 = (v - th0(one)) % p
# expected: -K^{-1} Gammahat(z^p, K s) + const
z, xi, x = sp.symbols('z xi x')
w = gt.subs(t, xi)/z; pp = xi + w**2
Gh = sp.expand(2*sp.integrate(gam.subs(t, pp - x**2), (x, 0, w)))
exp = zero()
for (ez, ex), c in sp.Poly(sp.expand(Gh*z**(a_+5)), z, xi).terms():
    ez -= a_+5
    # z^ez xi^ex -> z^{p ez} (k^p s)^ex, times -k^{-p}
    exp[p*ez - ZL, p*ex - p - KL] = (exp[p*ez - ZL, p*ex - p - KL] - inv(c)*pow(sv, ex, p)) % p
diff = (T1 - exp) % p
nz = np.argwhere(diff)
print('nonzero terms of T.1:', int(np.count_nonzero(T1)), ' of expected:', int(np.count_nonzero(exp)))
print('T.1 - expected: nonzero entries', [(int(a)+ZL, int(b)+KL, int(diff[a, b])) for a, b in nz[:10]], len(nz))
# control: drop the twist (use Gammahat(z^p, K s) without 1/K) -> should fail
