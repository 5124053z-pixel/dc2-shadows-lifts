# Check (Remark after Theorem north4 of the paper): for the North element with g = s + 3 s^2 (z0 = 2, lambda0 = 1),
# compare Dhat^p . 1 (action on F_p[x1,x2]) with D_c(x,0)^p.  Usage: python -I dpow.py p
# Needs dump_1_0.pkl from: python scripts/dc2/gen.py 1 0 --dump of github.com/5124053z-pixel/commutator-one-pairs (run in this folder).
# Result 2026-12-21: p = 7, 11, 13 -> difference 0.  Control (Dhat + f^2) detects f^2 at p = 7.
# Test: for the North element (g = s+3s^2), is Dhat^p . 1 = D_c(x,0)^p (no shear phi_p(f)) ?
import os, sys, pickle, runpy, flint
P = int(sys.argv[1])
dump = pickle.load(open('dump_1_0.pkl', 'rb'))
sys.argv = ['classical_lift.py', 'w**2', '1']
G = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'classical_lift.py'))
Dc = G['D']; print('classical theta:', G['th'])
ctx = flint.nmod_mpoly_ctx.get(('x1', 'x2'), modulus=P, ordering='degrevlex')
x1, x2 = ctx.gens()
def md(r): return (r[0] * pow(r[1], -1, P)) % P
def tp(dct): return ctx.from_dict({e: md(c) for e, c in dct.items()})
z0 = md(dump['z0']); iz0 = pow(z0, -1, P)
chat = {o: tp(c) for o, c in dump['c'].items()}
al = iz0 - 2*iz0*iz0*x1*x2; be = 4*iz0*iz0*x2**2
dx2 = -(z0 + 2*x1*x2)
def Vop(h): return x1**2*h.derivative(0) + dx2*h.derivative(1)
def Dhat(h):
    out = al*h.derivative(0) + be*h.derivative(1)
    vj = h
    for j in range(max(chat) + 1):
        if j > 0: vj = Vop(vj)
        if j in chat: out = out + chat[j]*vj
    return out
h = ctx.from_dict({(0, 0): 1})
for i in range(P): h = Dhat(h)
dd = h.to_dict()
ok = all(e[0] % P == 0 and e[1] % P == 0 for e in dd)
print('p =', P, ' Dhat^p.1 terms', len(dd), ' is p-th power:', ok)
root = ctx.from_dict({(e[0]//P, e[1]//P): c for e, c in dd.items()})
# classical D at y = 0
cd = {}
for e, c in Dc.to_dict().items():
    if e[2] == 0 and e[3] == 0:
        cd[(e[0], e[1])] = (int(c.p) * pow(int(c.q), -1, P)) % P
dc0 = ctx.from_dict(cd)
diff = root - dc0
print('root - D_c(x,0):', diff if len(diff.to_dict()) < 30 else ('%d terms' % len(diff.to_dict())))
f = x1*(z0 + x1*x2)
# express diff as polynomial in f if possible
q = diff; coeffs = []
for k in range(60):
    if q == 0: break
    qq, rr = divmod(q, f)
    rc = rr.to_dict()
    if any(e != (0, 0) for e in rc): print('not a polynomial in f'); break
    coeffs.append(rc.get((0, 0), 0)); q = qq
print('diff as poly in f, coefficients:', coeffs)
