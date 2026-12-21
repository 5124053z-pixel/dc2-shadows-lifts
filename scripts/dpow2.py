# Variant of dpow.py: python -I dpow2.py dumpfile p v c2 [c3 ...] [--addf2]
# Compares Dhat^p . 1 with D_c(x,0)^p (Xi = 0 slice), and decomposes the difference in powers of f.
import os, sys, pickle, runpy, flint
dumpf, P = sys.argv[1], int(sys.argv[2]); rest = [a for a in sys.argv[3:] if not a.startswith('--')]
ADDF2 = '--addf2' in sys.argv
dump = pickle.load(open(dumpf, 'rb'))
sys.argv = ['classical_lift.py', 'w**2'] + rest
G = runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'classical_lift.py'))
Dc = G['D']
ctx = flint.nmod_mpoly_ctx.get(('x1', 'x2'), modulus=P, ordering='degrevlex')
x1, x2 = ctx.gens()
def md(r): return (r[0] * pow(r[1], -1, P)) % P
def tp(dct): return ctx.from_dict({e: md(c) for e, c in dct.items()})
z0 = md(dump['z0']); iz0 = pow(z0, -1, P)
chat = {o: tp(c) for o, c in dump['c'].items()}
f = x1*(z0 + x1*x2)
if ADDF2: chat[0] = chat.get(0, ctx.from_dict({})) + f*f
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
root = ctx.from_dict({(e[0]//P, e[1]//P): c for e, c in dd.items()})
cd = {}
for e, c in Dc.to_dict().items():
    if e[2] == 0 and e[3] == 0:
        cd[(e[0], e[1])] = (int(c.p) * pow(int(c.q), -1, P)) % P
diff = root - ctx.from_dict(cd)
q = diff; coeffs = []
for k in range(80):
    if q == 0: break
    qq, rr = divmod(q, f)
    if any(e != (0, 0) for e in rr.to_dict()): coeffs = 'not a polynomial in f'; break
    coeffs.append(rr.to_dict().get((0, 0), 0)); q = qq
print('g =', G['g'], ' p =', P, ' p-th power:', ok, ' terms', len(dd), ' diff = 0:', diff == 0, ' as poly in f:', coeffs)
