"""Small independent symbolic checks, with k kept symbolic."""
import sympy as S
x,y,Z,k,v,P,Q,w,u,s=S.symbols('x y Z k v P Q w u s')
def zero(*expressions):
    for expr in expressions:
        if S.cancel(expr)!=0:
            raise AssertionError(S.factor(expr))

# x=x1, y=x2, v is an independent symbol for x^k, and Z=1+v*y.
dx=lambda p:S.diff(p,x)+k*v/x*S.diff(p,v)
dy=lambda p:S.diff(p,y)
Z0=1+v*y
f=x*Z0
V=(x*v,-Z0-k*v*y)
sigma=(k+2-(k+1)*Z0,(k+1)**2*v*y**2/x)
apply=lambda op,p:op[0]*dx(p)+op[1]*dy(p)
zeta=Z*(1-Z)*(1-(k+1)*Z)
zero(apply(V,f),apply(V,Z0)+v*Z0,apply(sigma,f)-1,
     f*apply(sigma,Z0)-zeta.subs(Z,Z0),V[0]*sigma[1]-V[1]*sigma[0]-1,
     dx(V[0])+dy(V[1]))
for i in range(2):
    zero(apply(sigma,V[i])-apply(V,sigma[i])+(k+1)*(k+2)*v*y/x*V[i])
U=S.cancel(zeta.diff(Z)+(k-1)*zeta/Z)
zero(U.subs(Z,0)-k,U.subs(Z,1)-k)
print('Vector fields, divergence, determinant and last coefficient verified for symbolic k.')
g=-(3*s**2+5*s**3)/2
gamma=s*g.diff(s)-g/2
G=2*S.integrate(g.diff(s).subs(s,P-u*u),(u,0,w))
G0=2*S.integrate(gamma.subs(s,-u*u),(u,0,1))
wc=S.cancel(g.subs(s,Z*y)/Z)
p=Z*y+wc**2
point={Z:1,y:-1}
zero(wc.subs(point)-1,p.subs(point),1+G.subs({P:0,w:1}),
     p.diff(Z).subs(point)-6,p.diff(y).subs(point)+8,G0-S.Rational(31,35))
def moment(expr):
    return sum(coef*k/(2*k+j) for (j,),coef in S.Poly(expr,Z).terms())
b=-Z+(1+3*k/4)*Z*(Z-1)
bump=Z*(Z-1)**2
zero(moment(bump)-2*k/((2*k+1)*(2*k+2)*(2*k+3)))
theta=S.cancel(b+(-G0-moment(b))*bump/moment(bump))
zero(theta.subs(Z,0),theta.subs(Z,1)+1,theta.diff(Z).subs(Z,1)-3*k/4,moment(theta)+G0)
print('Cubic seed, slope, and period verified for symbolic k.')
z=g.subs(s,P-w*w)/w
q=S.cancel(z+G)
zero(q.diff(w)+z/w)
psi=S.cancel(w*(q-Q))
assert S.degree(psi,w)==6
disc=S.factor(S.discriminant(psi,w))
prod=1
for root,e in [(0,2),(-S.Rational(3,5),1)]:
    A=2*S.integrate(g.diff(s).subs(s,P-(P-root)*u*u),(u,0,1))
    assert S.degree(A,P)==2
    prod*=(Q**2-(P-root)*A**2)**e
ratio=S.cancel(disc/prod)
assert ratio.is_Rational and ratio!=0
print('Sextic discriminant =',disc)
print('Critical value factorization verified, constant =',ratio)
print('PASS')

