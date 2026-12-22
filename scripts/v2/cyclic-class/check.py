"""Exact checks and rational classification for cyclic Airy data. Python 3 + SymPy."""
import sympy as sp
s,u,x,Z,t,P,Q,w=sp.symbols('s u x Z t P Q w')
r,mu,ell=sp.symbols('r mu ell', nonzero=True)
R=sp.Rational

def ensure(*values):
    for a in values:
        if sp.cancel(a)!=0:
            raise AssertionError(sp.factor(a))

def integral(expr,z,lo,hi):
    prim=sp.Poly(expr,z).integrate().as_expr()
    return sp.expand(prim.subs(z,hi)-prim.subs(z,lo))

def G(g):
    return 2*integral(g.diff(s).subs(s,P-t*t),t,0,w)

def data(k,g,y0):
    """Return invariant data for an endpoint of M7; theta must satisfy M7 separately."""
    if not isinstance(k,int) or k<2:
        raise ValueError('k must be an integer >= 2')
    g=sp.Poly(g,s,domain=sp.QQ).as_expr()
    v=g.subs(s,y0)
    if not v or not sp.sympify(y0).is_Rational or g.subs(s,0) or g.diff(s).subs(s,0):
        raise ValueError('a rational cyclic endpoint with nonzero v is required')
    if y0+v*v or G(g).subs({P:0,w:v})+1 or not (1+2*v*g.diff(s).subs(s,y0)):
        raise ValueError('endpoint equations or slope condition failed')
    return k,sp.expand(g.subs(s,v*v*s)/v),v

def rational_equivalent(A,B):
    """Compare valid data triples over Q without factoring integers."""
    if A[:2]!=B[:2]:
        return False
    z=abs(B[2]/A[2])
    return all(sp.integer_nthroot(n,2*A[0]+1)[1] for n in (z.p,z.q))

def seed(d):
    if d<3:
        raise ValueError('d >= 3')
    a,b=sp.symbols('a b')
    g=a*s**2+b*s**3+sum(R(i-2,i+1)*s**i for i in range(4,d+1))
    ab=sp.solve((g.subs(s,-1)-1,G(g).subs({P:0,w:1})+1),(a,b))
    return g.subs(ab)

def example(k,g):
    g1=g.diff(s)
    gam=s*g1-g/2
    dy=1+2*g1.subs(s,-1)
    dz=-1+2*(-g1.subs(s,-1)-1)
    slope=-k*dz/dy
    theta=-Z+(1+slope)*Z*(Z-1)
    bump=Z*(Z-1)**2
    moment=lambda poly: integral(k*Z**(2*k-1)*poly,Z,0,1)
    theta=sp.expand(theta+(-2*integral(gam.subs(s,-t*t),t,0,1)-moment(theta))*bump/moment(bump))
    theta2=sp.expand(theta+bump*(Z-moment(bump*Z)/moment(bump)))
    delta=theta2-theta
    f=x*Z
    m=2*k+1
    H=sp.cancel(-integral(k*t**(2*k-1)*delta.subs(Z,t),t,0,Z)/f**m)
    assert sp.cancel(H.subs(Z,1+x**k*u)).is_polynomial(x,u)
    ensure(-f**m*H.diff(Z)/(k*Z**(k-1))+f**m*x*H.diff(x)/(k*Z**k)-Z**k*delta,
           x*H.diff(x)+m*H)
    # Check endpoint restrictions of p/f^(k+1), q/f^k in truncated series.
    # On D1 take x as local parameter with x2=2, nu=3. On D2 use Z, x1=2, nu=3.
    for which in (1,2):
        local=x if which==1 else Z
        cut=k+2
        def trunc(expr):
            terms=sp.Poly(expr,local).as_dict()
            return sum(c*local**i for (i,),c in terms.items() if i<cut)
        def mul(a,b):return trunc(a*b)
        def evaluate(poly,arg):
            out=0
            for c in sp.Poly(poly,s).all_coeffs():
                out=mul(out,arg)+c
            return out
        zbase=1+2*x**k if which==1 else Z
        xx=x if which==1 else 2
        y=trunc(theta.subs(Z,zbase)-3*xx**(k+1)*zbase/k)
        z=trunc(zbase**k)
        xi=mul(z,y)
        W=mul(y,evaluate(sp.cancel(g/s),xi))
        p=trunc(xi+mul(W,W))
        q=trunc(z+2*integral(mul(W,evaluate(g1,trunc(p-mul(W,W)*t**2))),t,0,1))
        if which==1:
            ensure(p+3*dy*x**(k+1)/k,trunc((q-2*k*x**k/dy)*x))
        else:
            ensure(p-Z**(k+1)*(theta.diff(Z).subs(Z,0)-3*R(2**(k+1),k)),
                   trunc((q-Z**k)*Z))

def run():
    if not __debug__:raise RuntimeError('assertions must be enabled')
    a=3*u/7-R(3,2)
    b=10*u/7-R(5,2)
    h=a*s**2+b*s**3+u*s**4
    ensure(h.subs(s,-1)-1,G(h).subs({P:0,w:1})+1,1+2*h.diff(s).subs(s,-1)+8*(u+7)/7)
    print('quartic parameter and excluded values OK')
    for d in range(3,9):
        g=seed(d)
        assert data(3,g,-1)==(3,g,1)
        # Check the two-variable quantum H generating function and Euler coefficients.
        gh=mu*r*g.subs(s,s/r**2)
        hfun=lambda g:2*integral(g.diff(s).subs(s,P+t**2*(s-P)),t,0,1)
        ensure(hfun(gh).subs({s:r**2*s,P:r**2*P},simultaneous=True)-mu/r*hfun(g),
               (s*gh.diff(s)-gh/2).subs(s,r**2*s)-mu*r*(s*g.diff(s)-g/2))
        for k in (2,3,4,7):
            A=data(k,g,-1)
            for v,eq in [(2,False),(-1,True),(R(-2,3)**(2*k+1),True)]:
                B=data(k,v*g.subs(s,s/v**2),-v**2)
                assert A[:2]==B[:2] and rational_equivalent(A,B)==eq
    print('scalings d=3..8 and 72 rational power-class comparisons OK')
    for d in (3,4,5):
        for k in (2,3,4,7):
            example(k,seed(d))
    print('12 polynomial gauges and 24 boundary restrictions OK')
    # Degree 24 collision, using the quartic data from the earlier k=3 experiment.
    g4=s**2+R(35,6)*(s**3+s**4)
    assert data(3,g4,-1)[1]==h.subs(u,R(35,6))
    assert not rational_equivalent(data(3,g4,-1),data(4,seed(3),-1))
    print('index-24 parameter check OK')
    # Ordinary scaling, with lambda' = ell^3 lambda/(mu r^2).
    l,z0,delta=sp.symbols('lambda z0 delta')
    ensure(ell**3*l/(mu*r**2)*(mu*z0)*(r*delta)**2-ell**3*l*z0*delta**2)
    print('ordinary cube-class scaling OK')
    print('PASS')
if __name__=='__main__':run()

