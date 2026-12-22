"""Exact algebra checks for the replacement of Section Moduli. Python 3 + SymPy."""
import sympy as m
from sympy import Rational as R

s,x,z,y,w,P,Q,T,S,a,b,c,r,mu=m.symbols('s x z y w P Q T S a b c r mu')

def check_zero(*args):
    for q in args:
        q=m.cancel(q)
        if q!=0:
            raise AssertionError(m.factor(q))

def integral(f, var, lo, hi):
    F=m.Poly(f,var).integrate().as_expr()
    return (F.subs(var,hi)-F.subs(var,lo)).expand()

def primitive(g):
    return 2*integral(g.diff(s).subs(s,P-x**2), x,0,w)

def G(G0,p0,w0):
    return G0.subs({P:p0,w:w0},simultaneous=True)

def endpoints(g):
    H=primitive(g)
    return [g.subs(s,-2*T-1)-T-1,G(H,T*T,T)-G(H,T*T,T+1)-1]

def delta(g,t,k):
    u=G(primitive(g),P,w)
    dg=g.diff(s).subs(s,-2*t-1)
    dp=1+2*(t+1)*dg
    dq=G(u.diff(P),t*t,t+1)*dp + G(u.diff(w),t*t,t+1)*dg
    return m.factor(dp-k*dq)

def degree_two():
    g=a*s+b*s**2
    H=primitive(g)
    A,V=m.linear_eq_to_matrix(endpoints(g),[a,b])
    check_zero(A.det()-2*(2*T+1)/3)
    co=m.solve(endpoints(g),[a,b],dict=True)[0]
    check_zero(co[a]-(4*T+1)/(2*(2*T+1)),co[b]-3/(2*(2*T+1)))
    h=g.subs(co)
    L=G(H.diff(P),T**2,T).subs(co)
    U=1+L*T/co[a]
    check_zero(U-(12*T**2+4*T+1)/(4*T+1))
    k=m.factor(T/co[a]/U)
    check_zero(delta(h,T,k)+4*(T+1)/((2*T+1)*(12*T**2+4*T+1)))
    x3=m.solve([e.subs(T,0) for e in endpoints(g+c*s**3)],[a,b],dict=True)[0]
    check_zero(x3[a]-R(1,2)-c/5,x3[b]-R(3,2)-6*c/5)
    print("OK symbolic d=2 chart, determinant, transverse derivative and d=3 exceptional chart")

def general_checks():
    g=sum(m.Symbol('c'+str(i))*s**i for i in range(1,9))
    H=primitive(g)
    psi=g.subs(s,P-w**2)+w*(H-Q)
    check_zero(psi.diff(w)-H+Q)
    # Check each degree separately, including the leading coefficient of F.
    rho=m.Symbol('rho')
    for d in range(2,9):
        g0=s**d
        F=G(primitive(g0),rho+w**2,w).expand()
        assert m.degree(F,w)==2*d-1
        check_zero(F+F.subs(w,-w), F.coeff(w,2*d-1)-
                   2*d*integral((1-x*x)**(d-1),x,0,1))
    h=mu*r*g.subs(s,s/r**2)
    check_zero(G(primitive(h),r**2*P,r*w)-mu*H)
    def quantum_coeff(g0):
        return 2*integral(g0.diff(s).subs(s,P+x**2*(s-P)),x,0,1)
    check_zero(quantum_coeff(h).subs({s:r**2*s,P:r**2*P},simultaneous=True)
               -mu/r*quantum_coeff(g))
    print("OK Psi', boundary leading terms, G and quantum h scaling up to d=8")

def gauge():
    u,x1,x2,z0,lam=m.symbols('u x1 x2 z0 lam')
    psi=1+u+3*u**4
    H=x2**3*psi.subs(u,x1*x2)
    vH=x1**2*H.diff(x1)-(z0+2*x1*x2)*H.diff(x2)
    h=m.cancel(-m.diff((u*(z0+u))**3*psi,u)/(lam*(u*(z0+u))**2))
    check_zero(vH-lam*x2**2*h.subs(u,x1*x2),
               integral(z**2*(z-z0)**2*h.subs(u,z-z0),z,0,z0))
    print("OK gauge sign and integral (symbolic z0, lambda)")

def check_example(g,t,s1):
    # Reconstruct theta from scratch; check (i)--(iii) on the fold polynomials.
    a1=g.diff(s).subs(s,0)
    p0=t*t
    v=t+1
    xi0=p0-v*v
    H=primitive(g)
    q0=G(H,p0,t)
    check_zero(t-a1*s1,g.subs(s,xi0)-v,q0-1-G(H,p0,v))
    k=m.cancel(s1/(1+s1*G(H.diff(P),p0,t)))
    W=m.cancel(g.subs(s,z*y)/z)
    p=(z*y+W**2).expand()
    q=(z+G(H,p,W)).expand()
    E=p-k*q
    assert E.diff(y).subs({z:1,y:xi0})!=0
    check_zero(E.diff(y).subs({z:1,y:xi0})-delta(g,t,k))
    check_zero(E.diff(y).subs({z:0,y:s1}),E.diff(z).subs({z:0,y:s1}))
    dY=m.cancel((-E.diff(z)/E.diff(y)).subs({z:1,y:xi0}))
    ga=s*g.diff(s)-g/2
    rhs=2*integral(ga.subs(s,p0-x*x),x,v,t)
    theta=z*s1+a*z**2+b*z**3+c*z**4
    AA,bb=m.linear_eq_to_matrix([theta.subs(z,1)-xi0,
        theta.diff(z).subs(z,1)-xi0-dY,integral(theta,z,0,1)-rhs],[a,b,c])
    theta=theta.subs(dict(zip([a,b,c],AA.inv()*bb)))
    Y=m.cancel(theta/z)
    for z0 in (0,1):
        point={z:z0,y:Y.subs(z,z0)}
        check_zero(p.subs(point)-p0,q.subs(point)-q0,
                   (E.diff(z)+E.diff(y)*Y.diff(z)).subs(point))
    check_zero(integral(theta,z,0,1)-rhs,theta.diff(z).subs(z,0)-s1)
    print("OK d=%d T=%s S=%s k1=%s Delta=%s theta=%s"%
          (m.degree(g,s),t,s1,k,delta(g,t,k),theta))

if __name__=="__main__":
    degree_two()
    general_checks()
    gauge()
    # Table in paper 1. Coefficients, v, s1 and z0 are in the original units.
    rows=[(s+3*s**2,1,0,2),(s+R(3,5)*s**2,2,1,R(6,5)),
          (s+R(4,15)*s**2,3,R(1,2),R(35,9)),
          (s+s**2+R(10,51)*s**3,2,1,R(6,17)),
          (s+s**2+R(5,48)*s**3,2,0,R(8,3)),
          (s-5*s**3,1,0,4),(s+7*s**4,1,0,6)]
    for g,v,s1,z0 in rows:
        diff=m.sympify(v-s1)
        check_example(g.subs(s,diff**2*s)/(z0*diff),s1/diff,z0*s1/diff**2)
    cubic=-(3*s**2+5*s**3)/2
    check_zero(delta(cubic,0,S)+8+17*S/2)
    for ss in [0,1,-2]:
        check_example(cubic,0,ss)
    check_example(R(15,2)*s*(s-1)**2,-1,-R(2,15))
    print("All exact algebra checks passed.")

