# Classical moving maps (Kiselev, C.8): polynomiality for lambda=1+r^5 f(r), and the fibre over r=0.
from sympy import *
x,q,v,e,f,f1=symbols('x q v e f f1')   # v,e: symbols of V and D_0;  f=f(r), f1=f'(r) free symbols
y=2-3*x*q; r=x*y
print('det (v,d0 | px,pq) =',expand(3*x**2*(-3*q**2)-(2-6*x*q)*(1+3*x*q)/2))
Y=symbols('Y')
h0=1-Rational(15,4)*Y**2+Rational(9,8)*Y**3-Rational(99,32)*Y**2*(Y-2)**2
J=integrate(expand(h0),(Y,0,Y)); h0y=h0.subs(Y,y); Jy=J.subs(Y,y)
py=-v/(3*r); pr=e+y*(2-y)*(y-1)/(2*r)*py     # V=-3r d_y, D_0=d_r-y(2-y)(y-1)/(2r) d_y
def model(F,F1):
    lam=1+r**5*F; dlam=5*r**4*F+r**5*F1
    h=r**3*py+h0y; z=cancel((h**2-lam)/y); a=z**2+24*h; b=z**3+36*h*z+216*y
    s=cancel((a-24)/r**2); t=cancel(b/(5184*r))
    F0=(9*y*py+(9*y*h0y-15*Jy)/r**3-lam*z/r**3-4*s*t+144*t/r**2)/(5*r)+dlam*z/(12*r**3)
    return s,t,cancel(pr+F0)
S=model(f,f1); O=model(0,0)
print('denominators constant:',[not fraction(together(w))[1].free_symbols for w in S+O])
print('s,t agree mod r:',[fraction(cancel((S[i]-O[i])/r))[1].free_symbols==set() for i in (0,1)])
print('delta - e free of e:',expand(S[2]-e).has(e)==False)
s0,t0=O[0],O[1]
print('x=0:',factor(s0.subs(x,0)),'|',factor(t0.subs(x,0)))
sub={q:2/(3*x)}
print('y=0:',factor(cancel(s0.subs(sub))),'|',factor(cancel(t0.subs(sub))))
