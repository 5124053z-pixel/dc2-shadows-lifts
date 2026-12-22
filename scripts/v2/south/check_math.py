"""Symbolic checks and exact regression cases. Run with python -I check_math.py."""
from pathlib import Path
import sys
from sympy import Matrix, Rational as Q, expand, symbols, sympify

sys.path.insert(0, str(Path(__file__).resolve().parent))
from south import T, W, bracket, equivalent, pairs, reduced, weighted


def check_wr(v, pi):
    v = list(map(sympify, v))
    assert expand(sum(pi[i, j]*W(v[i], v[j]) for i, j in pairs)) == 0


A, B, C, D, E, h = symbols("A B C D E h")
check_wr([1, T**2, T**3+B*T, T**5+5*B**2*T/3], bracket(0, -5*B/3, 1, -5)*h)
p = -9*A**2/2
v = [1, T**2+A*T, T**4-3*A*T**3+C*T, T**6-(C-3*p*A)*T**3-p*C*T]
check_wr(v, bracket(0, p, 1, -3)*h)
assert expand(v[2].diff(T).subs(T, -A/2) - C + 11*A**3/4) == 0
F, G = 5*D**2/3-15*E-10*B*C, 5*D*E/3-10*C**2
v = [T, T**3+B*T**2+C, T**4+D*T**2+E, T**6+5*B*T**5/2+F*T**2+G]
pi = bracket(10*C, -5*D/3, 1, -5)
assert expand(sum(pi[i, j]*W(v[i], v[j]) for i, j in pairs)-10*(B*E-C*D)*T) == 0
print("OK symbolic n=3 and both n=4 lists, including the residual constraint")


def example(n, j):
    r = Q(n+2, n-2*j-2)
    return ([1, T**(j+2), T**(n-j)+T, T**(n+2)-(j+1)*r*T**(j+3)/(j+3)],
            T**(n+1), bracket(0, 0, 1, -r))


def second_four(c):
    return ([T, T**3+c, T**4, T**6-10*c**2], T**5,
            c*bracket(10*c, 0, 1, -5))


def change(data, a, b):
    v, m, pi = data
    N = max(sympify(f).as_poly(T).degree() for f in v)
    L = Matrix([[0, 2, 1, 3], [2, 1, 0, 0], [1, 0, 1, 0], [0, 1, 0, 2]])
    t = Matrix([1, 2, -1, 4])
    def change_root(f):
        return a**(N-1)*sympify(f).subs(T, (T-b)/a)
    new_v = Matrix([[change_root(f) for f in v]])*L.inv()
    new_m = change_root(m) + (new_v*t)[0]
    return list(new_v), new_m, L*pi*L.T


examples = [example(n, j) for n in range(3, 10) for j in range((n-3)//2+1)]
examples += [second_four(1),
             ([1,T**2+2*T,T**4-6*T**3+5*T,T**6-113*T**3+90*T],
              T**5+3*T**3+T, bracket(0, -18, 1, -3)),
             ([T,T**3+T**2+1,T**4+T**2+1,
               T**6+Q(5,2)*T**5-Q(70,3)*T**2-Q(25,3)],
              T**5+T**2,bracket(10,-Q(5,3),1,-5))]
for data in examples:
    a, b = Q(-2, 3), Q(7, 5)
    new = change(data, a, b)
    d, f = weighted(data)
    e, g = weighted(new)
    assert d == e and f.keys() == g.keys()
    assert all(g[k] == (w, a**w*v) for k, (w, v) in f.items())
    assert equivalent(data, new)
print("OK", len(examples), "affine and weighted tests with n=3..9 and j=0..3")

one = second_four(1)
assert not equivalent(one, second_four(2))
assert equivalent(one, second_four(2), geometric=True)
assert equivalent(one, second_four(-8))
assert not equivalent(one, example(4, 0), geometric=True)
assert not equivalent(example(5, 0), example(5, 1))
for v, m, pi in [second_four(0), ([1,T**2,T**3,T**5],T**4,bracket(0,0,1,-5)),
                 ([1,T**2,T**3+T,T**5],T**4,bracket(0,0,1,-5)),
                 ([1,T**2,T**3+T,T**5],2*T**4,bracket(0,0,1,-5))]:
    try:
        reduced((v, m, pi))
    except ValueError:
        continue
    raise AssertionError("invalid input accepted")
print("OK rational descent, geometric comparison, distinct pivot lists and rejection tests")

x, q, r, z, a, b, X, Y = symbols("x q r z a b X Y", nonzero=True)
for j in range(5):
    R = sum((i+2)*x**i for i in range(j))
    c = x**-1 + R + x**j*q
    new_R = a*sympify(R).subs(x, a*X)+b if j else 0
    new_c = X**-1+new_R+X**j*Y
    sub = {X:x/a, Y:a**(j+1)*q+(b if not j else 0)}
    assert expand(new_c.subs(sub)-a*c-b) == 0
    w, new_w = -x**2*c.diff(x), -X**2*new_c.diff(X)
    assert expand(new_w.subs(sub)-w) == 0
    V = x**(j+2)*r + w*z
    V2 = (X**(j+2)*a*r + new_w*z/a**(j+1)).subs(sub)
    assert expand(V2**2 - V**2/a**(2*j+2)) == 0
    assert expand((x/a)**(2*j+2) - x**(2*j+2)/a**(2*j+2)) == 0
print("OK position and correction-term covariance for j=0..4")


from south import parameters
x = symbols("x")
for j in range(1, 6):
    n = 2*j+3
    v, m, pi = example(n, j)
    m += sum((i+1)*T**(n+1-i) for i in range(1, j+1))
    base = v, m, pi
    n0, j0, R = parameters(base)
    assert (n0, j0) == (n, j)
    assert R.subs(x, 0) == Q(-4, n)
    # Independent check at y_0=y_1=y_2=0, solving for y_3 at the root.
    # Here v_3 has no terms within j degrees of its leading term.
    s = symbols("s")
    U = 1+sum((i+1)**2*s**i for i in range(1, j+1))
    t = (U**Q(1,n)).series(s, 0, j+1).removeO()
    remainder = (t**j*(1-t)-s*sum(R.coeff(x,i)*s**i*t**(j-i)
                                  for i in range(j))).expand()
    assert all(remainder.coeff(s, i) == 0 for i in range(j+1))
    a, b = Q(-3, 2), Q(5, 7)
    new_n, new_j, new_R = parameters(change(base, a, b))
    assert (new_n, new_j) == (n, j)
    assert expand(new_R.subs(x, x/a)-a*R-b) == 0
print("OK forced R for j=1..5 by independent expansion and affine covariance")
