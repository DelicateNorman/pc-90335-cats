"""Algebra and independent direct optimization. Run with assertions enabled."""
import math
from fractions import Fraction as Q
import sympy as sp
from scipy.optimize import minimize_scalar
assert __debug__

l,r,a,b=sp.symbols("l r a b")
u=1-l*l
h=l*l/(1+u)
G,D,H,L=1+u,6+h,1-h,l*(2-l)
def value(p,e,o):
    M=sp.Matrix([[2-e,-o],[-e/u,2-o/u]])
    result=M.inv()*sp.Matrix([p,p/u])
    assert sp.cancel(result[0]-u*result[1])==0
    return sp.factor(result[0])
def same(x,y):
    assert sp.cancel(x-y)==0
y=value(G*(1-h)/4,h*(1-l)/4,h*u/4)
same(y,2*u/(8-h*(2-l)))
Y=value(G*(1-l)*(r+a)/4,((1-b)*H+(1-l)*l*a)/4,u*(1+l*a)/4)
same(Y,G*(1-l)*(r+a)/(D+H*b-L*a))
same(Y.subs({r:1,a:0,b:0}),G*(1-l)/D)
v=(1+l)**2/(3+l)
w=4*l/(3+l)
P=Y.subs({r:sp.Rational(2,3),a:v,b:w})
same(P.subs(l,0),sp.Rational(1,3))
same(P.diff(l).subs(l,0),-sp.Rational(5,27))
same(v-sp.Rational(1,3),l*(5+3*l)/(3*(3+l)))
# A deliberate over-credit of the discarded component breaks the identity.
assert sp.cancel(value(G*(1-h)/4,h/4,h*u/4)-y)!=0
print("Symbolic two-bin inversion, old setting and leading deficit passed; false return rejected")

# No trial rate or optimality equation: search actual angular test and immediate weight.
def direct(alpha):
    x=alpha**2
    l=1/math.cosh(x)
    t=math.tanh(x)
    h=1/math.cosh(2*x)
    def peak(fun):
        v=minimize_scalar(lambda p:-fun(p),bounds=(0,1),method='bounded',
                          options={'xatol':1e-13})
        assert v.success
        return max(fun(0),fun(1),-v.fun)
    def branch(r):
        def rate(f):
            z=math.pi/2*f
            a=(math.sqrt((1-r)*(1-l))*math.cos(z)+math.sqrt(l)*math.sin(z))**2
            b=math.sin(z)**2
            p=(1+t*t)*(1-l)*(r+a)/4
            e=((1-b)*(1-h)+(1-l)*l*a)/4
            o=t*t*(1+l*a)/4
            return p/(2-e-o/t**2)
        return peak(rate)
    return peak(branch)
bounds=[26677,1054213,14247892,18129399,21481754,28551255,32623470,33328761]
for alpha,n in zip([.2,.5,1,1.1,1.2,1.5,2,3],bounds):
    actual=direct(alpha)
    assert n<actual*1e8<n+1,(alpha,n,actual)
    print("direct",alpha,format(actual,".11f"))
print("Independent optimizer inside all eight enclosures (diagnostic only)")
