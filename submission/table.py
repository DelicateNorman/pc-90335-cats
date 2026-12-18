"""Directed enclosures for the displayed rate bounds using python-flint."""
from flint import arb, ctx
ctx.prec = 192
def clamp(q,a,b):
    # Use exact interval comparisons, no midpoint selection.
    if q<a: return a
    if q>b: return b
    if a<q and q<b: return q
    raise ArithmeticError("undecided endpoint")
def line(alpha):
    x=arb(alpha)**2
    l=1/x.cosh();h=1/(2*x).cosh();u=x.tanh()**2
    G=1+u;D=6+h;H=1-h;L=l*(2-l)
    F=2*u/(8-h*(2-l))
    a=(1+l)**2/(3+l);b=4*l/(3+l)
    P=G*(1-l)*(arb(2)/3+a)/(D+H*b-L*a)
    def objective(y):
        A=G*(1-l)+y*L
        B=y*H
        assert 0<A<G and B>0
        left=A*l-B
        if left<0:left=arb(0)
        elif not left>0: raise ArithmeticError("endpoint")
        right=(A-B+((A-B)**2+4*A*B*(1-l)).sqrt())/2
        opt=(G*l*B/(G/A-1)).sqrt()-B
        w=clamp(opt,left,right)
        return G*(1-l)+w*(1-G/A)+G*l*w/(w+B)-y*D
    lo=0;hi=2**39
    for i in range(39):
        m=(lo+hi)//2
        out=objective(arb(m)/2**40)
        if out>0:lo=m
        elif out<0:hi=m
        else:raise ArithmeticError("inconclusive")
    assert hi==lo+1 and objective(arb(lo)/2**40)>0 and objective(arb(hi)/2**40)<0
    R=arb(lo)/2**40+arb("0 +/- 1")/2**40
    def digits(q):
        i=int(float(q)*10**8)
        assert i<q*10**8<i+1
        return "0.%08d"%i
    assert P>G*(1-l)/D and F>u/4
    print(alpha,*(digits(v) for v in (u/4,G*(1-l)/D,F,P,R)))
print("alpha   FLTP        Titov       Full        Three       Optimized")
for z in ["0.2","0.5","1","1.1","1.2","1.5","2","3"]:
    line(z)
print("Every printed rate is rounded DOWN; add 1e-8 for an upper enclosure of that formula.")
