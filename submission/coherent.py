"""Use the full coherent vectors. No photon number truncation or symbolic yield as input."""
import mpmath as m
from itertools import product
m.mp.dps=90
Z=m.mpf(0)
one=m.mpf(1)
def check(x,msg):
    if not x: raise ArithmeticError(msg)
def close(x,y):
    check(abs(x-y)<m.mpf("1e-52"),(x,y))

# Each coordinate is a real coherent amplitude, not a Fock number.
def ov(a,b):
    return m.exp(-(a-b)**2/2)
def amp(bra,x):
    return m.fsum(c*ov(a,x) for c,a in bra)
def cat(a,e):
    q=1/m.sqrt(2*(1+e*ov(a,-a)))
    return [(q,a),(e*q,-a)]
def scale(v,a):
    return [(a*c,x) for c,x in v]
def ortho(a,b):
    dot=m.fsum(c*amp(b,x) for c,x in a)
    return scale(a+scale(b,-dot),1/m.sqrt(1-dot**2))
vac=[(one,Z)]
def norm(state):
    return m.fsum(c*d*m.fprod(ov(i,j) for i,j in zip(x,y))
                  for c,x in state for d,y in state)
def hit(state,j,bra):
    return [(c*amp(bra,x[j]),x[:j]+x[j+1:]) for c,x in state]
def split(state,j):
    return [(c,x[:j]+(x[j]/m.sqrt(2),)*2+x[j+1:]) for c,x in state]

def audit(a,e,mode,r=Z,angle=Z):
    A=cat(a,1);O=cat(a,-1);B=cat(m.sqrt(2)*a,1)
    L=amp(A,0)**2
    inp=cat(a,e)
    pair=[(u*v,((x+y)/m.sqrt(2),(x-y)/m.sqrt(2)))
          for (u,x),(v,y) in product(inp,repeat=2)]
    close(norm(pair),1)
    mass=[Z,Z,Z]  # amplified, even recycle, odd recycle
    def out(state,i):
        w=norm(state)
        close(w,norm(hit(state,0,[B,A,O][i])))
        check(w>=-m.eps**m.mpf(".5"),"negative mass")
        mass[i]+=w
    def recycle(z):
        yy=split(z,0)
        out(hit(yy,0,ortho(A,vac)),1)
        out(hit(yy,0,O),2)

    if mode=="full":
        out(hit(pair,1,ortho(vac,B)),0)
        fail=hit(pair,1,B)
        recycle(fail)
        if a==1 and e==1:
            bad=hit(split(fail,0),0,A)
            check(norm(bad)-norm(hit(bad,0,A))>m.mpf(".01"),"undetected vacuum leakage")
    else:
        Q=ortho(vac,A)
        yy=split(pair,1) # left, tap, reserve
        out(hit(hit(yy,1,O),0,vac),2)
        # The only possible reserve state on the immediate branch is vacuum.
        out(hit(hit(yy,1,scale(Q,m.sqrt(r))),1,vac),0)
        c=m.cos(angle);d=m.sin(angle)
        T=scale(Q,m.sqrt(1-r)*c)+scale(A,d)
        R=scale(Q,-m.sqrt(1-r)*d)+scale(A,c)
        test=hit(yy,1,T)
        out(hit(test,1,Q),0)
        recycle(hit(test,1,A))
        out(hit(hit(yy,1,R),0,ortho(vac,B)),1)
        close(norm(yy),sum(norm(hit(yy,1,w)) for w in
              (O,scale(Q,m.sqrt(r)),T,R)))
    check(sum(mass)<=1+m.mpf("1e-52"),"over-counted outcomes")
    return mass

def run(a):
    x=a*a;l=1/m.cosh(x);h=1/m.cosh(2*x);t=m.tanh(x)
    G=1+t*t;D=6+h;H=1-h;L=l*(2-l)
    def yield_of(mode,r=Z,angle=Z):
        rows=[audit(a,e,mode,r,angle) for e in (1,-1)]
        X=m.matrix([[2-rows[0][1],-rows[0][2]],[-rows[1][1],2-rows[1][2]]])
        y=m.lu_solve(X,m.matrix([u[0] for u in rows]))
        close(y[0],t*t*y[1])
        return rows[0],y[0]
    row,F=yield_of("full")
    for got,want in zip(row,(t*t/2,h*(1-l)/4,h*t*t/4)):close(got,want)
    close(F,2*t*t/(8-h*(2-l)))
    for r,angle in [(m.mpf(2)/3,m.atan(2*m.sqrt(l/(3*(1-l))))),
                    (one,m.pi/2),(one,Z),(Z,Z),(Z,m.pi/2),
                    (m.mpf(".31"),m.mpf("-.75"))]:
        row,Y=yield_of("router",r,angle)
        z=(1-r)*(1-l)
        b=m.sin(angle)**2
        v=(m.sqrt(z)*m.cos(angle)+m.sqrt(l)*m.sin(angle))**2
        for got,want in zip(row,(G*(r*(1-l)+(1-l)*v)/4,
                                   ((1-b)*H+l*v*(1-l))/4,
                                   t*t*(1+l*v)/4)):close(got,want)
        close(Y,G*(1-l)*(r+v)/(D+H*b-L*v))
        if r==m.mpf(2)/3:
            close(v,(1+l)**2/(3+l))
            close(b,4*l/(3+l))
            check(Y>G*(1-l)/D,"comparison with Titov")
        if r==1 and angle==0:close(Y,G*(1-l)/D)
    check(F>t*t/4,"comparison with Ferrari et al.")
for a in ("0.015625","0.2","0.6","1","1.1","1.2","1.5","2","3","5","-1","-2"):
    run(m.mpf(a))
print("12 amplitudes, two parities, 7 settings: 168 full coherent-state checks")
print("Branch probabilities, fidelities, POVM closure and two-bin yields passed")
print("Vacuum-contaminated even return rejected at amplitude 1")
