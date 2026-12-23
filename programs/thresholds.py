"""Global slope and sign partitions. The main and appendix A share the same future flexible moment."""
from core import *
alpha=F(32,35)**4/(1+F(32,35)**4)
margin=1
for i in range(600):
    lo=5+F(i,200);hi=lo+F(1,200)
    loss=(1-p)/2*((lo-1)**(-2)-(15-lo)**(-2))*k/(1-T)/moment(hi-8)
    margin=min(margin,alpha/(hi*(hi-1))-loss)
assert margin>0
print('uniform spread log derivative lower on [-3,0]',I(margin))
def ratio(t):
    e=8+t
    return expbox(log((1+expbox((e-1)*log(F(8,7)*(1-1/e))))/2)/(e-1))
def tests(t):
    H=beta*c*(sol(d*t)[-1]-X)
    return ratio(t)*moment(t)/sol()[5]-1,H-F('.09'),H/(1+beta*sol(d*t)[-1])-F('.04')
for ix in range(3):
    a0=0;b0=F(3)
    for n in range(24):
        y=(a0+b0)/2;z=tests(y)[ix]
        if z.h<0:a0=y
        elif z.l>0:b0=y
        else:raise ArithmeticError
    assert tests(a0)[ix].h<0<tests(b0)[ix].l
    print('spread / transfer / purchase',ix,I(a0,b0))
# Pilot in every possible economy. Bound low news roots and cash.
ll=F('.9848');lh=F('.9852')
dlo=phi(F('-.03'));dhi=phi(F('.03'))
assert g/dhi>F('.488') and g/dlo<F('.497')
for n in range(4880,4970):
    t=I(F(n,10000),F(n+1,10000))
    for r,sg in [(ll,1),(lh,-1)]:assert (sg*(cond(t,r)+cond(t,upper(t,r)))).l>0
H=upper(I('.488','.497'),I(ll,lh))
Jlow=(1/lh+1/H.h)/2
cash=min(u*(tax-1)*g+f*(u*(tax+beta*X)*ll-X/(m*Jlow)) for u,tax in [(a,T),(1,T-F('.01'))] for f in [dlo,dhi])
print('uniform pilot cash lower',I(cash));assert cash>0
print('PASS. Global slopes, cutoffs and feasible experiment.')
rmin=-log(beta*c*xf(F(11))*moment(F(3)))
rmax=-log(beta*c*xf(F(5))*moment(F(-3)))
xmax=-100*log(g+c*xf(F(5)))
print('natural bounds and upper gap',rmin,rmax,xmax)
rmin.inside('-.033524','-.033523');rmax.inside('.028214','.028215');xmax.inside('2.7159','2.7160')
