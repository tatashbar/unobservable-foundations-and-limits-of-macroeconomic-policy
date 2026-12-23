"""Rational interval tools for the staggered and mixed-price models."""
from bounds import *
from math import isqrt
from functools import lru_cache
from itertools import product
a,p,beta,g,T,B,d,hB=map(F,['.915','.08','.98','.33','.49','1.24','.12','-.4'])
m=1-p+p/a
c=1-g
E0=8
k0=(1-T)*7/(8*c)
w0=k0*c
uF=F('.8')
psi=k0*g*(1+uF)/2
lot=[(F('.99'),F(1,4)),(F(1),F(1,2)),(F('1.01'),F(1,4))]
k=(1-T)*F(7,8)*sum(w*e/(e-g) for e,w in lot)
M0=m*sum(w/(e-g) for e,w in lot)
X=B*M0
C=F(41,39)
cells=[(0,0,a,p)]+[(i,j,F(1),(1-p)/4) for i,j in product((-1,1),repeat=2)]
sm=F('.003')
panel=list(product([F(0),F('.01')],[F(0),sm],[F(0),sm],[g,g+sm]))
def tau(i,j,r,l,b,v):return T+(r if i else 0)+l*i+b*j-v*i*j
def phi(s=0,r=0):return (7*(1-T-(1-p)*r)+(1-p)*s)/(8*k)
def moment(t):
    return (p/a/(1-1/F(8))+(1-p)/2*(1/(1-1/(8+t))+1/(1-1/(8-t))))*k/(1-T)
def sq(x):
    x=box(x);assert x.l>0
    return I(F(isqrt(x.l*10**58//1),10**29),F(isqrt(x.h*10**58//1)+1,10**29))
def upper(t,r):return (sq(t*t+4*C*r*(t+r))-t)/2
def cond(t,x):return (1+t/x)*(1-x*x)
@lru_cache(None)
def stagger(t):
    assert isinstance(t,F)
    # Increasing r increases both quotes and strictly lowers their summed score.
    l,r=F('.95'),F(1)
    def score(v):return cond(t,v)+cond(t,upper(t,v))
    assert score(l).l>0>score(r).h
    for _ in range(80):
        y=(l+r)/2; z=score(y)
        if z.l>0:l=y
        elif z.h<0:r=y
        else:raise ArithmeticError('undetermined sign in bisection')
    x=I(l,r);y=upper(t,x)
    (cond(t,x)+cond(t,y)).zero()
    (y*(t+y)-C*x*(t+x)).zero()
    return x,y
def sol(s=0,r=0,G=g):
    f=phi(s,r);t=G/f
    x,y=stagger(t)
    J=(1/x+1/y)/2; M=m*J/f
    K=a*m*J*(T*x-(1-T)*t)/(1-beta*a*m*J*x)
    return f,t,x,y,J,M,K
def iroot(n,d):
    if d==1:return n
    low=0;high=1<<((n.bit_length()+d-1)//d)
    while high-low>1:
        mid=(low+high)//2
        if mid**d<=n:low=mid
        else:high=mid
    return low
def pw(x,t):
    x=box(x);t=F(t);assert x.l>0
    if t<0:return 1/pw(x,-t)
    r,s=t.numerator,t.denominator
    if s==1:return I(x.l**r,x.h**r)
    scale=10**29
    return I(F(iroot(x.l**r*scale**s//1,s),scale),F(iroot(x.h**r*scale**s//1,s)+1,scale))
def expbox(x):
    x=box(x);assert x.l>=-1 and x.h<=1
    y=I(1)
    for n in range(36,0,-1):y=1+x*y/n
    return y+I('-1e-28','1e-28')
def R(z,E):return pw(2-pw(z,1-E),1/(1-E))
def hours(z,r,E):return (pw(r,-E)+uF*pw(z,-E))/2
def U(z,G,E):
    r=R(z,E);D=hours(z,r,E)
    return log(z)-k0*((c*z+G)*D-(1+uF)/2)+psi*log(box(G)/g)
def xf(E):
    t=F(7,8)/(1-1/E)
    return pw((1+pw(t,1-E))/2,1/(E-1))
def xm(E,i):
    return pw((1+expbox((1-E)*i))/2,1/(E-1))
def xg(E,G):
    left,right=F('.993'),F('1.007')
    for _ in range(76):
        mid=(left+right)/2;v=R(mid,E)-c*mid-G
        if v.l>0:left=mid
        elif v.h<0:right=mid
        else:raise ArithmeticError('undetermined fiscal bisection')
    z=I(left,right);(R(z,E)-c*z-G).zero()
    return z
