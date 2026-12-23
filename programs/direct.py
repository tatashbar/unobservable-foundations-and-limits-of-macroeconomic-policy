"""Separate floating point reconstruction from demands, markup equations and cash flows.
Uses no other source file. These diagnostics do not replace the interval proofs.
"""
from itertools import product
from math import log,exp,sqrt
beta=.98
k0=.51*.875/.67
k=.51*.875*sum(e/(e-.33) for e in [.99,1,1,1.01])/4
X=1.24*(.92+.08/.915)*sum(1/(e-.33) for e in [.99,1,1,1.01])/4
def near(a,b):
    assert abs(a-b)<2e-10,(a,b)
def root(f,lo,hi):
    A=f(lo)
    assert A*f(hi)<=0,(A,f(hi))
    for _ in range(60):
        m=(lo+hi)/2
        if f(m)*A<=0:hi=m
        else:lo=m
    return (lo+hi)/2
def market(y,tau,gov,w,l,face,price,new,extra=0):
    c=y-gov
    rebate=tau*y-gov+price*new-face
    profit=(1-tau)*y-w*l
    near(c+price*new,w*l+profit+face+rebate)
    near(face+gov+rebate,tau*y+price*new)
    assert rebate>=extra-2e-10
    return rebate
def draw(theta,v,r=0,ell=0,b=0,G=.33):
    states=[(.08,.915,8,.49)]+[(.23,1,8+theta*i*j,.49+r+ell*i+b*j-v*i*j) for i,j in product([-1,1],repeat=2)]
    # b1 is the early effective price. Solve directly for the late effective price.
    def late(b1,news):
        def score(b2):
            P=sqrt(b1*b2)
            return sum(p*((1-tax)*(1-e)+e*k*(news/P-G)*P/b2) for p,u,e,tax in states)
        return root(score,.4,1.7)
    def early(b1):
        total=0
        for n in [.975,1.025]:
            b2=late(b1,n)
            P=sqrt(b1*b2)
            for p,u,e,tax in states:
                y=u*n/P;w=k*(y/u-G)
                total+=p*y/(y-u*G)*((1-e)*(1-tax)+e*w*P/b1)
        return total
    b1=root(early,.78,1.3)
    out=[]
    for n in [.975,1.025]:
        b2=late(b1,n); P=sqrt(b1*b2)
        for p,u,e,tax in states:
            y=u*n/P;h=u*n*(1/b1+1/b2)/2
            near(y,2*sqrt(u*n/(2*b1)*u*n/(2*b2)))
            out.append((p/2,y,y-u*G,u*G,tax,h,k*(y/u-G),P))
    return out
def moment(out):return sum(p/c for p,y,c,*_ in out)
def repayment(out,z):
    face=z/moment(out)
    return min(tax*y-gov+beta*c*moment(out)*face-face for p,y,c,gov,tax,*_ in out)
def audit(out,z):
    face=z/moment(out)
    for p,y,c,gov,tax,h,w,P in out:
        market(y,tax,gov,w,h,face,beta*c*moment(out),face)
for r,l,b,G in product([0,.01],[0,.003],[0,.003],[.33,.333]):
    U=draw(3,0,r,l,b,G);V=draw(-.4,0,r,l,b,G)
    for u,v in zip(U,V):
        for x,y in zip(u,v):near(x,y)
    audit(U,X);audit(V,X)
base=draw(3,0);m=moment(base);nom=sum(p/(P*c) for p,y,c,gov,tax,h,w,P in base)
assert .011951058<-log(beta*.67*nom)<.011951059
for t in [3,-.4]:
    E=8+t
    out=draw(t,.12 if t>0 else -.12)
    K=root(lambda z:repayment(out,z),1,3)
    audit(out,K)
    def excess(j,q):
        price=beta*(.67-j)*moment(out)
        return price*K/moment(out)-beta*.67*X-j-q
    trans=root(lambda x:excess(0,x),0,.3)
    buy=root(lambda x:excess(x,0),0,.15)
    for j,q in [(0,trans),(buy,0)]+([(0,.09),(.04,0)] if t>0 else []):
        price=beta*(.67-j)*moment(out);face=(beta*.67*X+j+q)/price
        assert face<=K/moment(out)+2e-10
        cash=market(1,.49,.33+j,k0*(.67-j),.9,1.24,price,face,q)
        near(cash,.16+beta*.67*X-1.24+q)
    # Relative prices from the two marginal costs in the flexible allocation.
    def index(d,f):return ((d**(1-E)+f**(1-E))/2)**(1/(1-E))
    cf=root(lambda c:index(k0*c/.51*E/(E-1),k0*.8*c/.51/.7)-1,.4,.95)
    jm=sum(p/(u*.51*(e-1)/(k*e)) for p,u,e in [(.08,.915,8),(.46,1,8+t),(.46,1,8-t)])
    spread=10000*log(cf*jm/(.67*m))
    gap=-100*log(cf+.33)
    def welfare(I=None,G=.33):
        def prices(c):
            P=1/(c+G) if I is None else .67*exp(-I)/c
            pf=.8*k0*c*P/(.51*.7)
            return P,pf
        c=root(lambda c:index(1,prices(c)[1])-prices(c)[0],.60,.73)
        P,pf=prices(c)
        if I is not None:near(-log(beta*P*c*nom)+log(beta*.67*nom),I)
        y=c+G;d=y/2*P**E;f=y/2*(P/pf)**E
        near(d+f*pf,y*P)
        hours=d+.8*f
        market(y,.49,G,k0*c,hours,1.24,beta*c*m,X/m)
        return log(c)-k0*hours+.9*k0*.33*log(G)
    delta=welfare(.01)-welfare(-.01)
    dg=welfare(G=.34)-welfare(G=.32)
    vals=(spread,gap,trans,buy,delta,dg)
    ref=(460.232092,-1.406849,.169639504,.055066904,.001338114,.001601632) if t>0 else (-36.150171,.249530,.067083279,.022914570,-.000922713,-.001103112)
    assert all(abs(x-z)<(1e-6 if j<2 else 1e-9) for j,(x,z) in enumerate(zip(vals,ref)))
    print('Direct reconstruction',t,*(format(x,'.9f') for x in vals))
print('PASS. Separate reconstruction of both household and treasury budgets, quotes and choices.')
