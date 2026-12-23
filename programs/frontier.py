"""Exact arithmetic for the five-state, two-sector economy. No simulation."""
from bounds import F, I, log, root, box
from itertools import product
a,p,beta,g,T,B,d,h,q,j=map(F,['.915','.08','.98','.33','.49','1.24','.12','-.4','.09','.04'])
m=1-p+p/a
L,H=F('.99'),F('1.01')
lot=[(L,F(1,4)),(F(1),F(1,2)),(H,F(1,4))]
cells=[(0,0,a,p)]+[(i,n,F(1),(1-p)/4) for i,n in product((-1,1),repeat=2)]
def M(z,G):return m*sum(w/(e*z-G) for e,w in lot)
def f(z,G):return 1/sum(w*e/(z*e-G) for e,w in lot)
k=(1-T)*F(7,8)/f(F(1),g)
X=B*M(F(1),g);Q=beta*M(F(1),g)*(1-g)
def price(r,G,hb):
    rhs=(7*(1-T-(1-p)*r)+(1-p)*hb)/8
    z=root(lambda x:k*f(x,G)-rhs,F('.8'),F('1.25'))
    (k*f(z,G)-rhs).zero()
    return z
def tau(i,n,r,l,b,v):return T+(r if i else 0)+l*i+b*n-v*i*n
def flex(t,r,l,b,G):
    cs=[u*(1-tau(i,n,r,l,b,0))*(1-1/(8+t*i*n))/k for i,n,u,w in cells]
    J=sum(w/c for c,(_,_,_,w) in zip(cs,cells))
    reb=[tau(i,n,r,l,b,0)*(c+G*u)-G*u+beta*X*c-X/J for c,(i,n,u,w) in zip(cs,cells)]
    return cs,J,reb
def cap(z,G):
    y=z*L
    return M(z,G)*a*(T*y-G)/(1-a*beta*(y-G)*M(z,G))
def cash(z,G,r,l,b,v,K):
    for i,n,u,w in cells:
        for e,_ in lot:
            Y=z*e*u;C=Y-G*u
            yield tau(i,n,r,l,b,v)*Y-G*u+beta*K*C-K/M(z,G)
def budget(Y,C,G,t,u,A,Q0,nextface,rebate):
    wage=k*C/u;profit=(1-t)*Y-wage*Y
    box(C+Q0*nextface-wage*Y-profit-A-rebate).zero()
    box(A+G+rebate-t*Y-Q0*nextface).zero()
    box(Y-G-C).zero()
def test(t):
    cs,J,_=flex(t,0,0,0,g)
    c=cs[-1];y=c+g
    rn=-log(beta*c*J);x=-100*log(y);spread=log(beta*c*J/Q)
    gain=log(c/(1-g))-k*(y-1)
    v=d if t>=0 else -d
    z=price(0,g,t*v);K=cap(z,g);M1=M(z,g)
    ht=beta*(1-g)*(K-X);hg=ht/(1+beta*K)
    print('theta',t)
    for label,n in [('Y*',y),('natural',rn),('spread bp',spread*10000),('gap',x),
        ('reset welfare',gain),('z fiscal',z),('K',K),('transfer',ht),('purchase',hg),('total due basis',B+ht)]: print(label,box(n))
    assert T*y-g+beta*X*c-B>0
    for i,n,u,w in cells:
        for e,_ in lot:
            Y=z*e*u;C=Y-u*g;face=K/M1;P=beta*C*M1
            tv=tau(i,n,0,0,0,v)
            R=tv*Y-u*g+P*face-face
            if not i and e==L:R.zero()
            else: assert R.l>0
            budget(Y,C,u*g,tv,u,face,P,face,R)
    for buy,transfer in [(0,ht),(hg,0)]+([(0,q),(j,0)] if t==3 else []):
        C=1-g-buy;P=beta*C*M1
        new=(beta*X*(1-g)+buy+transfer)/P
        rebate=T-g+beta*X*(1-g)-B+transfer
        budget(F(1),C,g+buy,T,1,B,P,new,rebate)
        slack=K/M1-new
        if isinstance(transfer,I) or isinstance(buy,I):slack.zero()
        else:
            assert slack.l>0
            print('issue',buy,transfer,'price',P,'face',new,'slack',slack)
    def utility(v):
        z=price(0,g,t*v)
        return sum(w*(log(e*z-g)-k*e*z) for e,w in lot)
    diff=beta*(utility(F('.01'))-utility(F('-.01')))
    print('signed reform welfare difference',diff)
    return spread,x,ht,hg,gain,diff
print('k',I(k),'X',I(X),'historical rate',-log(Q))
# Global deviations in each sector. Likelihood ratio bound for tilted weights.
ratio=F(25,22)*(1-T+F('.126'))/(1-T-F('.136'))
assert ratio<F(49,25)
# Worst credit feasibility bound at z=1. Increasing in z.
K0=cap(F(1),g)
assert (1-a)*(T-g/L+beta*K0*(1-g/L))>d
print('credit available floor',I((1-a)*(T-g/L+beta*K0*(1-g/L))))
# Test all 16 announced fiscal regimes, all 15 realizations. Flexible rebates
# are enclosed on a partition of the entire admissible contrast interval.
small=F('.003')
regimes=list(product([F(0),F('.01')],[F(0),small],[F(0),small],[g,g+small]))
minstick=minflex=F(10)
for r,l,b,G in regimes:
    z=price(r,G,0)
    minst=min(v.l for v in cash(z,G,r,l,b,0,X))
    minstick=min(minstick,minst)
    for i,n,u,w in cells:
        tv=tau(i,n,r,l,b,0)
        for e,_ in lot:
            Y=z*e*u;C=Y-G*u
            R=tv*Y-G*u+beta*C*X-X/M(z,G)
            budget(Y,C,G*u,tv,u,X/M(z,G),beta*C*M(z,G),X/M(z,G),R)
    for step in range(-48,48):
        t=I(F(step,16),F(step+1,16))
        cs,J,reb=flex(t,r,l,b,G)
        minflex=min(minflex,min(v.l for v in reb))
print('historical and flexible rebate lower bounds',I(minstick),I(minflex))
assert minstick>0 and minflex>0
# The baseline event has incoming B instead of X/J when quotes are canceled.
assert min(T*(g+c)-g+beta*X*c-B for c in [F('.51')*F(4,5)/k])>0
for s in [F('-.03'),F('.03')]:
    z=price(0,g,s)
    print('reform z',z)
lo=price(0,g,F('-.03')).l;hi=price(0,g,F('.03')).h
# Keeping dependence between the cash flows and the face avoids interval overestimation.
safe=cap(lo,g)-X
assert safe>0 and (1-a)*(T-g/(L*lo)+beta*X*(1-g/(L*lo)))>F('.01')
assert k*(hi*H-g)<1
print('safe reform buffer in normalized units',I(safe))
A=test(F(3));D=test(h)
print('differences',10000*(A[0]-D[0]),D[1]-A[1],100*(A[2]-D[2]),100*(A[3]-D[3]))
assert (A[0]-D[0]).l>F('.02') and (D[1]-A[1]).l>F('1.5')
assert (A[2]-D[2]).l>F('.10')
assert A[2].l>q+F('.01') and D[2].h<q-F('.01')
assert A[3].l>j+F('.01') and D[3].h<j-F('.01')
assert A[0].l>0>D[0].h and A[1].h<0<D[1].l
assert A[4].l>0>D[4].h and A[5].l>0>D[5].h
assert (beta*a*m)**600<F('1e-20')
# Worst regret for signed reform and common welfare check
def W(s):
    z=price(0,g,s)
    return sum(w*(log(e*z-g)-k*e*z) for e,w in lot)
print('welfare minimax regret',beta*(W(F('.03'))-W(0)))
# Stagger contracts from the next date. News n=1+/-eta.
eta=F('.00005'); fac=(1+eta)/(1-eta)
def zband(z): return z.l/fac,z.h*fac
floor=F(10)
for r,l,b,G in regimes:
    zl,zh=zband(price(r,G,0))
    for i,n,u,w in cells:
        floor=min(floor,u*(tau(i,n,r,l,b,0)*zl*L-G+beta*X*(zl*L-G))-X/M(zh,G))
print('staggered historical rebate lower',I(floor));assert floor>0
for t in [F(3),h]:
    v=d if t>0 else -d
    zl,zh=zband(price(0,g,t*v))
    def bound(i,n,u):return M(zh,g)*u*(tau(i,n,0,0,0,v)*zl*L-g)/(1-M(zh,g)*u*beta*(zl*L-g)) if M(zh,g)*u*beta*(zl*L-g)<1 else F(1000)
    Klow=min(bound(i,n,u) for i,n,u,w in cells)
    assert Klow>0
    Hlow=beta*(1-g)*(Klow-X)
    print('staggered',t,'transfer lower',I(Hlow),'purchase lower',I(Hlow/(1+beta*Klow)))
    if t==3:
        assert Hlow>D[2].h+F('.10') and Hlow/(1+beta*Klow)>j+F('.01')
    # Exact upper/lower bounds on utility difference from relative prices and output
    def bandW(v):
        l,r=zband(price(0,g,t*v))
        Dmax=1+(fac-1)**2/2
        low=sum(w*(log(e*l-g)-k*e*r*Dmax) for e,w in lot)
        up=sum(w*(log(e*r-g)-k*e*l) for e,w in lot)
        return I(low.l,up.h)
    diff=beta*(bandW(F('.01'))-bandW(F('-.01')))
    print('staggered signed reform difference',diff)
    assert diff.l>0 if t>0 else diff.h<0
zl,zh=zband(price(0,g,0))
print('staggered common rate',I((-log(beta*(1-g)*M(zl,g))).l,(-log(beta*(1-g)*M(zh,g))).h))
assert (1-T)*(1-g)<1
for v in (F('-.03'),F('.03')):
    zl,zh=zband(price(0,g,v))
    assert a*(T*L*zl-g+beta*X*(L*zl-g))-X/M(zh,g)>0
    assert (T-F('.01'))*L*zl-g+beta*X*(L*zl-g)-X/M(zh,g)>0
print('PASS. Exact tests and outward enclosures.')
