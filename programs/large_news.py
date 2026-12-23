from core import *
def slope(t,l,h):
    def q(x):return 1/x-x
    # The bounds library uses nonnegative integer powers only
    def w(x):return t*(1+1/(x*x))+2*x
    A=w(l);D=w(h); b=t+2*h; e=C*(t+2*l)
    rhs=C*l-h
    lp=(b*(q(l)+q(h))-D*rhs)/(b*A+D*e)
    hp=(e*(q(l)+q(h))+A*rhs)/(b*A+D*e)
    J=(1/l+1/h)/2; Jp=-(lp/(l*l)+hp/(h*h))/2
    num=J*(T*l-(1-T)*t);den=1-beta*a*m*J*l
    nprime=Jp*(T*l-(1-T)*t)+J*(T*lp-(1-T))
    dprime=-beta*a*m*(Jp*l+J*lp)
    return num,den,a*m*(nprime*den-num*dprime)/(den*den),lp,hp
min_t=g/phi(3*d);max_t=(g+sm)/phi(-3*d,F('.01'))
print('t range',I(min_t,max_t))
for n in range(44,58):
    t=I(F(n,100),F(n+1,100))
    for r,sg in [(F('.982'),1),(F('.988'),-1)]:
        assert (sg*(cond(t,r)+cond(t,upper(t,r)))).l>0
    l=I('.982','.988');u=upper(t,l)
    num,den,Kp,lp,hp=slope(t,l,u)
    assert num.l>0 and den.l>0 and Kp.h<0,(n,str(Kp))
assert min_t>F('.44') and max_t<F('.58')
print('Strict capacity monotonicity on 14 interval boxes')
print('base',*[str(box(x)) for x in sol()])
def rebate(f,L,M,K,G,r,l,b,v):
    return min((u*(tau(i,j,r,l,b,v)*(G+f*L)-G+beta*K*f*L)-K/M).l for i,j,u,w in cells)
minimum=1
for r,l,b,G in panel:
    f,t,L,H,J,M,K=sol(0,r,G)
    minimum=min(minimum,rebate(f,L,M,X,G,r,l,b,0))
print('Historical low-draw rebate lower bound',I(minimum));assert minimum>0
# Normal-state limit increases with K and with the worst state's production/G ratio.
for n in range(44,58):
    t=I(F(n,100),F(n+1,100)); l=I('.982','.988'); u=upper(t,l)
    lp=slope(t,l,u)[3];assert (t*lp-l).h<0
f,t,L,H,J,M,K=sol()
allow=(1-a)*(T-t/(t+L)+beta*K*L/(t+L))
print('permitted reduction at minimum',allow); assert allow.l>d
print('common real rate',-log(beta*c*M))
def welfare(s):
    f,t,L,H,J,M,K=sol(s)
    assert rebate(f,L,M,X,g,0,0,0,F('.01'))>0
    return sum(log(f*y)-k*(g+f*y)*(y+1/y)/2 for y in (L,H))/2
def study(h):
    v=d if h>=0 else -d
    f,t,L,H,J,M,K=sol(v*h);ht=beta*c*(K-X);hg=ht/(1+beta*K)
    print('theta',h,'K',K,'H',ht,'H_G',hg)
    for i,j,u,w in cells:
        for z in (L,H):
            y=u*(g+f*z);cc=u*f*z
            reb=tau(i,j,0,0,0,v)*y-u*g+beta*K*cc-K/M
            if not i and z is L:reb.zero()
            else:assert reb.l>0
    gain=beta*(welfare(h*F('.01'))-welfare(-h*F('.01')))
    assert gain.l>0 if h>0 else gain.h<0
    print('signed welfare',gain)
    if h==3:
        for buy,tr in [(F('.04'),0),(0,F('.09'))]:
            Q=beta*(c-buy)*M
            bnew=(beta*c*X+tr+buy)/Q
            print('purchase',buy,'price',Q,'new face',bnew,'slack',K/M-bnew)
            assert (K/M-bnew).l>0
    return ht,hg
A=study(F(3));B1=study(hB)
print('capacity differences',A[0]-B1[0],A[1]-B1[1])
assert A[0].l>F('.10') and B1[0].h<F('.08') and (A[0]-B1[0]).l>F('.10')
assert A[1].l>F('.05') and B1[1].h<F('.03')
print('PASS. Large inter-cohort news.')
