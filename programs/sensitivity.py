"""Second tax/debt design and multi-year indexed yields. Standard library."""
from bounds import F,I,log,root
from itertools import product
def study(G0,tax,debt,credit):
    a,p,beta,g,T,B,d=map(F,['.915','.08','.98',G0,tax,debt,credit])
    m=1-p+p/a;lo=F('.99');hi=F('1.01')
    inn=[lo,F(1),F(1),hi];small=F('.003')
    cells=[(0,0,a,p)]+[(i,j,F(1),(1-p)/4) for i,j in product((-1,1),repeat=2)]
    def M(z,G):return m*sum(1/(z*e-G) for e in inn)/4
    def f(z,G):return 4/sum(e/(z*e-G) for e in inn)
    k=(1-T)*F(7,8)/f(F(1),g);X=B*M(F(1),g)
    def price(r,G,tv):
        return root(lambda z:8*k*f(z,G)-7*(1-T-(1-p)*r)-(1-p)*tv,F('.8'),F('1.25'))
    def S(z):return a*(T*z*lo-g)*M(z,g)/(1-a*beta*(z*lo-g)*M(z,g))
    assert (1-a)*(T-g/lo+beta*S(F(1))*(1-g/lo))>d
    assert F(25,22)*(1-T+d+2*small)/(1-T-d-2*small-F('.01'))<F(49,25)
    assert k*(F('.9')-g/hi)<(7*(1-T-(1-p)*F('.01'))-3*(1-p)*d)/8
    Hs=[];HsG=[]
    print('Study',g,T,B,d)
    for theta in [F('3'),F('-.4')]:
        meanM=I(0); meanJ=F(0);floor=F(10)
        for r,l,b,G in product([F(0),F('.01')],[F(0),small],[F(0),small],[g,g+small]):
            z=price(r,G,0);meanM+=M(z,G)/16
            states=[];J=F(0)
            for i,j,u,w in cells:
                t=T+(r if i else 0)+l*i+b*j
                c=u*(1-t)*(1-1/(8+theta*i*j))/k
                states.append((u,t,c));J+=w/c
                floor=min(floor,(u*(t*z*lo-G+beta*X*(z*lo-G))-X/M(z,G)).l)
            meanJ+=J/16
            for u,t,c in states:floor=min(floor,t*(G*u+c)-G*u+beta*X*c-X/J)
            if r==l==b==0 and G==g:J0=J
        c=(1-T)*(1-1/(8+theta))/k
        assert T*(g+c)-g+beta*c*X-B>0 and floor>0
        shift=log(c*meanJ/((1-g)*meanM))
        gap=-100*log(g+c);rate=log(c*J0/((1-g)*M(F(1),g)))
        z=price(0,g,d*abs(theta));K=S(z)
        ht=beta*(1-g)*(K-X);hg=ht/(1+beta*K)
        print('theta',theta,'rebate floor',I(floor),'gap',gap,'one-year bp',10000*rate,
              'n>=2 spread times n (bp)',10000*shift,'H',ht,'HG',hg)
        assert shift.l>0 and gap.h<0 and rate.l>0 if theta>0 else shift.h<0 and gap.l>0 and rate.h<0
        Hs.append(ht);HsG.append(hg)
    assert Hs[0].l>F('.10') and Hs[1].h<F('.08')
    assert HsG[0].l>F('.046') and HsG[1].h<F('.046')
study('.33','.49','1.24','.12')
study('.20','.30','.75','.06')
print('PASS. Both term structures and the second financing example.')
