"""First-order identification and bounded cross-regime link in the CES benchmark."""
from core import *
from nonlinear import exp,shortlog
def power(z,e):
    return exp(e*shortlog(z)/2)**2
def price(z,E):
    return power(2-power(z,1-E),1/(1-E))
def verify(h,elo,ehi):
    E0=8+h
    emp=-(F('.9')*c+F('.1')*E0)/2
    assert -20*emp-9*c==E0
    print('theta, derivative of hours, inferred elasticity',h,I(emp),I(-20*emp-9*c))
    E=I(elo,ehi)
    assert (price(F('.993'),E)-c*F('.993')).l>F('.34')
    assert (price(F('1.007'),E)-c*F('1.007')).h<F('.32')
    for s in [-1,1]:
        rate=power((1+exp((1-E)*F(s,100)))/2,1/(E-1))
        rate.inside('.993','1.007')
    da=[];dg=[]
    for j in range(-70,70):
        z=I(1+F(j,10000),1+F(j+1,10000))
        R=price(z,E)
        D=(power(R,-E)+uF*power(z,-E))/2
        Dp=E/2*power(z,-E-1)*(z/R-uF)
        def Wz(G):return 1/z-k0*(c*D+(c*z+G)*Dp)
        da.append(Wz(g))
        G=R-c*z
        if G.l<=F('.34') and G.h>=F('.32'):
            G=I(max(G.l,F('.32')),min(G.h,F('.34')))
            dg.append(psi/G-k0*D-Wz(G)/(c+power(R/z,E)))
    az=I(min(x.l for x in da),max(x.h for x in da))
    ag=I(min(x.l for x in dg),max(x.h for x in dg))
    zf=power((1+power(F(8,7)*(1-1/E),E-1))/2,1/(E-1))
    spread=10000*shortlog(zf*moment(h)/sol()[5])
    gap=-100*shortlog(c*zf+g)
    print('CES E, Wz, fiscal slope, spread, gap',E,az,ag,spread,gap)
    sign=1 if h>0 else -1
    assert (sign*az).h<0 and (sign*ag).l>0 and (sign*spread).l>0 and (sign*gap).h<0
verify(F(3),'10.9','11')
verify(F('-.4'),'7.5','7.7')
print('PASS. Labor response and imperfect linkage.')
