"""Conventional policy tests over continuous action menus."""
from core import *
def derivatives(z,E,G):
    r=R(z,E);D=hours(z,r,E)
    dp=E/2*pw(z,-E-1)*(z/r-uF)
    wx=1/z-k0*(c*D+(c*z+G)*dp)
    wg=psi/G-k0*D-wx/(c+pw(r/z,E))
    return wx,wg
def fiscal_cash(z,G):return T*(c*z+G)-G+beta*c*z*X-B
def test(t):
    E=8+t
    z=xf(E)
    qn=beta*c*z*moment(t)
    rn=-log(qn);obs=-log(beta*c*sol()[5])
    x=-100*log(c*z+g)
    print('theta',t,'C ratio',z,'Y*',c*z+g,'gap',x,'r*',rn,'spread bp',10000*(obs-rn))
    assert fiscal_cash(z,g).l>0
    assert x.h<0 and (obs-rn).l>0 if t>0 else x.l>0 and (obs-rn).h<0
    i0=F('.01');g0=F('.32');g1=F('.34')
    lo=xm(E,i0);hi=xm(E,-i0)
    for val,i in [(lo,i0),(hi,-i0)]:
        (log(R(val,E)/val)-i).zero()
    low=xg(E,g1);high=xg(E,g0)
    print('rate z',lo,hi,'purchase z',low,high)
    assert min(low.l,lo.l)>F('.993') and max(high.h,hi.h)<F('1.007')
    assert fiscal_cash(I('.993','1.007'),I(g0,g1)).l>0
    wxs=[];wgs=[]
    for n in range(-70,70):
        zz=I(1+F(n,10000),1+F(n+1,10000))
        wx=derivatives(zz,E,g)[0]
        G=R(zz,E)-c*zz
        if G.l<=g1 and G.h>=g0:wgs.append(derivatives(zz,E,I(max(G.l,g0),min(G.h,g1)))[1])
        wxs.append(wx)
    dx=I(min(v.l for v in wxs),max(v.h for v in wxs))
    dg=I(min(v.l for v in wgs),max(v.h for v in wgs))
    print('derivatives W_z and W_G',dx,dg)
    gain=U(lo,g,E)-U(hi,g,E);fisc=U(low,g1,E)-U(high,g0,E)
    print('tighten over ease',gain,'expand over contract',fisc)
    if t>0:assert dx.h<0 and dg.l>0 and gain.l>F('.001') and fisc.l>F('.001')
    else:assert dx.l>0 and dg.h<0 and gain.h<F('-.0008') and fisc.h<F('-.0008')
    return x,obs-rn
aa=test(F(3));bb=test(hB)
print('gaps and spreads separation',bb[0]-aa[0],10000*(aa[1]-bb[1]))
print('base marginal service coefficient',I(psi))
# Fiscal derivative shifts by delta/G when public-goods weight changes.
assert (1-T)*F(7,8)==w0 and uF*w0==(1-T)*F(7,10)
print('PASS. Both policy menus.')
