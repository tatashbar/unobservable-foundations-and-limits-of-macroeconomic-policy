"""Interval certificates for the second, variable-elasticity economy.
All arithmetic for bounds uses exact rational numbers rounded outwards.
"""
from core import F,I,box,beta,k0,T,c,g,psi,B,X,sol,d,moment,log
from functools import lru_cache
delta=F('.005')
width=F('.03')
amp=F('.008')
base=F('.9')
@lru_cache(None)
def exp_range(a,b):
    x=I(a,b)
    assert max(abs(a),abs(b))<=F('.2')
    v=I(1)
    for n in range(17,0,-1):v=1+x*v/n
    assert 2*F('.2')**18/6402373705728000<F('1e-27')
    return v+I('-1e-27','1e-27')
def exp(x):
    x=box(x)
    return exp_range(x.l,x.h)
def shortlog(x):
    y=box(x);u=(y-1)/(y+1);t=max(abs(u.l),abs(u.h))
    assert t<F('.12')
    r=I(0)
    for i in reversed(range(13)):r=F(1,2*i+1)+u*u*r
    err=2*t**27/(27*(1-t*t))
    return 2*u*r+I(-err,err)
def clip(t):return min(F(1),max(F(0),t))
def integral(y):
    return 64*y**4*(F(1,4)+y*(-F(3,5)+y*(F(1,2)-y/7)))
def share(x,side):
    x=box(x)
    a=(x*side-delta)/width
    y=I(clip(a.l),clip(a.h))
    w=y*(1-y)
    pulse=(4*w)**3
    p1=192*w*w*(1-2*y)
    p2=384*w*((1-2*y)**2-w)
    s=F(1,2)-2*x-amp*pulse
    sp=-2-amp*side*p1/width
    spp=-amp*p2/width**2
    # The integral of the nonnegative pulse is increasing even across the joins.
    area=I(integral(y.l),integral(y.h))
    f=x/2-x*x-amp*side*width*area
    return f,s,sp,spp
def values(x,side,need_value=True,mode=None):
    x=box(x);f,s,sp,spp=share(x,side)
    e=exp(x);v=1/e;u=exp(f)
    b=F('.8')+(v-F('.8'))*s
    bp=(v-F('.8'))*sp-v*s
    bpp=(v-F('.8'))*spp-2*v*sp+v*s
    D=u*b
    dp=u*(bp+s*b)
    dpp=u*(bpp+2*s*bp+(sp+s*s)*b)
    Gs=psi/(k0*D)
    Gf=(e-c)/u
    out=[]
    if mode in (0,None):
        w=-f-k0*(c*b+g*D-base) if need_value else None
        out.append((w,-s-k0*(c*bp+g*dp),-sp-k0*(c*bpp+g*dpp),box(g)))
    if mode in (1,None):
        w=-f-k0*(e*b-base)+psi*shortlog(Gf/g) if need_value else None
        out.append((w,-(1+psi)*s-k0*e*(b+bp)+psi*e/(e-c),
            -(1+psi)*sp-k0*e*(b+2*bp+bpp)-psi*c*e/(e-c)**2,Gf))
    if mode in (2,None):
        w=-f-k0*(c*b+psi/k0-base)+psi*shortlog(Gs/g) if need_value else None
        out.append((w,-(1+psi)*s-(k0*c+psi/b)*bp,
            -(1+psi)*sp-(k0*c+psi/b)*bpp+psi*(bp/b)**2,Gs))
    return out
def certify(side):
    a,b=sorted((F('.017')*side,F('.023')*side))
    outmax=[-1]*3;wrong=-1;hess=[-1000]*3
    for i in range(-100,100):
        lo=F(i,2000);hi=F(i+1,2000);x=I(lo,hi)
        vx=values(x,side,False)
        vx[2][3].inside('.30','.36')
        mid=values((lo+hi)/2,side)
        for j,(_,dw,ddw,_) in enumerate(vx):
            cap=mid[j][0].h+max(abs(dw.l),abs(dw.h))*(hi-lo)/2
            if lo>=a and hi<=b:
                hess[j]=max(hess[j],ddw.h)
            else:
                outmax[j]=max(outmax[j],cap)
            if j==2 and (side*x).h<=0:wrong=max(wrong,cap)
    print('side',side,'outside upper',*[str(I(v)) for v in outmax])
    print('curvature upper',*[str(I(v)) for v in hess],'opposite half upper',I(wrong))
    assert wrong<F('.00001')
    for j,name in enumerate(['rate','purchases','joint']):
        left=a;right=b
        def slope(x):return values(x,side,False,j)[0][1]
        assert hess[j]<0 and slope(a).l>0 and slope(b).h<0
        for _ in range(32):
            mid=(left+right)/2
            r=slope(mid)
            if r.l>0:left=mid
            elif r.h<0:right=mid
            else:raise ArithmeticError('unresolved slope')
        z=I(left,right)
        w,_,_,G=values(z,side,True,j)[0]
        assert w.l>outmax[j]
        G.inside('.30','.36')
        if j!=0:assert (side*(G-g)).l>0
        if j==2:assert w.l>F('.00096')
        print(name,'x bp',10000*z,'G points',100*G,'gain',w)
    assert values(F('-.05'),side)[1][3].h<F('.30')
    assert values(F('.05'),side)[1][3].l>F('.36')
    t=F(3) if side==1 else F('-.4')
    E=8+t
    xstar=-log(F(8,7)*(1-1/E))
    zstar=exp(-share(xstar,side)[0])
    gap=-100*log(c*zstar+g)
    spread=10000*log(zstar*moment(t)/sol()[5])
    print('flexible z, gap, spread',zstar,gap,spread)
    assert (-side*gap).l>F('.24') and (side*spread).l>35
if __name__=='__main__':
    a,b=[values(z,1) for z in (-delta,delta)]
    a[1][3].inside('.325','.326');b[1][3].inside('.334','.335')
    assert a[2][1].l>0 and b[2][1].h<0
    print('historical spending endpoints',a[1][3],b[1][3])
    for x in [F('.02'),F('-.02')]:
        fa,sa,_,_=share(x,1)
        fb,sb,_,_=share(x,-1)
        (fb-fa).inside('.00005485','.00005486')
        near=1 if x>0 else -1
        (near*(sb-sa)-amp).zero()
    for t in [1,-1]:certify(t)
    # Global pulse derivative bounded analytically by 192/(25 sqrt(5)).
    assert (amp*192/(25*width))**2 < 5
    # Basic flexible envelope, valid for every cell and mixtures of the pulse orientations.
    assert (-log(F(8,7)*(1-F(1,5)))).h<F('.09')
    assert (-log(F(8,7)*(1-F(1,11)))).l>F('-.04')
    for x in [F('-.04'),F('.09')]:
        for side in [-1,1]:
            exp(-share(x,side)[0]).inside('.96','1.03')
    for sign in [-1,1]:
        exp(-share(F('.05')*sign,sign)[0]).inside('.97','1.03')
        exp(-share(F('.005')*sign,sign)[0]).inside('.997','1.003')
    # Cash in year zero, recurring historical M, normalized capacity and flexibility.
    def floor(zmin,zmax,Gmax,Z):
        return (T+beta*Z)*c*zmin-(1-T)*Gmax-c*zmax*Z
    for zmin,zmax,Gmax,Z in [('.97','1.03','.36',X),('.96','1.03','.335',X),
            ('.997','1.003','.335',X),('.997','1.003','.335',sol(3*d)[-1].h)]:
        m=floor(F(zmin),F(zmax),F(Gmax),Z)
        print('cash lower',I(m));assert m>0 and c*F(zmax)*Z>B
    print('PASS. Nonlinear demand, observed local shocks and interior global optima.')
