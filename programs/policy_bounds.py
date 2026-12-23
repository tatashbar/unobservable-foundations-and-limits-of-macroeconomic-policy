"""Outward interval certification of floor, minimax and changes of the global optimum."""
from nonlinear import *
from core import m
from functools import lru_cache

@lru_cache(None)
def block(l,r,side):
    x=I(l,r)
    a=(x*side-delta)/width
    y=I(clip(a.l),clip(a.h))
    w=y*(1-y)
    pulse=(4*w)**3
    p1=192*w*w*(1-2*y)*side/width
    p2=384*w*((1-2*y)**2-w)/width**2
    area=I(integral(y.l),integral(y.h))*side*width
    return x/2-x*x, F(1,2)-2*x,area,pulse,p1,p2,exp(-x)

def pieces(x,side,gamma):
    x=box(x)
    f0,s0,A,b,bp,bpp,v=block(x.l,x.h,side)
    f=f0-gamma*A
    s=s0-gamma*b;sp=-2-gamma*bp;spp=-gamma*bpp
    u=exp(f)
    B=F('.8')+(v-F('.8'))*s
    Bp=(v-F('.8'))*sp-v*s
    Bpp=(v-F('.8'))*spp-2*v*sp+v*s
    return f,s,sp,B,Bp,Bpp,u*B,u*(Bp+s*B),u*(Bpp+2*s*Bp+(sp+s*s)*B)

def mix(x,p,gamma=amp,val=True):
    if p==1 or p==0:t=pieces(x,1 if p==1 else -1,gamma)
    else:
        t=[b+p*(a-b) if isinstance(p,I) else p*a+(1-p)*b for a,b in zip(pieces(x,1,gamma),pieces(x,-1,gamma))]
    f,s,sp,b,bp,bpp,D,Dp,Dpp=t
    J= -f-k0*c*(b-base)+psi*shortlog(base/D) if val else None
    return J,-s-k0*c*bp-psi*Dp/D,-sp-k0*c*bpp-psi*(Dpp/D-(Dp/D)**2),psi/(k0*D)

def raw(x,p,G):
    f,_,_,b,_,_,D,_,_=pieces(x,1 if p==1 else -1,amp)
    return -f-k0*(c*b+G*D-base)+psi*shortlog(G/g)
def peak(a,b,p,ga=amp):
    a,b=F(a),F(b)
    def slope(x):return mix(x,p,ga,False)[1]
    assert slope(a).l>0 and slope(b).h<0
    for _ in range(43):
        mid=(a+b)/2;r=slope(mid)
        if r.l>0:a=mid
        elif r.h<0:b=mid
        else: raise ValueError('undetermined stationary score')
    x=I(a,b)
    v,_,_,G=mix(x,p,ga)
    return x,v,G
def tiles(a,b,n):
    a,b=F(a),F(b)
    return [I(a+(b-a)*i/n,a+(b-a)*(i+1)/n) for i in range(n)]
def enclose(x,p,ga):
    mid=(x.l+x.h)/2
    w=mix(mid,p,ga)[0];s=mix(x,p,ga,False)[1]
    e=max(abs(s.l),abs(s.h))*(x.h-x.l)/2
    return w+I(-e,e)
def exclude(x,p,ga,limit,depth=0):
    if enclose(x,p,ga).h<limit:return
    assert depth<21,(str(x),str(enclose(x,p,ga)),float(limit))
    for z in tiles(x.l,x.h,2):exclude(z,p,ga,limit,depth+1)
def concave(a,b,p,ga,n):
    for x in tiles(a,b,n):
        assert mix(x,p,ga,False)[2].h<0,str(x)

def floor_test():
    f,t,l,h,J,M,K=sol()
    price=beta*c*m*((g+f*l)/(f*l*F('.975'))+(g+f*h)/(f*h*F('1.025')))/2
    i0=-log(price); x0=-i0
    v,_,_,G=mix(x0,0)
    for x in tiles('-.012','-.009',60):
        assert mix(x,0,amp,False)[1].h<0
    for x in tiles('-.009','.05',118):exclude(x,0,amp,v.l)
    assert v.l>0
    print('baseline and constrained change in bp',i0*10000,x0*10000,'G percent',100*G,'gain',v)
    higher=i0+log(F('1.02'))
    print('announced 1.02 anchor baseline and B final nominal bp',10000*higher,10000*(higher+I('-.019570','-.019569')))
    assert higher.l>F('.023')

def transition():
    concave('-.005','.005',1,0,40)
    xc,vc,gc=peak('-.005','.005',1,0)
    print('common local rate bp and gain',xc*10000,vc)
    for side,lo,hi in [(1,'.000409185','.000409186'),(-1,'.000556180','.000556181')]:
        p=int(side==1)
        boxlow,boxhigh=sorted([side*F('.014'),side*F('.017')])
        lo,hi=F(lo),F(hi)
        concave(boxlow,boxhigh,p,I(lo,hi),60)
        def slope(x):return mix(x,p,I(lo,hi),False)[1]
        assert slope(boxlow).l>0 and slope(boxhigh).h<0
        left=peak(boxlow,boxhigh,p,lo)
        right=peak(boxlow,boxhigh,p,hi)
        assert left[1].h<vc.l and right[1].l>vc.h
        for i in range(10,100):
            x=I(F(i,2000),F(i+1,2000))*side
            exclude(x,p,F(0),vc.l)
            if x.h<=boxlow or x.l>=boxhigh:
                for ga in (lo,hi):exclude(x,p,ga,vc.l)
            # Every positive/negative excursion moves joint G in the desired direction.
            for ga in tiles('0','.008',2):
                G=mix(x,p,ga,False)[3]
                G.inside('.30','.36')
                if (side*(G-g)).l<=0:
                    for y in tiles(x.l,x.h,10):
                        assert (side*(mix(y,p,ga,False)[3]-g)).l>0
        print('amplitude threshold, side',side,I(lo,hi),'excursion rates bp',left[0]*10000,right[0]*10000)

def minimax():
    a,b=F('.505143509'),F('.505143511')
    P=I(a,b)
    iv=[(F('.017'),F('.023')),(F('-.023'),F('-.017'))]
    for l,h in iv:
        concave(l,h,P,amp,48)
        assert mix(l,P,amp,False)[1].l>0 and mix(h,P,amp,False)[1].h<0
        assert mix((l+h)/2,P)[0].l>F('.00043')
    for x in tiles('-.05','.05',200):
        if any(x.l>=l and x.h<=h for l,h in iv):continue
        for p in [a,b]:exclude(x,p,amp,F('.00043'))
    z=[[peak(l,h,p) for l,h in iv] for p in [a,b]]
    assert z[0][0][1].h<z[0][1][1].l and z[1][0][1].l>z[1][1][1].h
    VA=peak(*iv[0],1)[1];VB=peak(*iv[1],0)[1]
    print('least favorable prior A',P)
    legs=[]
    for j,(l,h) in enumerate(iv):
        # Enclose the two maximizing roots uniformly in P by direct boundary scores.
        low=min(z[k][j][0].l for k in [0,1])-F('2e-10')
        high=max(z[k][j][0].h for k in [0,1])+F('2e-10')
        assert mix(low,P,amp,False)[1].l>0 and mix(high,P,amp,False)[1].h<0
        xx=I(low,high);G=mix(xx,P)[3]
        if j==0:
            (10000*xx).inside('196.37592','196.37594')
            G.inside('.33340902','.33340904')
        else:
            (10000*xx).inside('-192.86166','-192.86164')
            G.inside('.32701325','.32701328')
        ra=VA-raw(xx,1,G);rb=VB-raw(xx,0,G)
        legs.append((ra,rb))
        print('decision',10000*xx,'G percent',100*G,'loss A, B',ra,rb)
    (ap,bp),(am,bm)=legs
    assert ap.h<bp.l and bm.h<am.l
    q=(am-bm)/((am-bm)+(bp-ap))
    q.inside('.494687','.494691')
    print('lottery weight on positive rate',q)
    # Supporting-prior value uses a stationary score bound in x, and Lipschitz in p.
    # At the right branch evaluate p=a. Any gain of a fixed action changes by <= .01 per unit p in this bracket.
    for l,h in iv:
        for x in tiles(l,h,24):
            for G in tiles('.30','.36',20):
                # Common spending and log terms cancel.
                u=pieces(x,1,amp);v=pieces(x,-1,amp)
                diff=v[0]-u[0]-k0*(c*(u[3]-v[3])+G*(u[6]-v[6]))
                diff.inside('-.01','.01')
    val=a*VA+(1-a)*VB-z[0][0][1]+I('-.011','.011')*(b-a)
    print('minimax value',val)
    assert val.l>F('.000532174') and val.h<F('.000532175')
    A,B0=F('.000964313'),F('.001008483')
    assert A*B0/(A+B0)>F('.00049295')
    print('two wrong-direction losses bound',I(A*B0/(A+B0)))
if __name__=='__main__':
    floor_test()
    transition()
    minimax()
    print('PASS. Nominal floor, nonlinear threshold and two-model minimax.')
