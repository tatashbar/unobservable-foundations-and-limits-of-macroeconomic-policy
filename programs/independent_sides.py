"""Independent left and right adjustment sizes, using outward arithmetic."""
from policy_bounds import *
from core import F
def region(side):
    return sorted([F('.017')*side,F('.023')*side])
def switch():
    lo,hi=F('.50513935'),F('.50513940')
    vals={}
    for side in (1,-1):
        p=int(side==1)
        l,h=region(side)
        for w in (lo,hi):
            ga=amp*(w if p else 1-w)
            concave(l,h,p,ga,48)
            xx,val,G=peak(l,h,p,ga)
            assert val.l>F('.0004545')
            assert (side*(G-g)).l>0
            for x in tiles('0','.05',100):
                y=x*side
                if y.l>=l and y.h<=h:continue
                exclude(y,p,ga,F('.0004545'))
            vals[side,w]=val
            print('w, direction, optimal rate bp, conditional value',w,side,10000*xx,val)
    for w,sgn in [(lo,-1),(hi,1)]:
        diff=vals[1,w]-vals[-1,w]
        print('positive less negative peak gain times 1e12',diff*10**12)
        assert (diff*sgn).l>0
    assert hi<F('.505143509')
    print('structural switch bracket',I(lo,hi),'symmetric error tolerance',I(1-hi,1-lo))
def corners():
    # Input intervals cover the optimum of Proposition 7.3.
    xx=[I('196.37592','196.37594')/10000,I('-192.86166','-192.86164')/10000]
    G=[I('.33340902','.33340904'),I('.32701325','.32701328')]
    prob=I('.494687','.494691')
    pp=I('.505143509','.505143511')
    for x,y in zip(xx,G):
        pred=mix(x,pp,amp,False)[3]
        pred.inside(y.l,y.h)
    VA=peak(*region(1),1)[1]
    VB=peak(*region(-1),0)[1]
    V0=peak('-.005','.005',1,0)[1]
    assert VB.l>VA.h
    for tag,u,v,val in [('neither',0,0,V0),('both',1,1,VB)]:
        plus=raw(xx[0],u,G[0]); minus=raw(xx[1],1-v,G[1])
        loss=val-prob*plus-(1-prob)*minus
        print(tag,'corner expected loss',loss)
        assert loss.h<F('.00010')
    curvature=F('.00000012')
    assert F('.000532174')-F('.00010')-curvature>F('.00043')
    print('uniform square slack coefficient exceeds 0.00043')
def fiscal():
    for L,H in [('.9478581','.9478584'),('1.6998619','1.6998622')]:
        print('A minimum legal cap in tax points',4*I(L,H))
        assert F(L)>F('.4')
    maxshift=amp*width*integral(F(1))
    assert maxshift<F('.00011')
    print('spread movement upper bound in bp',I(10000*maxshift))
if __name__=='__main__':
    switch()
    corners()
    fiscal()
    print('PASS. Independent intensities, strict minimax slack and sharp policy-direction threshold.')
