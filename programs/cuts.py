"""Threshold, symmetry and sensitivity certificates for simultaneous benchmark and large news."""
from core import *
def quote(s):
    def residual(z):return k/sum(w*e/(e*z-g) for e,w in lot)-k*phi(s)
    return root(residual,F('.9'),F('1.2'))
def basecap(s):
    z=quote(s);M=m*sum(w/(e*z-g) for e,w in lot)
    return a*M*(T*z*F('.99')-g)/(1-beta*a*M*(z*F('.99')-g))
def values(t,dv=d,news=False):
    z=(1-T)*(1-1/(8+t))/k
    K=sol(abs(t)*dv)[-1] if news else basecap(abs(t)*dv)
    H=beta*c*(K-X)
    return 10000*log(z*moment(t)/(c*M0)), -100*log(z+g), H,H/(1+beta*K)
for t in (F(-3),F(3),hB):
    print('same benchmark',t,*(str(v) for v in values(t)))
for news in (False,True):
    for b in ('0','.01','.02','.04','.06','.08','.10','.12'):
        A=values(F(3),F(b),news)[2];B2=values(hB,F(b),news)[2]
        print('large news' if news else 'simultaneous',b,A,B2,A-B2)
for ix,level,mid,orient in [(0,'0','.006239',1),(1,'0','.002059',-1),(2,'.09','.935806',1),(3,'.04','1.666175',1)]:
    x=F(mid);err=F('.000002')
    for j in [-1,1]:
        val=values(x+j*err)[ix]
        assert (j*orient*(val-F(level))).l>0, (ix,mid,str(val))
    print('benchmark threshold',ix,I(x-err,x+err))
for news in (False,True):
    for b in ('.112','.113','.114','.115','.116','.117','.118','.119','.12'):
        v=values(F(3),F(b),news)[2]-values(hB,F(b),news)[2]
        print('strength test',news,b,v)
print('PASS. Sensitivity and threshold tests.')
