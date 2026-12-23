# Annex A, Proposition 34: the rebates of the two reforms stay positive with very small news (exact fractions).
# Prints the four rebates for each value of theta*v and the intercepts of the capacity bound; stops if a rebate is not positive.
from core import *
L=F('.99');eta=F('.00005');fac=(1+eta)/(1-eta)
def M_(z):return m*sum(w/(e*z-g) for e,w in lot)
for s in ('-.03','-.004','0','.004','.03'):
    s=F(s);z=root(lambda z:k/sum(w*e/(e*z-g) for e,w in lot)-k*phi(s),F('.9'),F('1.2'))
    zl=z.l/fac;zh=z.h*fac
    v=[u*(ta*L*zl-g+beta*X*(L*zl-g))-X/M_(zh) for u,ta in((a,T),(F(1),T-F('.01')))]
    print(float(s),[float(x) for x in v]);assert min(v)>0
# intercept in the capacity lower bound for cells with slope>=1
for s in (F('.048'),F('.36')):
    z=root(lambda z:k/sum(w*e/(e*z-g) for e,w in lot)-k*phi(s),F('.9'),F('1.2'))
    print('intercept',float((T-d)*L*z.l/fac-g))
