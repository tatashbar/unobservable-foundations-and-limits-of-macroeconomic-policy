"""Solvency checks for the richer technology, persistent regimes and the tiered data support."""
from core import *
# Main mixed year and full flexibility. Power mean bounds.
assert xf(F(5)).l>F('.95') and xf(F(11)).h<F('1.03')
assert T*(g+c*F('.95'))-g+beta*c*F('.95')*X-X*c*F('1.03')>0
assert T-g>c*(1-beta)*sol(3*d)[-1].h
f,t,l,y,J,M,K=sol()
nom=beta*c*m*((g+f*l)/(f*l*F('.975'))+(g+f*y)/(f*y*F('1.025')))/2
print('Mixed-year nominal log rate',-log(nom))
assert (-log(nom)).l>F('.01')
# Flat top of service input, high G. All five policy coordinates vary.
j0=F('.3322');j1=F('.3328');r0=F(0);r1=F('.005')
# The denominator G makes higher coverage dominated in fiscal stress.
assert phi(F('.1')*d)/F('.332') < phi(0)/g
dlo=phi(F('-.001'),r1);dhi=phi(F('.001'),r0)
assert j0/dhi>F('.495') and j1/dlo<F('.502')
# bisection by signs at both ends for entire t intervals
ll=F('.98490');lr=F('.98505')
for n in range(4950,5020):
    t=I(F(n,10000),F(n+1,10000))
    for r,sg in [(ll,1),(lr,-1)]:assert (sg*(cond(t,r)+cond(t,upper(t,r)))).l>0
U=upper(I('.495','.502'),I(ll,lr))
print('open panel upper news rho',U)
# Bound cash after multiplying out x=phi. No dependency on the enrollment label remains.
Jlow=(1/lr+1/U.h)/2
def mincash(u,tax):
    # u[(t-1)G+(t+beta X)*f*l]-X*f/(m J)
    return min(u*(tax-1)*j1+f*(u*(tax+beta*X)*ll-X/(m*Jlow)) for f in [dlo,dhi])
print('open panel cash lower',I(mincash(a,T)),I(mincash(1,T-F('.016'))))
assert mincash(a,T)>0 and mincash(1,T-F('.016'))>0
# Flexible solvency for an open set of independent policies. Exact cellwise envelope.
def flexcheck(r,L,B,v,G):
    stock=[];J=0
    for i,j,u,w in cells:
        rate=tau(i,j,r,L,B,v)
        C=u*(1-rate)*(1-1/(8+F('.1')*i*j))/k
        stock.append((u,rate,C));J+=w/C
    return min((t*(G*u+cc)-G*u+beta*cc*X-X/J).l for u,t,cc in stock)
def split(a,b,N):
    return [I(a+(b-a)*i/N,a+(b-a)*(i+1)/N) for i in range(N)]
zero=F(0);G=I(j0,j1)
low=min(flexcheck(r,l,b,v,G) for r,l,b,v in product(split(r0,r1,2),split(zero,sm,2),split(zero,sm,2),split(F('-.01'),F('.01'),8)))
print('flexible cash lower, open panel',I(low));assert low>0
print('PASS. Persisting regimes and full-dimensional local policy support.')
