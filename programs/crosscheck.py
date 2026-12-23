"""Independent floating-point diagnostics, not used to certify any bound.
Builds raw firm objectives and fiscal cash flows without importing frontier.py.
"""
from itertools import product
from math import log, exp, sqrt
from statistics import mean
from fractions import Fraction as Rat
a=.915
g=.33
beta=.98
T=.49
e_draws=(.99,1,1,1.01)
states=[(0,0,a,.08)]+[(i,j,1.,.23) for i,j in product((-1,1),repeat=2)]
def bisect(f,low,high):
    assert f(low)*f(high)<0
    for _ in range(65):
        mid=(low+high)/2
        if (f(low)<0)==(f(mid)<0):low=mid
        else:high=mid
    return (high+low)/2
k=(1-T)*7/8*mean(e/(e-g) for e in e_draws)
def inputs(h,r=0,l=0,b=0,v=0):
    return [(u,w/4,8+h*i*j,T+abs(i)*r+i*l+j*b-v*i*j,e) for i,j,u,w in states for e in e_draws]
def price(rows,G):
    def derivative(z):
        return sum(w*e*z/(e*z-G)*((1-t)*(1-el)+el*k*(e*z-G)) for u,w,el,t,e in rows)
    return bisect(derivative,.81,1.2)
def allocation(rows,G,z):
    return [(w,e*z*u-G*u,t*e*z*u-G*u) for u,w,el,t,e in rows]
def mval(alloc):return sum(w/c for w,c,s in alloc)
def check(rows,G,z):
    def pi(x):
        return sum(w*e*z/(e*z-G)*((1-t)*x-k*(e*z-G))*x**(-el) for u,w,el,t,e in rows)
    # This discrete comparison supplements the analytic deviation argument.
    base=pi(1.)
    assert all(pi(exp(i/200.))<=base+1e-11 for i in range(-200,201))
def rank(rows):
    table=[[Rat(x) for x in row] for row in rows]
    count=0
    for col in range(len(table[0])):
        pivot=next((i for i in range(count,len(table)) if table[i][col]),None)
        if pivot is None:continue
        table[count],table[pivot]=table[pivot],table[count]
        scale=table[count][col]
        table[count]=[x/scale for x in table[count]]
        for i in range(len(table)):
            if i!=count:
                scale=table[i][col]
                table[i]=[x-scale*y for x,y in zip(table[i],table[count])]
        count+=1
    return count
ii,jj=zip(*list(product((-1,1),repeat=2)))
rows=[[1]*4,ii,jj]
assert rank(rows)==3 and rank(rows+[[i*j for i,j in zip(ii,jj)]])==4
print('Additive and augmented ranks 3 4')
for r,l,b,G in product((0,.01),(0,.003),(0,.003),(g,.333)):
    zs=[]
    for h in (3,-.4):
        panel=inputs(h,r,l,b)
        z=price(panel,G)
        check(panel,G,z);zs.append(z)
        # Sector technology dispersion and input/output accounting.
        for A in (.8,1.25):
            P=1/z;P1=P/A;P2=P*A
            y1=1/(2*P1);y2=1/(2*P2)
            assert abs(2*sqrt(y1*y2)-z)<1e-12 and abs(y1/A+y2*A-z)<1e-12
            assert abs(P1*P2-P**2)<1e-12
    assert abs(zs[0]-zs[1])<1e-12
print('All historical quotes agree. Sector accounts and deviation grid pass.')
for h,ref in [(3,(.172459335,.055905874,-.050782548,.008391141)),(-.4,(.066963067,.022874909,.019971806,-.001118780))]:
    rows=inputs(h)
    X=1.24*mval(allocation(rows,g,1))
    cs=[(u*(1-t)*(1-1/el)/k,w) for u,w,el,t,e in rows]
    natural=-log(beta*cs[-1][0]*sum(w/c for c,w in cs))
    v=.12 if h>0 else -.12
    panel=inputs(h,v=v);z=price(panel,g);check(panel,g,z)
    alloc=allocation(panel,g,z)
    # Fix the proposed constant plan. Directly bisect the largest sustainable face.
    def slack(face):
        return min(s+beta*c*mval(alloc)*face-face for w,c,s in alloc)
    face=bisect(slack,0,5)
    def gap(q,purchase):
        c=1-g-(q if purchase else 0)
        return beta*c*mval(alloc)*face-beta*(1-g)*X-q
    transfer=bisect(lambda q:gap(q,False),0,.5)
    purchase=bisect(lambda q:gap(q,True),0,.5)
    def util(v):
        panel=inputs(h,v=v);z=price(panel,g)
        return beta*sum(w*(log(u*(z*e-g))-k*z*e) for u,w,el,t,e in panel)
    result=(transfer,purchase,natural,util(.01)-util(-.01))
    print('Cross-check',h,*(f'{x:.7f}' for x in result))
    assert all(abs(x-y)<2e-9 for x,y in zip(ref,result))
print('PASS. Direct checks only. The written upper bound treats arbitrary plans.')
