"""Standalone float check. Reconstruct conditional demands from the cost index.
Ternary searches refine a preliminary grid and are diagnostic only."""
from math import log, exp
c=.67
k=.51*.875/c
psi=.297*k
def price(r,t):
    x=log(r)
    u=max(0,min(1,(t*x-.005)/.03))
    return exp(.5*x-x*x-t*.008*.03*64*(u**4/4-.6*u**5+.5*u**6-u**7/7))
def share(x,t):
    return .5-2*x-.008*max(0,1-((x*t-.02)/.015)**2)**3
def outcome(x,t,kind):
    r=exp(x);q=price(r,t)
    h=.00001
    # central difference of p_F times q(p_D/p_F) at p_F=1
    yd=(price(r+h,t)-price(r-h,t))/(2*h)
    yf=q-r*yd
    assert abs(r*yd/q-share(x,t))<2e-8
    C=c/q
    def utility(G):
        L=(C+G)*(yd+.8*yf)
        return log(C/c)-k*(L-.9)+psi*log(G/.33)
    if kind=='purchases':G=(r-c)/q
    elif kind=='rate':G=.33
    else:G=argmax(utility,.30,.36)
    return utility(G),G
def argmax(f,a,b):
    for _ in range(55):
        x=a+(b-a)/3;y=b-(b-a)/3
        if f(x)>f(y):b=y
        else:a=x
    return (a+b)/2
if __name__=='__main__':
    for j in range(-50,51):
        x=j/10000
        assert price(exp(x),1)==price(exp(x),-1)
        assert abs(share(x,1)-share(x,-1))<1e-14
        G=.33+.004*(j/50)**2
        # Reweight a symmetric distribution by the reciprocal of the score loading.
        def adjusted(x):
            s=share(x,1);q=price(exp(x),1)
            a=s*(1+G*q/c)
            if x==0:return 0
            weight=1/(a*(1-exp(-x))/x)
            return weight*a*(exp(-x)-1)
        assert abs(adjusted(x)+adjusted(-x))<1e-12
    for t,expected in [(1,[(198.627,33),(193.337,34.63059),(199.020,33.37289)]),
                       (-1,[(-195.422,33),(-190.230,31.42294),(-195.694,32.72722)])]:
        for kind,(xr,gr) in zip(['rate','purchases','joint'],expected):
            def obj(x):return outcome(x,t,kind)[0]
            grid=[j/10000 for j in range(-500,501)]
            mid=max(grid,key=obj)
            x=argmax(obj,mid-.0002,mid+.0002)
            gain,G=outcome(x,t,kind)
            assert abs(xr-10000*x)<.1 and abs(gr-100*G)<.001
            print('numerical check',t,kind,'rate bp',round(10000*x,2),'G',round(100*G,4),'gain',round(gain,7))
    print('PASS. Numerical dual-cost reconstruction.')
