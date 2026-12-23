"""Outward rational enclosures, Python 3.12 standard library."""
from fractions import Fraction as F
from decimal import Decimal as Dec, getcontext
if not __debug__: raise SystemExit("Assertions required; remove -O")
getcontext().prec=50
def down(x,d=10**29):return F((x*d)//1,d)
def dec(x):return Dec(x.numerator)/Dec(x.denominator)
class I:
    def __init__(self,x,y=None):
        self.l=down(F(x)); self.h=-down(-F(x if y is None else y))
        assert self.l<=self.h
    def __add__(self,y):
        y=box(y);return I(self.l+y.l,self.h+y.h)
    __radd__=__add__
    def __neg__(self):return I(-self.h,-self.l)
    def __sub__(self,y):return self+-box(y)
    def __rsub__(self,y):return -self+y
    def __mul__(self,y):
        y=box(y);v=[a*b for a in (self.l,self.h) for b in (y.l,y.h)]
        return I(min(v),max(v))
    __rmul__=__mul__
    def inv(self):
        assert self.l*self.h>0
        return I(1/self.h,1/self.l)
    def __truediv__(self,y):return self*box(y).inv()
    def __rtruediv__(self,y):return self.inv()*y
    def __pow__(self,n):
        assert type(n)==int and n>=0
        z=I(1)
        for _ in range(n):z=z*self
        return z
    def zero(self):
        assert self.l<=0<=self.h and self.h-self.l<F('1e-18'),self
    def inside(self,a,b):assert F(a)<self.l<=self.h<F(b),self
    def __str__(self):
        return f'[{dec(down(self.l,10**9)):.9f}, {dec(-down(-self.h,10**9)):.9f}]'
def box(x):return x if isinstance(x,I) else I(x)
def log(x):
    x=box(x);assert x.l>0
    v=(x-1)/(x+1);t=max(abs(v.l),abs(v.h));assert t<F(1,2)
    z=I(0);n=50
    for j in reversed(range(n)):z=F(1,2*j+1)+z*v*v
    err=2*t**(2*n+1)/((2*n+1)*(1-t*t))
    return 2*v*z+I(-err,err)
def root(f,lo,hi):
    lo,hi=F(lo),F(hi)
    assert f(lo)<0 and f(hi)>0
    for _ in range(94):
        x=(lo+hi)/2
        if f(x)<0:lo=x
        else:hi=x
    return I(lo,hi)
