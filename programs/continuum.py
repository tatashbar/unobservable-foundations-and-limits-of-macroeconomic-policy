"""Regret relative to every fixed comparator under structural interpolation."""
from policy_bounds import *
# At most one pulse has nonzero area at any given x.
df=amp*width*integral(F(1))
db=amp*(exp(F('.05')).h-F('.8'))
M=k0*F('.36')*exp(F('.05')).h*(F('1.06')*df**2+2*df*db)
print('bounds on f and B variation, utility curvature',I(df),I(db),I(M))
assert df<F('.00011') and db<F('.00202') and M<F('1.2e-7')
# Verify wrong-half bounds using centered enclosures, not upper bounds on a grid.
for side,lim,oracle in [(1,'.000000363','.000964676'),(-1,'.000000708','.001009191')]:
    for t in tiles('0','.05',100):
        x=-side*t
        exclude(x,int(side==1),amp,F(lim))
    l,r=sorted((side*F('.017'),side*F('.023')))
    assert peak(l,r,int(side==1))[1].l>F(oracle)
    assert F(oracle)-F(lim)-M>F('.000964')
    print('side and minimum net slack',side,I(F(oracle)-F(lim)-M))
print('PASS. Uniform comparator slack for the whole structural interval.')
