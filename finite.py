"""Rational checks of the inequalities in the finite separation."""
from fractions import Fraction as F
a=F(3,4)*F(1,16)
w=[F(1)]+[a*(1+r/4)**2/(F(3,4)**2*r) for r in (F(1,4),F(1,2))]
assert max(w)==1
# log(2)=2 atanh(1/3), bound remainder from k=5 by a geometric series.
q=F(1,3)
bound=2*(sum(q**(2*k+1)/(2*k+1) for k in range(5))+q**11/(11*(1-q*q)))
assert bound<F(694,1000)
e=F(2863,100)
assert e**2>2*4096*F(1,10)
h=(a*4096-e)/(2*sum(w))
assert h>74*F(694,1000)
# Refine the charge for every possible witness distance, not just the grid.
charges=[]
for t,limit in enumerate([4,2,1]):
    def floor(r):
        return 3*r/4 if t==0 else (F(3,4)**2*r)/(1+r/4)**2
    possible=[F(1,2)**s for s in range(1,limit+1)]
    assert all(0<a/floor(r)<=w[t] for r in possible)
    charges.append(max(a*(1+r)/floor(r) for r in possible))
    assert charges[-1]==w[t]*(1+min(possible))
assert sum(charges)==F(5681,3072)
strong=(a*4096-e)/sum(charges)
assert strong>127*F(694,1000)
v=F(67,1000)
assert v*(1-v)>F(1,16)
local=8190*v**4/(2*(1-v*v))
assert local<F(83,1000)
# J(x) = integral from 0 to x of (x-t)/(1-t*t) dt
x=F(1,256)
assert 4095*x*x/(2*(1-x*x))<F(32,1000)
print("weights",*w)
print("log K >",h,"> 74 log 2")
print("refined charges",*charges,"sum",sum(charges))
print("refined log K >",strong,"> 127 log 2")
print("local <",local,"< .083")
print("one more round < .032")
