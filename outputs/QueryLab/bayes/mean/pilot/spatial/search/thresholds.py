"""Rigorous evaluation of one two-batch optimum and one attainable three-batch value."""
from flint import arb,ctx
ctx.dps=60
def phi(x):
    return (1+(x/arb(2).sqrt()).erf())/2
def call(price,t):
    a = -price.log()/t-t/2
    return phi(a+t)-price*phi(a)
def price_check(t,left,right,three):
    def difference(c):
        x=c-call(c,t) if three else c
        return 1+2*call(x,t)-c
    lo,hi=arb(left),arb(right)
    assert difference(lo)>0 and difference(hi)<0
    print("C3 rule" if three else "C2 optimum",left,right)
    return lo.union(hi)
def certificate():
    t=arb(1)
    c2=price_check(t,"1.520186134813","1.520186134814",False)
    c3=price_check(t,"1.589941073395","1.589941073396",True)
    gain=(c3/c2).log()
    first,second=c3-call(c3,t),c3
    p2=phi(-c2.log()/t-t/2)
    p3=phi(-first.log()/t-t/2)
    p4=phi(-second.log()/t-t/2)
    print("three-stage mark cutoffs",first,second)
    print("group fractions",1/(1+2*p2),1/(1+2*p3*(1+p4)))
    print("scaled mean gain",gain)
    print("probability of exact visit",c2/5,c3/5)
    print("absolute hit probability gain",(c3-c2)/5)
    print("proportional mean gap reduction",gain/(5/c2).log())
    assert gain>arb("0.04486") and (c3-c2)/5>arb("0.01395")
if __name__=="__main__":
    certificate()
