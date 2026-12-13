"""Exact spline identities via SymPy and rigorous inequalities via python-flint."""
import sympy as sp
from flint import arb, ctx
ctx.prec = 256


def pieces(r):
    t = r**4-r**3
    den = t+4*r**2-r+1
    u, v, w = t+r**2, -2*t+r**2, t-r**2-r+1
    return (u,v,w), (-20*u/den, 40*(u-v)/(3*den), 10*(v-w)/den, 8*w/den)


def start(p, ell):
    a,b,c = [p[j-2]/ell**j for j in (2,3,4)]
    return a,b,c,1+a-b+c


def ident():
    x,r,ell = sp.symbols("x r ell")
    (u,v,w),p = pieces(r)
    P = 1+sum(a*x**j for j,a in enumerate(p,2))
    assert sp.cancel(P.subs(x,1)+1) == 0
    den = r**4-r**3+4*r**2-r+1
    assert sp.cancel(sp.diff(P,x)-40*x*(x-1)*(u+v*x+w*x*x)/den)==0
    for j in range(2,5):
        f = sp.diff(P,x,j)
        val = sp.cancel(r**j*f.subs(x,1)+f.subs(x,0))
        assert sp.rem(sp.fraction(val)[0], r**4-2*r**3-2*r+1, r) == 0
    Q = 1+sum(a*(x-1)**j for j,a in enumerate(start(p,ell),2))
    assert sp.cancel(Q.subs(x,0)) == 0
    assert sp.cancel(sp.diff(Q,x,2).subs(x,0)*ell**4
                     + 20*ell**4+18*p[0]*ell**2-14*p[1]*ell+8*p[2]) == 0


def certify():
    z = arb(1)+arb(3).sqrt()
    r = (z+(z*z-4).sqrt())/2
    (u,v,w),p = pieces(r)
    assert u>0 and w>0 and v*v-4*u*w<0
    def eq(t):
        return 20*t**4+18*p[0]*t**2-14*p[1]*t+8*p[2]
    a0,b0 = arb("3.76859321810393"),arb("3.76859321810396")
    assert eq(a0)<0 and eq(b0)>0
    ell = a0.union(b0)
    a,b,c,d = start(p,ell)
    assert a<0 and b>0 and c<0 and d<0 and -2*a+5*d>0
    slope, jump = -2*a+3*b-4*c+5*d, 48*(c-5*d)
    fifth = 120*p[3]/ell**5
    first = fifth-120*d
    assert slope>0 and jump>0 and fifth>0 and first>0
    total = 2*(first+fifth*(1+r**-5)/(1-r**-5))
    stretch = total.root(5)
    constant = stretch**3*slope/jump
    assert arb("0.39666899020") < constant < arb("0.39666899023")
    # Check the identity for the energy computed directly on the two pieces.
    def energy(coeff):
        vec = (6*coeff[1],24*coeff[2],60*coeff[3])
        return sum(m*n/(i+j+1) for i,m in enumerate(vec) for j,n in enumerate(vec))
    raw = 2*(energy((a,b,-c,d))+energy(p)/(ell**5*(1-r**-5)))
    assert (raw+total-jump*slope).contains(0)
    return r,ell,stretch,constant


if __name__ == "__main__":
    ident()
    print(certify())
