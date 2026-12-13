"""Checks mean and squared-risk factors by independent stationarity quadrature."""
from math import pi, tan, cos, exp, sqrt, log, inf
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from frontier import factors, radial_multiplier, J2, J4


def direct(tau):
    # Derive and solve the stationarity equation from the integrand in y,
    # without using (6), (7), or the density helper.  Set y=e^(-t).
    def val(t, mu):
        c = exp(-2*t/3)/mu
        d = 2*tau/mu
        hi = sqrt(c)+d**(1/3)
        return brentq(lambda w: w**3-c*w-d,0.,hi*1.01,
                      xtol=1.e-21, rtol=1.e-15)
    def integral(mu, j):
        def f(t):
            w=val(t,mu)
            return (w*exp(-2*t/3),exp(-4*t/3)/w,exp(-2*t/3)/(w*w))[j]
        return quad(f,0.,125.,epsabs=2e-12,epsrel=2e-12,limit=400)[0]
    mu=brentq(lambda m: integral(m,0)-1,.25,10*(1+tau),
              xtol=1.e-14, rtol=2.e-15)
    return (integral(mu,1),integral(mu,2)),mu


def test_stationary():
    errors=[]
    for tau in np.logspace(-10,10,17):
        ans,mu=direct(tau)
        calc=factors(tau)
        errors.append(np.max(np.abs(np.array(ans)/calc-1)))
        np.testing.assert_allclose(calc,ans,atol=1.e-11,rtol=2.e-11)
        for y in [1, .8, .001, 1.e-15, 1.e-90]:
            s=radial_multiplier(y,tau)
            np.testing.assert_allclose(mu*s**3,s+2*tau/y,rtol=1.e-11)
    print("largest relative deviation", max(errors))


def test_shape():
    # Integrate directly across six identical triangles of a unit-area hexagon.
    a = (2*sqrt(3))**(-.5)
    for n,j in [(1,J2),(2,J4)]:
        value=6*quad(lambda u:quad(lambda v:(u*u+v*v)**n,
                  -u*tan(pi/6),u*tan(pi/6))[0],0,a)[0]
        assert abs(value-j)<1.e-15
    t = np.logspace(-6,3,120)
    p,q = np.array([factors(z) for z in t]).T
    assert (np.diff(p)>0).all() and (np.diff(q)<0).all()
    assert np.allclose(factors(1.e80),factors(inf),rtol=1.e-14)
    small=1.e-8
    a,b=factors(small)
    assert abs((a-1)/small-1)<1.e-5 and abs(b-log(1/(2*small))-.5)<1.e-5

