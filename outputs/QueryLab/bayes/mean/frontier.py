"""Dimension-two limiting mean and second-moment factors for a common list.

Input tau is the second-moment weight times B_v/A_v.  The functions
return normalized factors.  They do not estimate the curvature distribution.
"""
from math import inf, isfinite, log1p, pi, sqrt
from scipy.optimize import brentq

J2 = 5/(18*sqrt(3))
J4 = 14/405


def parameters(tau):
    """Return x=1/(r0²-1) and H/r0. Requires 1e-300 <= tau <= 1e300."""
    if not 1.e-300 <= tau <= 1.e300:
        raise ValueError("positive finite tau outside numerical range")
    # x*tau lies between 1/3 and 1/2; this bracket stays well scaled.
    u = brentq(lambda z: 2*z+tau*log1p(z/tau)-1, .3, .6,
               xtol=5.e-16, rtol=1.e-15)
    x = u/tau
    return x, 1+.5*(log1p(x)/x)


def factors(tau):
    """Return mean/optimal mean, second moment/B_v at the given local weight."""
    if tau == 0:
        return 1., inf
    if tau == inf:
        return 9/8, 27/8
    x, h = parameters(tau)
    # Compute ((1+x)*log(1+x)-x)/x^2 without cancellation near zero.
    if x < .01:
        ratio = sum((-x)**n / ((n+1)*(n+2)) for n in range(10))
    else:
        ratio = ((1+1/x)*log1p(x)-1)/x
    return h*(1-.5*ratio), h*h*((1+1/x)*log1p(x)+.5)


def conditional(v, weight):
    """Return mean and second moment of normalized loss given fitted scale v."""
    if not (isfinite(v) and v > 0 and weight >= 0):
        raise ValueError("require positive finite v and nonnegative weight")
    a, b = 8*pi*J2*v, 32*pi*pi*J4*v*v
    p, q = factors(weight*(b/a))
    return a*p, b*q


def radial_multiplier(y, tau):
    """Optimal s(y) for y=exp(-squared standard radius / 4)."""
    if not 0 < y <= 1 or not 1.e-120 <= y:
        raise ValueError("use 1e-120 <= y <= 1")
    if tau == 0:
        return 1.
    if tau == inf:
        return (2/3)*y**(-1/3)
    x,h = parameters(tau)
    # t=z(y)/r0 satisfies a*t^3 + (1-a)*(t^3-t) = a/y.
    # Set w=t*y^(1/3) to keep the unknown bounded.
    a = 1/(1+x)
    u = y**(1/3)
    if y == 1:
        return 1/h
    lo = max(u, a**(1/3))
    # Increase endpoints to include round-off at either root.
    w = brentq(lambda w: (w-u)*(w+u)*w + a*(u*u*w-1),
               lo*(1-1.e-12), 1.+1.e-12, xtol=1.e-90, rtol=2.e-15,
               maxiter=400)
    return w/(u*h)

