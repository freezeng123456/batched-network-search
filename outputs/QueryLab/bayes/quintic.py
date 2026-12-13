"""Analytic quintic design at smoothness 5/2. Standard library only."""
from math import sqrt, fsum, floor


def parameters():
    z = 1+sqrt(3)
    r = (z+sqrt(z*z-4))/2
    den = r**4-r**3+4*r*r-r+1
    u = r**4-r**3+r*r
    t = r**4-r**3
    def match(ell):
        return (den*ell**4 - 18*u*ell**2 - 28*t*ell
                - 12*t + 8*r*r + 4*r - 4)
    left, right = 3.,4.
    for _ in range(64):
        mid = .5*(left+right)
        if match(mid) < 0:
            left = mid
        else:
            right = mid
    ell = .5*(left+right)
    # P'(x) = 40*x*(x-1)*(U + V*x + W*x^2) / den
    v = -2*t+r*r
    w = t-r*r-r+1
    p = [1.,0.,-20*u/den,(40/3)*(u-v)/den,10*(v-w)/den,8*w/den]
    # Q(t)=sum d_j (t-1)^j. Q(0)=Q''(0)=0.
    d = [1.,0.,p[2]/ell**2,p[3]/ell**3,p[4]/ell**4]
    d.append(1+d[2]-d[3]+d[4])
    assert abs(2*d[2]-6*d[3]+12*d[4]-20*d[5]) < 1.e-12
    slope = -2*d[2]+3*d[3]-4*d[4]+5*d[5]
    fourth_jump = 48*(d[4]-5*d[5])
    p5 = 120*p[5]/ell**5
    first = p5-120*d[5]
    rest = p5*(1+r**-5)
    var = 2*(first+rest/(1-r**-5))
    scale = var**.2
    constant = scale**3*slope/fourth_jump
    assert abs(1/(fourth_jump/scale**4)**2 - .6*constant) < 1.e-12
    return r, ell, scale, first, rest, constant


def stencil(pairs=3):
    """Positive offset, signed coefficient, fraction per side, and limiting risk.

    This double-precision illustration is for finite stencils only.
    """
    if not 1 <= pairs <= 160:
        raise ValueError("use 1 to 160 pairs to keep fifth powers in range")
    r, ell, _, first, rest, _ = parameters()
    x = [1+ell*(r**j-1)/(r-1) for j in range(pairs)]
    w = [first]+[(-1)**j*rest*r**(-5*(j-1)) for j in range(1, pairs)]
    denom = 2*fsum(t*a for t,a in zip(x,w))
    w = [a/denom for a in w]
    def overlap(u,v):
        d, e = min(u,v), abs(u-v)
        return d**5/5 + e*d**4/2 + e*e*d**3/3
    noise = (2*fsum(abs(a) for a in w))**2
    bias = .5*fsum(a*b*overlap(t,s) for t,a in zip(x,w) for s,b in zip(x,w))
    scale = (2*noise/(3*bias))**.2
    return [(scale*t,a/scale,abs(a)/sqrt(noise)) for t,a in zip(x,w)], (
        noise/scale**2 + bias*scale**3)


def sampling_plan(center, n, pairs=2):
    """Unit circle observation locations and counts. Use posterior regression."""
    if n < 2*pairs:
        raise ValueError("each site needs a reading")
    sites, _ = stencil(pairs)
    plan = [((center+sign*x*n**(-.2)) % 1., p) for x,_,p in sites for sign in (-1,1)]
    extra = [p*(n-len(plan)) for _,p in plan]
    counts = [1+floor(a) for a in extra]
    for j in sorted(range(len(plan)), key=lambda i: floor(extra[i])-extra[i])[:n-sum(counts)]:
        counts[j] += 1
    assert min(counts) >= 1 and sum(counts) == n
    return [(z,k) for (z,_),k in zip(plan,counts)]


if __name__ == "__main__":
    print("r, ell, scale, first, rest, constant", parameters())
    assert abs(stencil(160)[1]-parameters()[-1]) < 1.e-12
    try:
        stencil(171)
    except ValueError:
        pass
    else:
        raise AssertionError("missing double-precision guard")
    for k in range(1,7):
        des, risk = stencil(k)
        assert abs(2*fsum(x*a for x,a,p in des) - 1) < 1.e-12
        assert abs(2*fsum(p for x,a,p in des) - 1) < 1.e-12
        assert len(sampling_plan(.2, 700, k)) == 2*k
        print("pairs, risk, relative excess", k, risk, risk/parameters()[-1]-1)
        if k == 2:
            print("two-pair design", des)
