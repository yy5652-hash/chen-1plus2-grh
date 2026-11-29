"""A three-prime GRH bound with one Poisson kernel per prime window."""
from fractions import Fraction as Q
from functools import cache
from math import exp
from flint import arb
from p11_sieve import (A, GRID, S, HEADS, SMALL, choices, error, expfloor, head_log,
                       inv_volume, mass, table, raw_support)


@cache
def moments():
    # Integrate log(4+|t|)^j against |(3/2+it)(5/2+it)|^{-1} dt/(2 pi).
    n = 512
    acc = [arb(0) for _ in range(4)]
    last = acc.copy()
    for i in range(1,n+1):
        r,l = A(i)/n,A(i-1)/n
        z = (4/r).log()
        den = 64*(1-r)**2
        dens = 16/(arb.pi()*((den+9*l*l)*(den+25*l*l)).sqrt())
        nxt = [r,r*(z+1),r*(z*z+2*z+2),r*(z**3+3*z*z+6*z+6)]
        acc = [v+dens*(b-a) for v,a,b in zip(acc,last,nxt)]
        last = nxt
    return tuple(acc)


def powers(lo,hi):
    left = Q(int(lo*GRID/2),GRID)
    right = Q(-(-hi*GRID//2),GRID)
    val = mass(left,right)[1]/2
    for j in range(3,25):
        k = A(j)/2
        x = (A(lo)/j).max(A(2).log())
        val += ((-k*x).exp()+((1-k)*x).exp()/(k-1))/j
    val += A(2)**(-A(25)/2)*(1+2/(A(25)/2-1))/(25*(1-1/A(2).sqrt()))
    return val


@cache
def envelope(left,right,rise,fall):
    # phi(v) = trapezoid(v)/v. Only nonprincipal primitive characters.
    lo,hi = left-rise,right+fall
    l,r,t,b,w,h = map(A,(left,right,lo,hi,rise,fall))
    assert lo>2 and right>=left and rise>0 and fall>0
    area = (r/l).log()-t/w*(l/t).log()+b/h*(b/r).log()
    masses = (1/l,1/l-1/r,1/r)
    variations = (2/(w*t),2/l**2,2*b/(h*r*r))
    v = sum(variations)
    grid = [A(0)]+[(A(17)/16)**j for j in range(-72,86)]
    grid_heights = [area]+[area.min(sum(m.min(d/x) for m,d in zip(masses,variations))/x)
                           for x in grid[1:]]
    opts = []
    for alpha in (Q(1),Q(5,4),Q(3,2),Q(2),Q(5,2),Q(3),Q(4)):
        a = A(alpha)
        mx = v*(1+(a/grid[-1])**2)
        for height,x in zip(grid_heights,grid[1:]):
            mx = mx.max(height*(a*a+x*x))
        sigma = a+A(1)/2
        c = ((sigma+1)/(2*arb.pi())).log()+1/sigma+1/(3*sigma**2)
        c += 2*(1/(sigma-1)**2+1/(A(1).exp()*sigma))
        slope = mx/(2*a)
        opts.append((slope*c.max(0),slope))
    const,slope = min(opts,key=lambda row:float(row[0]+20*row[1]))
    const += area*(-t/2).exp()/(1-(-2*t).exp())+powers(lo,hi)
    return const,slope


def spectral_polynomial(z,y,b,rise_q,rise_r,fall):
    c,d = envelope(z,b-2*y,rise_q,fall)
    g,f = envelope(y,b-z-y,rise_r,fall)
    # An imprimitive lift may omit q dividing its modulus. Only the q column
    # meets the sieve primes. Its worst deletion uses the complete log modulus.
    omit = (-A(z-rise_q)/2).exp()/A(z-rise_q)
    # Each polynomial is indexed by power of log(modulus), then log(4+|t|).
    curve = {(0,0):A(1)}
    for const,mod,freq in ((c,d+omit,d),(g,f,f),(g,f,f)):
        new = {}
        for (i,j),v in curve.items():
            for di,dj,w in ((0,0,const),(1,0,mod),(0,1,freq)):
                key = (i+di,j+dj)
                new[key] = new.get(key,0)+v*w
        curve = new
    return tuple(sum(v*moments()[j] for (i,j),v in curve.items() if i==k)
                 for k in range(4))


@cache
def head_variance(h):
    return sum((A(p).log()**2/4 for p in SMALL[:h]),A(0))


def integrated(poly,cap,h):
    avg = A(cap)+head_log(h)/2
    v = head_variance(h)
    return poly[0]+poly[1]*avg+poly[2]*(avg*avg+v)+poly[3]*(avg**3+3*avg*v)


def ratio(z,w,b):
    if w==z:
        return A(1)
    if w<z:
        return (mass(w,z)[1]/(1-2*(-A(w)).exp())).exp()
    saved = A(b)/A(z)/(A(z).exp()-2)
    return (saved-mass(z,w)[0]).exp().min(1)


@cache
def bulk(a,b,z,y,rise_q,rise_r,ell,right=None):
    # Bound the weighted reciprocal prime convolution with a positive tangent.
    t = y-rise_r
    q0 = z-rise_q
    assert (q0*GRID).denominator == (t*GRID).denominator == 1
    assert b-q0 < Q(7,2)*t
    acc = A(0)
    x = q0
    last = min(right,b-2*t) if right is not None else b-2*t
    while x < last:
        stop = min(x+Q(1,8),last)
        assert (stop*GRID).denominator==1
        s = A(max(2*t,(a+b)/2-x-Q(3,4)))
        k = 2*(s/A(t)-1).log()/s
        der = (2/(s-A(t))-k)/s
        assert der>0
        height = (k+der*(A(ell-x)-s)).max(0)
        d = height/der
        # Integral F(w)[height-der*w]_+ for F=e^-2w (1-e^-w).
        # Taylor majorant for log(1-exp(-w))/L gives four extra corrections.
        weights = [A(1),A(-1),A(0),A(0),A(0),A(0)]
        for j in range(1,5):
            weight = 1/(A(b)*j)
            weights[j] -= weight
            weights[j+1] += weight
        val = A(0)
        for j,w in enumerate(weights,2):
            val += w*(height/j+der*(-j*d).expm1()/(j*j))
        disc = 2*error(t)
        peak = (A(4)/27).min(A(b-x-2*t))
        val += peak*disc*(2*(A(b-x-t)/A(t)).log()+disc)
        acc += mass(x,stop)[1]*val
        x = stop
    return 3*A(ell)*acc/2


def switched(a,b,z,y,anchor,max_k,widths,cutoffs):
    rq,rr,fall = widths
    assert z+rq < y and y > rr and z+3*y>b and b-2*y>=z
    poly = spectral_polynomial(z,y,b,rq,rr,fall)
    ps = [bulk(a,b,z,y,rq,rr,ell) for ell in (a,b)]
    mid = (ps[0]+ps[1])/2
    decay = 3*A(anchor)*(-A(anchor)/2).exp()/2
    condq = 1/(1-1/(A(z-rq).exp()-1))
    candidates = []
    for w in cutoffs:
        assert w<y-rr and w>=4
        m = mid*condq*ratio(z,w,b)
        cut = int(w*GRID)
        for h in HEADS:
            ug,_,cnt = table(cut,h,max_k)
            cnt,_ = raw_support(cut,h,max_k,b)
            mult = decay*(1<<h)*inv_volume(int(z*GRID),h)
            # The float selects only a polynomial and its cap.
            coeff = tuple(float(s) for s in poly)
            v,hl = float(head_variance(h)),float(head_log(h))/2
            scale,main = float(mult),float(m)
            def score(k):
                u = k/GRID+hl
                fee = coeff[0]+coeff[1]*u+coeff[2]*(u*u+v)+coeff[3]*(u**3+3*u*v)
                return main*(1+ug[k]/S)+scale*cnt[k]*fee
            k = min(range(max_k+1), key=score)
            candidates.append((score(k),w,h,k))
    _,w,h,k = min(candidates)
    ug,_,cnt = table(int(w*GRID),h,max_k)
    cnt,_ = raw_support(int(w*GRID),h,max_k,b)
    main = (1+A(ug[k])/S)*ratio(z,w,b)*condq
    chars = A(3)/2*(1<<h)*inv_volume(int(z*GRID),h)*cnt[k]*integrated(poly,Q(k,GRID),h)
    tiny = 6*inv_volume(int(z*GRID))*A(2*w).exp()
    return [(main*p,chars*A(ell)*(-A(ell)/2).exp(),tiny*A(ell)*(-2*A(ell)).exp())
            for ell,p in zip((a,b),ps)],(w,h,k)
