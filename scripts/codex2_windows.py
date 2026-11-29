"""GRH prime-window and Mellin bounds. All upper certificates use 256-bit Arb."""
from bisect import bisect_right
from fractions import Fraction as F
from functools import cache
from flint import arb
from codex2_support import ball, integer_part, primes_to

SCALE = 10**62
SMALL = primes_to(162755)  # exceeds exp(12)


def upper(x):
    return int((x.upper()*SCALE).ceil().unique_fmpz())


def maximum(x, y):
    return x.max(y)


@cache
def prime_mass(l, r):
    a, b = ball(l), ball(r)
    if r <= 12:
        i = bisect_right(SMALL, integer_part(a.exp()))
        j = bisect_right(SMALL, integer_part(b.exp()))
        return sum((1/arb(p) for p in SMALL[i:j]), arb(0))
    if l < 12:
        return prime_mass(l, F(12)) + prime_mass(F(12), r)
    eps = (a*(-a/2).exp() + b*(-b/2).exp())/25
    return (b/a).log() + (3*eps).min(eps + (b-a)*(a+1)*(-a/2).exp()/25)


def spacing(l, r, taper=F(0)):
    """H and B for a sharp left edge, plateau [l,r], falling ramp of width taper."""
    mesh = F(1,8)
    cuts = [l]
    for end in (r, r+taper):
        while cuts[-1] < end:
            cuts.append(min(cuts[-1]+mesh, end))
    diag, companion, suffix = arb(0), arb(0), arb(0)
    for x, y in reversed(list(zip(cuts, cuts[1:]))):
        h = ball(F(1) if x <= r else (r+taper-x)/taper)
        e0, e1 = (ball(x)/2).exp(), (ball(y)/2).exp()
        suffix += 2*h*(e1-e0)
        mass = prime_mass(x,y)
        diag += mass*h*h
        companion += mass*h*e1*suffix
    diag = diag.min(prime_mass(l, r+taper))
    span = (ball(r+taper).exp()-ball(l).exp())/2
    return diag, companion.min(diag*span)


@cache
def moments():
    # v=4/(4+t); integrate the logarithmic singularity at the left endpoint.
    n = 2048
    result = [arb(0) for _ in range(3)]
    prev = [arb(0) for _ in result]
    for i in range(n):
        l, r = arb(i)/n, arb(i+1)/n
        d = 64*(1-r)**2
        density = 16/((d+9*l*l)*(d+25*l*l)).sqrt()
        t = (4/r).log()
        nxt = [r, r*(t+1), r*(t*t+2*t+2)]
        for k in range(3):
            result[k] += (nxt[k]-prev[k])*density/arb.pi()
        prev = nxt
    return tuple(result)


@cache
def zero_constant(alpha):
    s = ball(alpha)+ball(F(1,2))
    delta = s-1
    m = 256
    z, dz = arb(1), arb(0)
    for n in range(2,m+1):
        v = arb(n)**(-s)
        z += v
        dz += v*arb(n).log()
    z += arb(m+1)**(-delta)/delta
    dz += arb(m)**(-delta)*(arb(m).log()/delta+1/delta**2)
    discount = sum(2*arb(p).log()/(arb(p)**(2*s)-1) for p in SMALL[:31])
    return maximum(arb(0), 2*(dz/z-discount) + 1/(3*s*s) - (2*arb.pi()).log())


@cache
def counts(t):
    """Valid affine counts (slope, constant) for a centred zero interval."""
    radius = ball(t)
    options = []
    for alpha in (F(3,4), F(1), F(5,4), F(3,2)):
        a, g = ball(alpha), zero_constant(alpha)
        c = (a*a+radius**2)/(2*a)
        options.append((c, c*g))
        for k in (F(1,2), F(1), F(2), F(4), F(8)):
            e = a*ball(k)
            c = (radius+e)/((e/a).atan()+((2*radius+e)/a).atan())
            options.append((c, c*(g+(1+(radius+e)/8).log())))
    # Selection only. Each pair is independently valid for all frequencies.
    return min(options, key=lambda row: float(14*row[0]+row[1]))


def powers(lo, hi):
    total = prime_mass(lo/2,hi/2)/2
    ln2 = arb(2).log()
    for k in range(3,25):
        a = maximum(ball(lo)/k, ln2)
        h = arb(k)/2
        total += ((-a*h).exp() + (a*(1-h)).exp()/(h-1))/k
    total += (1+arb(2)/(arb(25)/2-1))*arb(2)**(-arb(25)/2)/(25*(1-1/arb(2).sqrt()))
    return total


@cache
def prime_envelope(l, r, w, h, b):
    """Absolute prime sum <= const + slope log(vu) + freq log(4+|tau|)."""
    lo, hi = l-w, r+h
    a, u, t, top = map(ball,(l,r,lo,hi))
    wl, wh = ball(w), ball(h)
    # Area below the trapezoid divided by its abscissa.
    area = (u/a).log() + 1-t/wl*(a/t).log() + top/wh*(top/u).log()-1
    masses = [1/a, 1/a-1/u, 1/u]
    variations = [2/(wl*t), 2/(a*a), 2*top/(wh*u*u)]
    second = sum(variations)
    def height(x):
        if not x:
            return upper(area)
        z = ball(x)
        return upper(area.min(sum(m.min(v/z) for m,v in zip(masses,variations))/z))

    end = F(65536)
    x = F(0)
    prev = height(x)
    slope = constant = arb(0)
    while x < end:
        x = min(end, x+max(F(1,20), x/16))
        nxt = 0 if x == end else height(x)
        assert prev >= nxt
        mass = arb(prev-nxt)/SCALE
        c, d = counts(x)
        slope += mass*c
        constant += mass*d
        prev = nxt
    tail = 8*second/ball(end)
    slope += tail
    constant += tail*(zero_constant(F(1))+(4*ball(end)).log())
    omit = (-t/2).exp()/t
    fee = area*(-t/2).exp()/(1-(-2*t).exp()) + powers(lo,hi) + ball(b)*omit
    return constant+fee, slope+omit, slope


def integrals(s, r, log_bound):
    m0,m1,m2 = moments()
    sc, sd, st = s
    rc, rd, rt = r
    s0 = sc+sd*log_bound
    r0 = rc+rd*log_bound
    return s0*m0+st*m1, s0*r0*m0+(s0*rt+st*r0)*m1+st*rt*m2


if __name__ == "__main__":
    print("normalized Mellin moments", *(str(x)[:26] for x in moments()))
    print("centred count, radius 8", *(str(x)[:26] for x in counts(F(8))))
