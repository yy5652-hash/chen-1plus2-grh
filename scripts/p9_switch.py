"""Finite switched sieve: exact head times quadratic Bonferroni, folded before norms."""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache, lru_cache
from itertools import combinations

from flint import arb
from codex2_support import ball, integer_part, primes_to
from codex2_windows import integrals, prime_envelope
from p9_ordinary import SCALE, ZERO, ceildiv, mass_from, measure, primes_at, up, volume

DELTA = Q(1, 100)
COARSE = 8
FINE = 64


@cache
def ell_cost(p):
    high = 1+integer_part(FINE*arb(p).log())
    lo = integer_part(FINE*(arb(p*(p-2))/(2*p-3)).log())
    return high, lo


@lru_cache(maxsize=96)
def folded(h, cutoff):
    ps = primes_to(cutoff)[1:]
    assert 0 <= h <= len(ps) and len(ps) > 0
    head, tail = ps[:h], ps[h:]
    # After multiplying by phi(p), both primitive-projector norm factors
    # dominate one. Head or tail deletion is thus safe even above z.
    assert all(p-2 >= 1 and 2*p-3 >= p for p in ps)
    g = {p:Q(1,p-1) for p in tail}
    one = sum(g.values(), Q(0))
    two = (one*one-sum((v*v for v in g.values()), Q(0)))/2
    def units(q):
        return ceildiv(SCALE*q.numerator,q.denominator)
    central = 1-one+two
    hv = Q(1)
    head_bands = {(0,0):1}
    for p in head:
        hv *= Q(p-2,p-1)
        high, low = ell_cost(p)
        new = defaultdict(int, head_bands)
        for (i,j), n in head_bands.items():
            new[i+high,j+low] += n
        head_bands = dict(new)
    tail_bands = defaultdict(int)
    tail_bands[0,0] = units(central)
    for p in tail:
        tail_bands[ell_cost(p)] += units((1-g[p])*abs(1-one+g[p]))
    for p,q in combinations(tail, 2):
        i,j = ell_cost(p)
        k,m = ell_cost(q)
        tail_bands[i+k,j+m] += units((1-g[p])*(1-g[q]))
    bands = defaultdict(int)
    for (i,j), n in head_bands.items():
        for (k,m), w in tail_bands.items():
            if i+k:  # globally principal contribution is handled algebraically
                divide = FINE//COARSE
                bands[(i+k+divide-1)//divide, (j+m)//divide] += n*w
    tv = Q(1)
    for p in tail:
        tv *= 1-g[p]
    return ball(central/tv), ball(hv), dict(bands)


def ratio(z, cutoff, b):
    result = arb(1)
    if cutoff < integer_part(ball(z).exp()):
        for p in primes_at(z):
            if p > cutoff:
                result *= arb(p-1)/(p-2)
    else:
        # Prime divisors of an even N have at most b-log(2) log-budget.
        used = 2
        limit = integer_part(ball(b).exp())
        for p in primes_to(cutoff)[1:]:
            if p not in primes_at(z):
                used *= p
                if used > limit:
                    result *= arb(p-2)/(p-1)
    return result


@cache
def tangent_cost(x, a, b, y, ell):
    # A common convex majorant in L. Integrate the positive part of one
    # affine tangent against the nonnegative fixed kernel F_b.
    t = y-DELTA
    assert b-x < Q(7,2)*t
    vmax = b-x
    if vmax <= 2*t:
        return ZERO
    s = ball(max(2*t,(a+b)/2-x-Q(3,4)))
    base = ball(t)
    intercept = 2*(s/base-1).log()/s
    slope = (2/(s-base)-intercept)/s
    assert slope > 0
    height = (intercept+slope*(ball(ell-x)-s)).max(ZERO)
    d = height/slope
    c = [arb(1), -arb(1), ZERO, ZERO, ZERO, ZERO]
    for j in range(1,5):
        term = 1/(ball(b)*j)
        c[j] -= term
        c[j+1] += term
    area, moment = ZERO, ZERO
    for j, weight in enumerate(c, 2):
        tiny = (-j*d).exp()
        area += weight*(1-tiny)/j
        moment += weight*((1-tiny)/(j*j)-d*tiny/j)
    disc = measure().uniform_error(t,vmax-t)
    peak = ball(Q(4,27)).min(ball(vmax-2*t))
    return height*area-slope*moment+peak*disc*(2*ball((vmax-t)/t).log()+disc)


@cache
def bulk_endpoints(l,r,a,b,y):
    costs = [ZERO,ZERO]
    x = l
    while x < r:
        end = min(x+Q(1,24),r)
        mass = mass_from(x,end)
        for i,ell in enumerate((a,b)):
            costs[i] += mass*tangent_cost(x,a,b,y,ell)
        x = end
    return tuple(c*ball(3*ell/2) for c,ell in zip(costs,(a,b)))


@cache
def spacing(l, r, taper=Q(0)):
    mesh = Q(1,8)
    cuts = [l]
    for end in (r, r+taper):
        while cuts[-1] < end:
            cuts.append(min(cuts[-1]+mesh, end))
    diag = off = suffix = ZERO
    for x,y in reversed(list(zip(cuts,cuts[1:]))):
        h = ball(Q(1) if x <= r else (r+taper-x)/taper)
        e0, e1 = (ball(x)/2).exp(), (ball(y)/2).exp()
        suffix += 2*h*(e1-e0)
        mass = mass_from(x,y)
        diag += mass*h*h
        off += mass*h*e1*suffix
    diag = diag.min(mass_from(l,r+taper))
    return diag, off.min(diag*((ball(r+taper).exp()-ball(l).exp())/2))


@cache
def windows(l,r,b,y):
    top = b-l-y+DELTA
    assert top > y
    env = prime_envelope(y,top,DELTA,Q(4,5),b)
    return spacing(l,r), spacing(y-DELTA,top,Q(4,5)), env


@cache
def roots(grid):
    return (-arb(grid)/COARSE).exp()


def spectrum(bands,w):
    (hq,bq),(hr,br),env = w
    lows = {j for _,j in bands}
    highs = {i for i,_ in bands}
    norm_q = {j:(hq+bq*roots(j)).sqrt() for j in lows}
    norm_r = {j:(hr+br*roots(j)).sqrt() for j in lows}
    curves = {i:integrals(env,env,arb(i)/COARSE) for i in highs}
    total = ZERO
    for (i,j), n in bands.items():
        single, double = curves[i]
        total += n*norm_q[j]*(norm_r[j]*single).min(double)
    return total/(4*SCALE)


def group_endpoints(a,b,z,y,l,r,h,cutoff):
    assert 1 <= h <= len(primes_to(cutoff))-1
    assert cutoff < ball(l).exp() and cutoff < ball(y-DELTA).exp()
    gap,head,bands = folded(h,cutoff)
    factor = gap*ratio(z,cutoff,b)
    chars = spectrum(bands,windows(l,r,b,y))*head/volume(z)
    costs = []
    for ell,p in zip((a,b),bulk_endpoints(l,r,a,b,y)):
        char = 6*ball(ell)*(-ball(ell)/2).exp()*chars
        endpoint = ZERO if cutoff <= ball(z).exp() else 6*ball(ell)*cutoff**2*(-2*ball(ell)).exp()/volume(z)
        costs.append((up(p*factor),up(char),up(endpoint)))
    return costs
