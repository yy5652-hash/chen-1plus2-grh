"""Grouped one-sided Buchstab bounds; log ticks 1/8, integer grids 10^-62."""
from bisect import bisect_right
from fractions import Fraction as F
from functools import cache, lru_cache

from flint import arb, ctx
from codex2_ordinary import prime_bins
from codex2_support import ball, integer_part, primes_to
from codex2_windows import SCALE, prime_mass
from codex3_ordinary import head_options, upper, volumes

ctx.prec = 384
ZERO = arb(0)
ONE = arb(1)
HEAD_V = volumes(F(4))[1]
DEN = SCALE


def product_up(x, y):
    return (x*y+DEN-1)//DEN


@cache
def measure_bin(j):
    """Lower and upper sums of 1/(p-1) on the indicated tick."""
    l, r = F(j-1,8), F(j,8)
    if j <= 64:
        ps = primes_to(integer_part(ball(r).exp()))
        h = sum((1/arb(p-1) for p in ps[bisect_right(ps,integer_part(ball(l).exp())):]), ZERO)
        return h.lower(), h.upper()
    if j <= 165:
        h = prime_bins()[j][1]
        # In each fine bin p-1 <= (left+1) exp(1/1024).
        factor = (-ONE/1024).exp()*(1-(-ball(l)).exp())
        return (h*factor).lower(), h.upper()
    x, y = ball(l), ball(r)
    extra = ((x*(-x/2).exp()+y*(-y/2).exp())/25)
    err = (3*extra).min(extra + (y-x)*(x+1)*(-x/2).exp()/25)
    mid = (y/x).log()
    return (mid-err).max(ZERO).lower(), ((mid+err)/(1-(-x).exp())).upper()


@cache
def volume_bounds(j):
    if j <= 44:
        v = volumes(F(j,8))[1]
        return v.lower(), v.upper()
    v0, v1 = volume_bounds(j-1)
    lo, hi = measure_bin(j)
    gmax = 1/((arb(j-1)/8).exp()-1)
    return (v0*(-hi/(1-gmax)).exp()).lower(), (v1*(-lo).exp()).upper()


@cache
def base_options():
    return [[(gap*HEAD_V,m,mj) for gap,m,mj in side] for side in head_options(F(4))]


@lru_cache(maxsize=6)
def grouped_losses(a, end):
    # Raw losses in units X h V_N(z)/v. All caps below use this normalization.
    last = int(8*(a/2+4))
    unit = 6*(-ball(a)/2).exp()
    slope = ball(F(254602,10**6))
    sides = []
    for opts in base_options():
        row = []
        for k in range(last+1):
            u = arb(k)/8
            fee = unit*u.exp()
            fixed = fee*((slope*u-ball(F(9378,10**5))).max(ZERO)+100000*(-ball(a)/2).exp())+unit*7/12
            row.append(min(upper(gap+fixed*m+fee*slope*mj/8) for gap,m,mj in opts))
        sides.append(row)
    up, down = sides
    first = volumes(F(11,2))[0]
    for i,(p,c,v) in enumerate(first):
        if p <= 47:
            continue
        before, here = upper(first[i-1][2]), upper(v)
        u, d = [], []
        for k in range(last+1):
            h = k+c
            u.append(up[k]+((min(before,down[h]) if h<=last else before)+p-2)//(p-1))
            d.append(min(here,down[k]+(up[h]+p-2)//(p-1)) if h<=last else here)
        up, down = u, d
    for j in range(45,end+1):
        h = upper(measure_bin(j)[1])
        before = upper(volume_bounds(j-1)[1])
        here = upper(volume_bounds(j)[1])
        # For depth n charge all decreasing n-tuples by H^n/n!. Caps
        # apply to their whole nonnegative sum, also after deleting primes.
        mass = [DEN]
        for n in range(1,8):
            mass.append((product_up(mass[-1],h)+n-1)//n)
        depth = len(mass)-2
        cap = product_up(mass[depth],before)
        nxt_d = [cap]*(last+1)
        nxt_u = [product_up(mass[depth],v)+product_up(mass[depth+1],before) for v in up]
        for n in range(depth-1,-1,-1):
            w = mass[n]
            cap = product_up(w,before) if n else here
            missing_d = product_up(mass[n+1],before)
            cur_u = [product_up(w,v)+fee for v,fee in zip(up,nxt_d[j:]+[missing_d]*j)]
            cur_d = [min(cap,product_up(w,down[k])+fee) for k,fee in enumerate(nxt_u[j:])]
            cur_d.extend([cap]*(last+1-len(cur_d)))
            nxt_u,nxt_d = cur_u,cur_d
        up,down = nxt_u,nxt_d
    return up, down


def ordinary(a,b,z,y):
    assert 100<=a<=b<=480 and 8*z==int(8*z) and 8*y==int(8*y) and F(11,2)<=z<y
    start, end = int(8*z), int(8*y)
    u,d = grouped_losses(a,start)
    assert len(u)>end
    v = volume_bounds(start)[0]
    half = sum((measure_bin(j)[1]*(1+arb(u[j])/(DEN*v)) for j in range(start+1,end+1)), ZERO)/2
    eps = 3*ball(z)*(-ball(z)/2).exp()/25
    squares = ball(b)/(3*v)*(-ball(z)).exp()*(1/ball(z)+2*eps)
    sampling = 9*ball(a)*(-ball(a)/2).exp()/(2*v)
    return DEN-upper(arb(d[0])/(DEN*v)+half+squares+sampling)
