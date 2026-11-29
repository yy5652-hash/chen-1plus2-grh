"""Ordinary sieve from exact prefix Fourier coefficients and the Buchstab identity."""
from fractions import Fraction as Q
from functools import cache

from flint import arb, ctx
from codex2_support import ball, integer_part, primes_to
from p3_primes import PrimeMeasure

ctx.prec = 288
GRID = 32
MAXLOG = 36
SCALE = 10**24
ZERO = arb(0)


def up(value):
    return int((value*SCALE).upper().ceil().unique_fmpz())


def ceildiv(n, d):
    return -(-n//d)


@cache
def measure():
    return PrimeMeasure()


@cache
def primes_at(z):
    return tuple(primes_to(integer_part(ball(z).exp()))[1:])


@cache
def volume(z):
    prod = Q(1)
    for p in primes_at(z):
        prod *= Q(p-2,p-1)
    return ball(prod)


@cache
def block_options(z):
    # In a Bonferroni tail with sum g<1 each folded coefficient has the
    # sign of its conductor. The character mass and its log moment are
    # elementary symmetric polynomials and their marked derivatives.
    degree = 5
    ps = primes_at(z)
    rows = [[] for _ in ps]
    vh, head_log = arb(1), ZERO
    for h in range(min(11,len(ps))):
        if h:
            p = ps[h-1]
            vh *= arb(p-2)/(p-1)
            head_log += arb(p).log()
        rv = vh/volume(z)
        surv = Q(1)
        local = [Q(1)]+[Q(0)]*degree
        mass = [Q(1)]+[Q(0)]*degree
        moment = [ZERO]*(degree+1)
        for i in range(h,len(ps)):
            p = ps[i]
            g = Q(1,p-1)
            logp = arb(p).log()
            w = 1-2*g
            surv *= 1-g
            for k in range(min(i-h+1,degree),0,-1):
                moment[k] += ball(w)*moment[k-1]+ball((1-g)*mass[k-1])*logp
                mass[k] += w*mass[k-1]
                local[k] += g*local[k-1]
            if not local[1] < 1:
                break
            central, count, logs = Q(1),Q(1),ZERO
            for k in range(1,min(i-h+1,degree)+1):
                side = k%2
                central += (-1 if side else 1)*local[k]
                count += mass[k]
                logs += moment[k]
                if head_log+k*logp >= 54:
                    break
                gap = rv*ball((surv-central) if side else (central-surv))
                weighted = rv*(1<<h)
                rows[i].append((side,max(0,up(gap)),up(weighted*ball(count)),
                                up(weighted*(logs+head_log*ball(count)/2)),up(rv)))
    return rows


@cache
def witness(anchor, a, z, twist):
    # Bounds are for deviations from the exact local main term in units
    # X V_N(z)/phi(m). k/GRID is an upper bound on log(m).
    primes = primes_at(z)
    assert Q('42.83') <= a <= 60 and 3 < z <= 6
    cap = MAXLOG*GRID
    slope = ball(Q(254602, 10**6))
    unit = 6*(-ball(anchor)/2).exp()
    chains = 10000*(-ball(a)/2).exp()
    inv_v = 1/volume(z)
    logs = [arb(k)/GRID for k in range(cap+1)]
    costs = [unit*t.exp() for t in logs]
    offset = ball(Q('0.29718') if twist else Q('0.09378'))
    errors = [(slope*t-offset).max(ZERO)+chains for t in logs]
    pole = unit*ball(Q(7, 12))
    partial_volume, head_log = arb(1), arb(0)
    cond0 = [up(fee*err) for fee,err in zip(costs,errors)]
    cond1 = [up(fee*slope) for fee in costs]
    pole_grid = up(pole)
    block = block_options(z)

    def exact(h, ratio, meanlog):
        return [up(ratio*((1<<h)*fee*(err+slope*meanlog)+pole))
                for fee, err in zip(costs, errors)]

    upper = exact(0, inv_v, ZERO)
    limit = up(inv_v)
    lower = [min(d, limit) for d in upper]
    ug = [0]*len(upper)
    dg = [limit if d > limit else 0 for d in upper]
    for h,p in enumerate(primes,1):
        tick = integer_part(GRID*arb(p).log())+1
        old_ratio = up(partial_volume*inv_v)
        partial_volume *= arb(p-2)/(p-1)
        ratio = partial_volume*inv_v
        trivial = up(ratio)
        head_log += arb(p).log()
        full = exact(h, ratio, head_log/2) if head_log < 54 else None
        new_upper, new_lower, new_ug, new_dg = [], [], [], []
        for k in range(cap+1):
            child = k+tick
            if child <= cap:
                gu = ug[k]+ceildiv(dg[child],p-1)
                eu = upper[k]-ug[k]+ceildiv(lower[child]-dg[child],p-1)
                gd = dg[k]+ceildiv(ug[child],p-1)
                ed = lower[k]-dg[k]+ceildiv(upper[child]-ug[child],p-1)
                if gd+ed >= trivial:
                    gd,ed = trivial,0
            else:
                gu,eu = ug[k]+ceildiv(old_ratio,p-1),upper[k]-ug[k]
                gd,ed = trivial,0
            if full is not None and full[k] < gu+eu:
                gu,eu = 0,full[k]
            if full is not None and full[k] < gd+ed:
                gd,ed = 0,full[k]
            new_upper.append(gu+eu)
            new_lower.append(gd+ed)
            new_ug.append(gu)
            new_dg.append(gd)
        for side,gap,count,mom,pole_mass in block[h-1]:
            target,gaps = (new_lower,new_dg) if side else (new_upper,new_ug)
            fixed = gap+ceildiv(pole_grid*pole_mass, SCALE)
            for k, (c0,c1) in enumerate(zip(cond0,cond1)):
                value = fixed+ceildiv(c0*count+c1*mom, SCALE)
                if value < target[k]:
                    target[k],gaps[k] = value,gap
        upper, lower, ug, dg = new_upper, new_lower, new_ug, new_dg
    return ug, [v-g for v,g in zip(upper,ug)], dg[0], lower[0]-dg[0]


@cache
def mass_from(lo, hi):
    return measure().mass(lo, hi)[1]


def weighted_primes(start, stop, coeffs, power):
    # On each grid bin use a suffix-majorized height. Abel summation charges
    # a single tail mass for each upward jump, even beyond the prime table.
    left = start
    bins = []
    while left < stop:
        j = int(GRID*left)+1
        right = min(Q(j, GRID), stop)
        correction = 1/(1-(-ball(left)).exp())
        if power == 2:
            correction *= (-ball(left)).exp()
        bins.append((left, up(correction*arb(coeffs[power*j])/SCALE)))
        left = right
    # Positive layer cake works also when 1/(p-1) corrections are decreasing.
    # Use a separate exact prefix below log 19, not a new RH fee per bin.
    finite = ZERO
    split = next((i for i, (x, _) in enumerate(bins) if x >= 19), len(bins))
    for i, (x, h) in enumerate(bins[:split]):
        end = bins[i+1][0] if i+1 < len(bins) else stop
        finite += arb(h)/SCALE*mass_from(x, end)
    tail = bins[split:]
    if tail:
        heights = []
        for _, h in tail:
            heights.append(max(h, heights[-1] if heights else 0))
        old = 0
        for (x, _), h in zip(tail, heights):
            finite += arb(h-old)/SCALE*mass_from(x, stop)
            old = h
    return finite


@cache
def components(a, anchor, z, y):
    assert Q('42.83') <= a <= anchor <= 60 and 3 < z <= 6 and 12 < y <= 22
    assert ball(z).exp() > 59
    ug,ue,_,_ = witness(anchor,a,z,True)
    _,_,dg,de = witness(anchor,a,z,False)
    one = [SCALE]*len(ug)
    half = [weighted_primes(z,y,v,1)/2 for v in (one,ug,ue)]
    squares = [weighted_primes(z,Q(12),v,2)/2 for v in (one,ug,ue)]
    return dg,de,tuple(map(up,half)),tuple(map(up,squares))


def ordinary_coefficients(a, anchor, z, y):
    dg,de,half,sq = components(a,anchor,z,y)
    factor = (ball(anchor-a)/2).exp()
    return (half[0],dg+half[1],up(factor*(de+half[2])/SCALE),
            sq[0]+sq[1],up(factor*sq[2]/SCALE))


def elementary_tail(ell,z,y):
    v = volume(z)
    tail = ball(ell)/(6*v)*(1/arb(integer_part(arb(12).exp()))
                           +1/arb(integer_part(ball(y).exp())))
    return up(tail+9*ball(ell)*(-ball(ell)/2).exp()/(2*v))


def ordinary_at(a, anchor, z, y, ell):
    ideal,gap,fee,sg,se = ordinary_coefficients(a,anchor,z,y)
    decay = (-ball(ell-a)/2).exp()
    return (ideal,gap,up(decay*fee/SCALE),sg+up(decay*se/SCALE),elementary_tail(ell,z,y))


if __name__ == "__main__":
    a = Q('42.83')
    values = ordinary_at(a,a,Q(35,8),Q(15),a)
    print("scale",SCALE,"medium, truncation, progression, finite squares, tail",*values)
    assert sum(values) < SCALE
