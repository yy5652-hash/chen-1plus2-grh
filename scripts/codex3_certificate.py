"""Closed cell certificates for the Chen sieve across the all-large transition."""
from bisect import bisect_right
from fractions import Fraction as F
from functools import cache, lru_cache
from hashlib import sha256

from flint import arb
from codex2_principal import f_integral
from codex2_support import ball, integer_part, primes_to, support
from codex2_windows import SCALE, integrals, prime_envelope, prime_mass, spacing
from codex3_ordinary import Y, Z, ordinary, upper, volumes


def all_large(a, b, y, z=Z, step=F(1, 16)):
    excess = b-3*y
    if excess <= 0:
        return 0
    mass = []
    left = F(0)
    while left < excess:
        right = min(left+step, excess)
        mass.append(upper(prime_mass(y+left, y+right)))
        left = right
    # Only degrees d with d*step < excess can contribute (f(0)=0).
    def multiply(old):
        out = [0]*len(mass)
        for i, x in enumerate(old):
            for j in range(len(mass)-i):
                out[i+j] += x*mass[j]
        return out
    cube = multiply(multiply(mass))
    bound = arb(0)
    for d, value in enumerate(cube):
        lo = max(F(0), a-3*y-(d+3)*step)
        hi = excess-d*step
        # Three simultaneous majorants for exp(-2t)(1-exp(-t)).
        height = ball(F(4, 27)).min((-2*ball(lo)).exp()*(1-(-ball(hi)).exp()))
        bound += height*value
    return upper(ball(b)*bound/(volumes(z)[1]*SCALE**3))


MAX_SIEVE_CAP = 368


@cache
def sieve_primes():
    return primes_to(integer_part((arb((MAX_SIEVE_CAP-1)//3)/8).exp()))


@cache
def full_factors():
    # A prime above the intrinsic upper cutoff can never change that root.
    # Process equal ticks together, retaining the signed local sums themselves.
    maximum_tick = (MAX_SIEVE_CAP-1)//3
    primes = sieve_primes()
    start = 1  # skip 2
    previous = [[arb(1)]*(MAX_SIEVE_CAP+1) for _ in range(2)]
    for j in range(1,maximum_tick+1):
        end = bisect_right(primes,integer_part((arb(j)/8).exp()),lo=start)
        if end == start:
            continue
        count = min(end-start,MAX_SIEVE_CAP//j)
        elementary = [arb(1)]+[arb(0)]*count
        for i in range(start,end):
            g = 1/arb(primes[i]-1)
            for t in range(min(count,i-start+1),0,-1):
                elementary[t] += g*elementary[t-1]
        new = [side.copy() for side in previous]
        for side in (0,1):
            for k in range(MAX_SIEVE_CAP+1):
                for t in range(1,count+1):
                    parity = (side+t-1)%2
                    if k-(t-1)*j < (j if parity else 3*j+1):
                        break
                    new[side][k] += (-1)**t*elementary[t]*previous[1-parity][k-t*j]
        previous = new
        start = end
    return previous[0]


def principal_factor(cap, b, z):
    assert cap <= MAX_SIEVE_CAP
    out = full_factors()[cap]/volumes(z)[1]
    cutoff = F((cap-1)//3,8)
    product = 1
    budget = integer_part(ball(b).exp())
    floor_z = integer_part(ball(z).exp())
    primes = sieve_primes()
    for i in range(bisect_right(primes,floor_z),
                   bisect_right(primes,integer_part(ball(cutoff).exp()))):
        p = primes[i]
        product *= p
        if product > budget:
            break
        out *= arb(p-1)/(p-2)
    return out


@cache
def character_bands(cap):
    return support(cap)


@lru_cache(maxsize=3000)
def pair_mass(ell, b, y):
    y0 = y-F(1,100)
    end = ell-y-y0
    if end <= 0:
        return arb(0)
    t, value = F(0), arb(0)
    while t < end:
        w = ell-t
        kernel = ball((w-y)*(w-y0)/(y*y0)).log()/ball(w)
        right = min(t+F(1,16),end)
        value += kernel*(f_integral(t,b)-f_integral(right,b))
        t = right
    def eps(u):
        return 3*ball(u)*(-ball(u)/2).exp()/25
    variation = ball(F(4,27))*(2+ball(F(25,12)/b))
    return value + variation*(eps(y0)*(ball((ell-y0)/y).log()+2*eps(y))
                              +eps(y)*ball((ell-y)/y0).log())


def medium(a, b, y, caps, z=Z):
    last = min(y, b-2*y)
    assert z < last and b-z < 4*(y-F(1,100))
    cuts = [z] + [F(int(48*(z+t*(last-z))),48) for t in (F(54,100),F(4,5))] + [last]
    volume = volumes(z)[1]
    principal = character = endpoint = arb(0)
    for l, r, cap in zip(cuts, cuts[1:], caps):
        short = (b-l)/2
        eta = min(F(4,5), (short-y)/2)
        cutoff = F((cap-1)//3,8)
        assert l < r and eta > 0 and z <= cutoff < y-F(1,40) and y-F(1,40)>12
        # Summation by parts for a decreasing step majorant on this q group.
        x, prev, charge = l, None, arb(0)
        while x < r:
            h = pair_mass(b-x,b,y)
            if x <= cutoff:
                h *= 1+1/(ball(x).exp()-2)
            units = upper(h)
            if prev is not None:
                assert units <= prev
                charge += arb(prev-units)/SCALE*prime_mass(l,x)
            prev = units
            x = min(x+F(1,16), r)
        charge += arb(prev)/SCALE*prime_mass(l,r)
        principal += ball(6*b/4)*charge*principal_factor(cap,b,z)

        bands, den = character_bands(cap)
        hq, bq = spacing(l,r)
        hr, br = spacing(y,short,eta)
        he, be = spacing(y-F(1,40),y)
        middle = prime_envelope(y,short,F(1,40),eta,b)
        for weight, low, high, left, right in (
                (F(1,4),y,short,F(1,100),eta),
                (F(1,2),short+eta,b-l-y,eta,F(4,5))):
            long = prime_envelope(low,high,left,right,b)
            curves = {k:integrals(long,middle,arb(k)/8) for k,_ in bands}
            family = arb(0)
            for (k, j), number in bands.items():
                inv = (-arb(j)/8).exp()
                single, double = curves[k]
                bound = (hq+bq*inv).sqrt() * (
                    ((hr+br*inv).sqrt()*single).min(double+(he+be*inv).sqrt()*single))
                family += number*bound
            character += ball(weight)*family/den
        endpoint += 6*ball(b)*(2*(ball(cutoff)-ball(a))).exp()/volume
    char_multiplier = 6*ball(a)*(-ball(a)/2).exp()/volume
    return upper(principal), upper(character*char_multiplier), upper(endpoint)


def certificate(a, b, caps, y, z):
    assert 42 <= a <= b < z+3*y
    o = ordinary(a,b,y,z)
    p, c, e = medium(a,b,y,caps,z)
    t = all_large(a,b,y,z)
    lower = o-p-c-e-t
    return (a,b,z,y,*caps,o,p,c,e,t,lower)


def closed_cell(a,b):
    if a < 54:
        z = F(int(8*a*F(96,1000)+F(1,2)),8)
        y = F(int(8*(b/3+F(11,10))),8)
        caps = tuple(int(3*a)+d for d in (-4,-9,-14))
    elif a < 60:
        z = F(int(8*a*F(11,120)),8)
        y = F(int(8*(b/3+F(7,8))),8)
        caps = tuple(int(3*a)+d for d in (2,-6,-14))
    elif a < 62:
        z, y = Z, Y
        caps = tuple(int(3*a)+d for d in (10,0,-8))
    else:
        z = F(int(8*a*F(11,120)),8)
        y = F(83,4) if a == 62 and b == 63 else F(int(8*(b/3+F(7,8))),8)
        caps = tuple(min(MAX_SIEVE_CAP,int(3*a)+d) for d in (10,0,-8))
    row = certificate(a,b,caps,y,z)
    if row[-1] > 0:
        yield row
        return
    assert b-a > F(1,32), f"no certificate on [{a},{b}]: {row[-1]}"
    middle = (a+b)/2
    yield from closed_cell(a,middle)
    yield from closed_cell(middle,b)


if __name__ == "__main__":
    ranges = [(F(4283,100),43,F(1)), (43,49,F(1,4)), (49,55,F(1,2)),
              (55,60,F(1)), (60,63,F(1)), (63,75,F(1)), (75,90,F(1)),
              (90,105,F(1)), (105,120,F(1))]
    digest = sha256()
    end = ranges[0][0]
    worst = None
    total = 0
    for start, stop, width in ranges:
        assert end == start
        a = F(start)
        rows = []
        while a < stop:
            b = min(a+width,F(stop))
            for row in closed_cell(a,b):
                assert row[0] == end and row[1] > end and row[-1] > 0
                end = row[1]
                rows.append(row)
                digest.update((" ".join(map(str,row))+"\n").encode("ascii"))
                if row[-2]:
                    print("all-large",*row,flush=True)
            a = b
        assert end == stop
        smallest = min(rows,key=lambda row:row[-1])
        print("band",start,stop,len(rows),"weakest",*smallest[:2],smallest[-1],flush=True)
        if worst is None or smallest[-1] < worst[-1]:
            worst = smallest
        total += len(rows)
    assert end == 120
    print("weakest row",*worst,flush=True)
    print("cells",total,"directed-row sha256",digest.hexdigest(),flush=True)
