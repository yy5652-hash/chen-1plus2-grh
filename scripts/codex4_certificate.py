"""A Selberg-square switched sieve; no public verifier code or tables."""
from fractions import Fraction as F
from functools import cache, lru_cache
from hashlib import sha256
from sys import argv

from flint import arb
from codex2_support import ball, primes_to
from codex2_windows import integrals, prime_envelope, prime_mass
from codex4_ordinary import DEN, ONE, ZERO, ordinary, upper, volume_bounds

DELTA = F(1,100)
C = ONE-arb(3).log()/2


@cache
def denominator_constants():
    product, mean = ONE, ZERO
    for p in primes_to(3000)[1:]:
        product *= 1+ONE/(p*(p-2))
        mean += arb(p).log()/(p-1)**2
    coeff = ONE
    for p in primes_to(3000)[1:]:
        q = arb(p)
        coeff *= 1+(2*q**(ONE/4)+q.sqrt())/(q*(q-2))
    # sum over odd n>2999 by integrals from 2999, with n/(n-2) <= 1.001
    k = arb(2999)
    coeff *= ((arb(1001)/1000)*(4/(3*k**(arb(3)/4))+1/k.sqrt())).exp()
    return product, mean, coeff


def lower_g(log_r):
    product, mean, coeff = denominator_constants()
    u = ball(log_r)
    harmonic = product*(u+arb.const_euler()+arb(2).log())/2-2*coeff*(-u/4).exp()
    return harmonic.max(product*(u-mean)*(1+2*C/u)/2)


@cache
def deletion_bound(b, first=3):
    prod, fee = 2, ONE
    limit = ball(b).exp()
    for p in primes_to(3000)[1:]:
        if p < first:
            continue
        prod *= p
        if prod > limit:
            return fee
        fee *= arb(p-1)/(p-2)
    raise ValueError("extend prime list")


@cache
def first_moment_constants():
    a0, a1, delta = ONE, ONE, ONE
    for p in primes_to(997)[1:]:
        a0 *= 1+ONE*2/(p*(p-2))
        a1 *= 1+ONE*2/((p-2)*arb(p).sqrt())
        if p <= 13:
            delta *= 1-ONE/p
    a0 *= (ONE/997).exp()
    a1 *= (arb(2)*997/(995*arb(997).sqrt())).exp()
    return a0,a1,delta


def tangent(ell,b,y):
    t = ball(y-DELTA)
    vmax = ball(ell)
    if ell <= 2*(y-DELTA):
        return ZERO
    assert vmax < ball(F(7,2))*t
    s = ball(max(2*(y-DELTA),ell-F(5,6)))
    k = 2*(s/t-1).log()/s
    slope = (2/(s-t)-k)/s
    assert slope > 0
    intercept = k+slope*(vmax-s)
    d = intercept/slope
    assert d > 0
    # Int_0^d (intercept-slope*x) exp(-j*x) dx
    def moment(j):
        return intercept/j-slope*(1-(-j*d).exp())/(j*j)
    m = [moment(j) for j in range(2,8)]
    area = m[0]-m[1]-sum((m[j]-m[j+1])/(j*ball(b)) for j in range(1,5))
    eps = 3*t*(-t/2).exp()/25
    tv = ball(F(4,27))*(2+ball(F(25,12))/ball(b))
    return area+2*tv*eps*((vmax/t-1).log()+eps)


@lru_cache(maxsize=1024)
def bulk(l,r,b,y):
    # The true smooth convolution (plus its discrepancy bound) is monotone in
    # ell on the indicated range. Use left heights and suffix maxima even if
    # two chosen tangents should cross.
    lefts = []
    x = l
    while x < r:
        lefts.append((x, min(r,x+F(1,8)), upper(tangent(b-x,b,y))))
        x = lefts[-1][1]
    prev = 0
    cost = ZERO
    for x,t,h in reversed(lefts):
        if h > prev:
            cost += arb(h-prev)/DEN*prime_mass(l,t)
            prev = h
    return cost


@cache
def cell_band(a,b,z,y,l,r,fraction):
    v = volume_bounds(int(8*z))[0]
    total = bulk(l,r,b,y)*ball(6*b*fraction)/v
    top = b-l-y+DELTA
    env = prime_envelope(y,top,DELTA,F(4,5),b)
    hq = prime_mass(l,r)
    bq = hq*(ball(r).exp()-ball(l).exp())/2
    q_corr = 1+1/(ball(l).exp()-2)
    n_tail = (ball(b)/(ball(z)*(ball(z).exp()-2))).exp()
    outer = ball(6*a*fraction)*(-ball(a)/2).exp()/v
    best = None
    for i in range(8,81,2):
        log_r = a/4-F(i,8)
        if not 0 < log_r < y-DELTA:
            continue
        rad = ball(log_r).exp()
        g = lower_g(log_r)
        assert g>0
        main = total*n_tail*(q_corr if log_r>l else ONE)/g
        pairs = ((rad+1)/2)**2
        # Joint normalization recovers one of the two deletion factors.
        a0,a1,delta = first_moment_constants()
        first_moment = rad*(a0/2+16*a1/(delta*rad.sqrt()))
        weighted_pairs = (first_moment/g)**2*deletion_bound(b,17)*n_tail
        pairs = pairs.min(weighted_pairs)
        hr = prime_mass(y-DELTA,top+F(4,5))
        br = hr*((ball(top+F(4,5))).exp()-ball(y-DELTA).exp())/2
        j1,j2 = integrals(env,env,ball(2*log_r))
        lcm = 2*rad
        double = j2*(hq.sqrt()*pairs+bq.sqrt()*lcm)
        mixed = j1*((hq*hr).sqrt()*pairs+((hq*br).sqrt()+(bq*hr).sqrt())*lcm+(bq*br).sqrt()*(1+ball(log_r)/2)**3)
        chars = outer*double.min(mixed)
        endpoint = 6*ball(b)*(2*(ball(log_r)-ball(a))).exp()/v
        row = (upper(main),upper(chars),upper(endpoint))
        cost = sum(row)
        if best is None or cost < best[0]:
            best = (cost,log_r,row)
    return best


def certify(a,b,z,y):
    assert 100<=a<b<=480 and z+3*y>b and 8*z==int(8*z) and 8*y==int(8*y)
    o = ordinary(a,b,z,y)
    last = b-2*y
    mid = min(y,last)
    assert z<mid and b-z< F(7,2)*(y-DELTA)
    # One group per class is adequate; widths limit the character envelopes.
    bands = []
    for l,r,w in ((z,mid,F(1,4)),(y,last,F(1,6))):
        while l<r:
            t = min(r,l+max(F(4),a/12))
            bands.append(cell_band(a,b,z,y,l,t,w))
            l=t
    p,c,e = (sum(item[2][j] for item in bands) for j in range(3))
    return (a,b,z,y,o,p,c,e,o-p-c-e),tuple(item[1] for item in bands)


def cut(x):
    return F(int(8*x+F(1,2)),8)


RANGES = ((120,140,1), (140,160,2), (160,200,2), (200,250,3),
          (250,325,4), (325,400,6), (400,475,8))


def closed(a,b):
    z,y = cut(a*F(93,1000)),cut(b/3+F(5,4))
    row, levels = certify(a,b,z,y)
    if row[-1]>0:
        yield row,levels
    else:
        assert b-a>F(1,8), (a,b,row[-1])
        m=(a+b)/2
        yield from closed(a,m)
        yield from closed(m,b)


def cover():
    end,number = F(120),0
    digest=sha256()
    worst=None
    for l,r,width in RANGES:
        a=F(l)
        group=[]
        while a<r:
            b=min(F(r),a+width)
            for row,levels in closed(a,b):
                assert row[0]==end<row[1] and row[-1]>0
                digest.update((" ".join(map(str,(*row,*levels)))+"\n").encode("ascii"))
                group.append(row)
                end=row[1]
            a=b
        w=min(group,key=lambda row:row[-1])
        number+=len(group)
        print("range",l,r,"cells",len(group),"weakest",w[0],w[1],"numerator",w[-1],flush=True)
        if worst is None or w[-1]<worst[-1]:
            worst=w
    assert end==475
    print("whole",number,"minimum",*worst,"sha256",digest.hexdigest(),flush=True)


if __name__ == '__main__':
    if len(argv)>1:
        for item in argv[1:]:
            a,b,z,y = map(F,item.split(','))
            row, levels = certify(a,b,cut(z),cut(y))
            print(*row[:4],*(round(v/DEN,8) for v in row[4:]),'levels',*levels,flush=True)
    else:
        cover()
