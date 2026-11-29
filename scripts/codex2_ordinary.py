"""Ordinary signed sieve on the same cell, with independent exact prime counts."""
from fractions import Fraction as F
from functools import cache
from math import isqrt
from flint import arb
from codex2_cell import A, B, Y, Z
from codex2_support import ball, cost, head_sums, integer_part, masks, primes_to
from codex2_windows import SCALE, upper


@cache
def prime_bins():
    # Count primes in blocks of 64 fine log subintervals, then enclose their
    # reciprocal masses by left endpoints. Largest scratch segment < 115 MB.
    coarse = 8
    fine = 1024
    last = int(Y*coarse)
    finish = integer_part(ball(Y).exp())
    roots = primes_to(isqrt(finish))
    start = integer_part(ball(Z).exp())
    bins = {}
    for j in range(int(Z*coarse)+1,last+1):
        n = 0
        harmonic = square = arb(0)
        for half in range(2):
            first = (j-1)*128+64*half
            ends = [integer_part((arb(k)/fine).exp()) for k in range(first+1,first+65)]
            stop = ends[-1]
            mark = bytearray(b"\x01")*(stop-start)
            for p in roots:
                if p*p > stop:
                    break
                m = max(p*p, (start//p+1)*p)
                if m <= stop:
                    mark[m-start-1::p] = bytes(1+(stop-m)//p)
            left = start
            for right in ends:
                count = mark.count(1,left-start,right-start)
                n += count
                harmonic += arb(count)/left
                square += arb(count)/(left*(left+1))
                left = right
            start = stop
        bins[j] = n,harmonic,square
    return bins


@cache
def sieve_states(cap):
    den = masks()[-1][0]
    mass, tick = [], []
    for parity in (0,1):
        m, d = [], []
        for k in range(cap+1):
            coeff = head_sums(k,parity,False)
            m.append(sum(coeff.values()))
            d.append(sum(hu*n for (hu,_),n in coeff.items()))
            # Ordinary states only require the two aggregated moments.
            head_sums.cache_clear()
        mass.append(m)
        tick.append(d)
    gaps = [[arb(0) for _ in range(cap+1)] for _ in range(2)]
    vol = arb(1)
    for p in primes_to(integer_part(ball(Z).exp()))[1:]:
        j = cost(p)
        g = 1/arb(p-1)
        vol *= 1-g
        for k in range(cap,-1,-1):
            for side in (0,1):
                child = 1-side
                accepted = k >= (j if side else 3*j+1)
                if accepted:
                    gaps[side][k] = (gaps[side][k]+g*gaps[child][k-j])/(1-g)
                    if p > 47:
                        tick[side][k] += tick[child][k-j]+j*mass[child][k-j]
                        mass[side][k] += mass[child][k-j]
                elif not side:
                    gaps[side][k] = (gaps[side][k]+g)/(1-g)
    return gaps,mass,tick,vol,den


def ordinary(a=A,b=B):
    cap = int(8*F(54,100)*A)
    gaps,mass,tick,v,den = sieve_states(cap)
    assert 55 <= a <= b <= 61 and cap <= 8*F(3,5)*a
    unit = 6*(-ball(a)/2).exp()/v
    # Primitive zero sum <= .26 log M + .5. All remaining progression
    # errors are <= 2000 in unnormalized units on this particular cell.
    fixed = ball(F(1,2))+2000*(-ball(a)/2).exp()
    rate = ball(F(26,100))/8
    def err(side,k,occupied):
        return unit*((fixed+rate*occupied)*mass[side][k]+rate*tick[side][k])/den
    loss = min(upper(gaps[1][k]+err(1,k,0))
               for k in range(int(8*Z),cap+1))
    prime_rows = prime_bins()
    half, squares = arb(0), arb(0)
    for j,(n,h,sq) in prime_rows.items():
        for power,local in ((1,h),(2,sq)):
            if power == 2 and j > 96:
                continue
            t = power*j
            sub = min(upper(local*(1+gaps[0][k]) + n*err(0,k,t))
                      for k in range(cap-t+1))
            if power == 1:
                half += arb(sub)/(2*SCALE)
            else:
                squares += arb(sub)/SCALE
    # Round-1 coprime-to-six square lemma; integer tail beyond exp(12).
    end = ball(b)/(3*v*integer_part(arb(12).exp())) + 9*ball(a)*(-ball(a)/2).exp()/(2*v)
    budget = 1-arb(loss)/SCALE-half-squares-end
    print("lower loss, half-upper, finite squares, tail upper numerators")
    print(loss, upper(half), upper(squares), upper(end))
    print("prime count on (exp(Z),exp(Y)]:",sum(row[0] for row in prime_rows.values()))
    return -upper(-budget)


if __name__ == "__main__":
    print("ordinary lower numerator at scale 10^62:",ordinary())
