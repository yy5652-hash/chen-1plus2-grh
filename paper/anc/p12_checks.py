"""Finite prime coordinate, contour constants and a split-prime consistency check."""
from fractions import Fraction
from math import prod

from flint import arb

from p8_weights import odd_primes
from p12_weights import HEAD, SCALE, SPEED, harmonic_error, step

R = arb


def coordinate():
    unit = R(".74130")
    limit = 10**6
    inverse, twin = R(1), R(1)
    seen = 0
    for p in odd_primes(limit):
        if p > HEAD[-1]:
            assert unit*inverse > SPEED*R(p).log()
        inverse *= 1+1/R(p-2)
        twin *= 1-1/R(p-1)**2
        seen += 1
    assert seen == 78497
    upper = 2*(-R.const_euler()).exp()*twin
    tail = 1-1/R(limit-2)
    assert upper*tail > unit
    ratio = unit/upper*tail/(1+harmonic_error(R(limit).log()))
    assert ratio > SPEED
    return upper*tail, ratio


def contours(lo):
    alpha = R("1.93")
    sigma = R(1)/2+alpha
    pi = R.pi()
    assert alpha**2 < R(15)/4 and 1/(2*alpha) < R(".26")
    euler = 1/(sigma-1)**2+1/(R(1).exp()*sigma)
    nonprincipal = ((((sigma+1)/2).log()-pi.log())/2+euler)/alpha
    principal = (((sigma/2).log()-pi.log())/2+1/sigma+1/(sigma-1))/alpha
    assert nonprincipal < R(".5") and principal < R(".5")
    assert R(prod(HEAD)).log() < lo/4
    assert ((R("1.75")/R(2).log()+len(HEAD)/lo)/4) < 2
    assert (2*lo**2+1)*(-lo/2).exp()+2*(lo+40)*(-lo).exp() < R(".01")
    # At 3/2+i*t the resolvent centered at t has width 1.
    assert R(4)+1/(R("1.5")*R(1).exp())+1/(24*R(".75")**2) < 6


def split_prime():
    # Three small coordinate slabs dominate a single exact jump of the same
    # total size, even where the lower witness clips. All comparisons rational.
    u = [i*i*SCALE//19 for i in range(12)]
    l = [min(SCALE,(i+1)*SCALE//17) for i in range(12)]
    up, down = u.copy(), l.copy()
    for _ in range(3):
        step(up, down, 2, 20, True)
    ratio = Fraction(21,20)**3
    for i in range(10):
        assert up[i] >= ratio*u[i]+(ratio-1)*l[i+2]
        assert down[i] >= min(SCALE, ratio*l[i]+(ratio-1)*u[i+2])
    # A raw prime uses the old child in both signs.
    up, down = u.copy(), l.copy()
    step(up, down, 2, 11, False)
    for i in range(10):
        assert up[i] == u[i]+(u[i]+l[i+2]+10)//11
        assert down[i] == min(SCALE,l[i]+(l[i]+u[i+2]+10)//11)


def complete_units():
    """Check missing-coordinate Fourier averaging on exact finite CRT atoms."""
    from itertools import combinations
    primes = (3, 5, 7)
    for n in (3*3*5, 3*5*7, 5*11*13, 11*13*19):
        for size in range(len(primes)+1):
            for selected in combinations(primes, size):
                local = [Fraction(1,p-1) if n%p == 0 else int((n-2)%p == 0)
                         for p in selected]
                # K_p is the sum of the p-2 nonprincipal local characters.
                kernel = {p: 0 if n%p == 0 else (p-1)*int((n-2)%p == 0)-1
                          for p in selected}
                expansion = sum(prod(kernel[p] for p in v) for j in range(size+1)
                                for v in combinations(selected,j))
                assert Fraction(expansion,prod(p-1 for p in selected)) == prod(local)
                retained = prod(1-x for x in local)
                actual = int(all((n-2)%p for p in selected))
                discount = prod(Fraction(p-2,p-1) for p in selected if n%p == 0)
                assert retained == actual*discount
