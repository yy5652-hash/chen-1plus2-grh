"""Raw-modulus Buchstab weights, exact finite head, and Arb product bounds."""
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import isqrt, prod

from flint import arb, ctx

K = "0.99978"
CREDIT = "1.542"
UNIT = "0.74130"
EPSILON = "0.00000009"
HEAD = (3, 5, 7, 11)
LIMIT = 100_000_000


def subsets(items):
    for size in range(len(items) + 1):
        yield from combinations(items, size)


def finite_weights(primes):
    """Return (mass, polynomial) pairs. Cap is the largest integer modulus."""
    one = (Fraction(1), {1: 1})
    zero = (Fraction(0), {})

    def subtract(parent, child, p):
        mass, coeff = parent
        child_mass, child_coeff = child
        branch = {p * d: -v for d, v in child_coeff.items()}
        assert coeff.keys().isdisjoint(branch)
        return mass - child_mass / (p - 1), coeff | branch

    @cache
    def build(length, cap):
        if length == 0:
            return one, one
        p = primes[length - 1]
        upper, lower = build(length - 1, cap)
        if cap < p:
            return upper, zero
        upper_child, lower_child = build(length - 1, cap // p)
        candidate = subtract(lower, upper_child, p)
        return subtract(upper, lower_child, p), candidate if candidate[0] > 0 else zero

    return lambda cap: build(len(primes), cap)


def as_ball(r):
    return arb(r.numerator) / r.denominator


def check_head():
    k, credit = arb(K), arb(CREDIT)
    head_product = prod(Fraction(p-2, p-1) for p in HEAD)
    x = arb(UNIT) / as_ball(head_product)
    two_g = 2 * arb.const_euler().exp()
    rows = 0
    for primes in subsets(HEAD):
        build = finite_weights(primes)
        divisors = sorted(prod(s) for s in subsets(primes))
        v = prod((Fraction(p-2, p-1) for p in primes), start=Fraction(1))
        for j, cap in enumerate(divisors):
            upper, lower = build(cap)
            for mass, coeff in (upper, lower):
                assert max(coeff, default=0) <= cap and all(abs(n) == 1 for n in coeff.values())
                assert mass == sum(Fraction(c, prod(p-1 for p in primes if d % p == 0))
                                   for d, c in coeff.items())
            for n in divisors:
                actual = int(n == 1)
                assert sum(c for d, c in lower[1].items() if n % d == 0) <= actual
                assert sum(c for d, c in upper[1].items() if n % d == 0) >= actual
            if cap == divisors[-1]:
                assert upper[0] == lower[0] == v
                continue
            # Worst limit from below, including a possible crossing of 1, 2 or 3.
            s = (k * arb(divisors[j+1]).log() + credit) / x
            assert s < 4
            if not s < 1:
                assert as_ball(upper[0] / v) < two_g / s
            if not s < 2:
                assert s > 2 and as_ball(lower[0] / v) > two_g * (s-1).log() / s
            rows += 1
    assert credit < x and rows == 65
    full = finite_weights((*HEAD, 13))(13)[1]
    omitted_three = finite_weights((5, 7, 11, 13))(13)[1]
    assert full == (0, {})
    assert omitted_three[1] == {1: 1, 5: -1, 7: -1, 11: -1, 13: -1}
    print("exact head: 16 subsets,", rows, "finite intervals; credit", credit.str(7))


def odd_primes(limit):
    """Segment odd numbers, so the enumeration up to 10^8 needs bounded memory."""
    small = [p for p in range(3, isqrt(limit)+1, 2)
             if all(p % j for j in range(3, isqrt(p)+1, 2))]
    for lo in range(3, limit, 2**20):
        hi = min(limit, lo+2**20)
        block = bytearray([1]) * ((hi-lo+1)//2)
        for p in small:
            if p*p >= hi:
                break
            start = max(p*p, ((lo+p-1)//p)*p)
            if start % 2 == 0:
                start += p
            i = (start-lo)//2
            if i < len(block):
                block[i::p] = bytes((len(block)-1-i)//p + 1)
        for i, hit in enumerate(block):
            if hit:
                yield lo+2*i


def check_large_primes():
    k, unit, eps = map(arb, (K, UNIT, EPSILON))
    limit = arb(LIMIT)
    tail = 1-1/(limit-2)
    relative = (1-eps)*tail*(1-3*limit.log()/(8*arb.pi()*limit.sqrt()))
    assert relative > k
    inverse = twin = arb(1)
    count = 0
    for p in odd_primes(LIMIT):
        if p > HEAD[-1]:
            assert unit*inverse > k*arb(p).log()
        inverse *= 1 + 1/arb(p-2)
        twin *= 1 - 1/arb(p-1)**2
        count += 1
    lower = 2*(-arb.const_euler()).exp()*twin*tail*(1-eps)
    assert lower > unit and count == 5_761_454
    print("odd primes below cutoff", count, "; product lower bound", lower.str(15))
    print("analytic tail ratio", relative.str(15))


if __name__ == "__main__":
    ctx.prec = 144
    check_head()
    check_large_primes()
