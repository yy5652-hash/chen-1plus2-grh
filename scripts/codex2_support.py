"""Exact signed small-prime coefficients, grouped by effective spacing modulus."""
from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb, isqrt

from flint import arb, ctx, fmpq

ctx.prec = 256


def ball(x):
    if isinstance(x, Fraction):
        return arb(fmpq(x.numerator, x.denominator))
    return arb(x)


def integer_part(x):
    return int(x.floor().unique_fmpz())


def primes_to(n):
    sieve = bytearray(b"\x01") * (n + 1)
    sieve[:2] = bytes(2)
    for p in range(2, isqrt(n) + 1):
        if sieve[p]:
            sieve[p*p::p] = bytes(1 + (n-p*p)//p)
    return [p for p in range(2, n+1) if sieve[p]]


def cost(p):
    return integer_part(8 * arb(p).log()) + 1


HEAD = [(p, cost(p)) for p in primes_to(47) if p > 2]
SIZE = 1 << len(HEAD)


@cache
def masks():
    # Each mask stores phi, primitive character count, the two required root
    # capacities, an upper tick for log(u), and a lower tick for log(D/C).
    rows = [(1, 1, 0, 0, 0, 0)]
    moduli, ratios = [1], [Fraction(1)]
    for prime, j in HEAD:
        for mask in range(len(rows)):
            phi, count, upper, lower, _, _ = rows[mask]
            u = moduli[mask] * prime
            ratio = ratios[mask] * Fraction(prime*(prime-2), 2*prime-3)
            rows.append((phi*(prime-1), count*(prime-2),
                         max(3*j+1, j+lower), j+upper,
                         cost(u), integer_part(8 * ball(ratio).log())))
            moduli.append(u)
            ratios.append(ratio)
    return rows


@cache
def head_sums(left, parity, empty):
    rows = masks()
    den = rows[-1][0]
    coeff = [(-1)**m.bit_count() * (den//row[0]) if row[2+parity] <= left else 0
             for m, row in enumerate(rows)]
    # Subset zeta transform over supersets, with signed integer entries.
    for bit in range(len(HEAD)):
        jump = 1 << bit
        for block in range(0, SIZE, 2*jump):
            for i in range(block, block+jump):
                coeff[i] += coeff[i+jump]
    if empty:
        coeff[0] = 0
    bins = Counter()
    for value, (_, primitive, _, _, log_u, log_ratio) in zip(coeff, rows):
        if value:
            bins[log_u, log_ratio] += abs(value) * primitive
    return bins


def support(cap):
    last_bin = (cap-1)//3
    outer = Counter(cost(p) for p in primes_to(integer_part((arb(last_bin)/8).exp()))
                    if p > HEAD[-1][0])
    states = Counter({(0, 0): 1})
    for j, count in sorted(outer.items(), reverse=True):
        new = states.copy()
        for (spent, length), multiplicity in states.items():
            for take in range(1, count+1):
                before = spent + (take-1)*j
                checked = (length+take) % 2 == 1
                if cap-before < (3*j+1 if checked else j):
                    break
                new[before+j, length+take] += multiplicity * comb(count, take)
        states = new
    bins = Counter()
    for (spent, length), mult in states.items():
        for (hu, hr), value in head_sums(cap-spent, length%2, length == 0).items():
            # Upper half-log bin for log(vu); lower quarter-log bin for log(vD/C).
            high = 4*((spent+hu+3)//4)
            low = 2*((spent-length+hr)//2)
            bins[high, low] += mult * value
    return bins, masks()[-1][0]


if __name__ == "__main__":
    for k in (184, 174, 166):
        bands, denominator = support(k)
        assert bands and all(0 <= lo <= hi for hi, lo in bands)
        print(k, len(bands), Fraction(sum(bands.values()), denominator))
