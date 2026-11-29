"""Uniform modulus support for averaged Rosser weights, with all odd primes included."""
from math import isqrt

from flint import arb, ctx

LIMIT = 10_000_000
K = "0.99939"
DEFECT = "0.507"
UNIT = "0.74130"
V = "0.000000001"


def certify_support():
    ctx.prec = 144
    prime = bytearray(b"\x01") * LIMIT
    for p in range(2, isqrt(LIMIT - 1) + 1):
        if prime[p]:
            start = p * p
            prime[start::p] = bytes(1 + (LIMIT - 1 - start) // p)
    k, defect, unit, v = map(arb, (K, DEFECT, UNIT, V))
    limit = arb(LIMIT)
    tail = 1 - 1 / (limit - 2)
    mertens_error = 3 * limit.log() / (8 * arb.pi() * limit.sqrt())
    infinite_prime_ratio = (1 - v) * (1 - mertens_error) * tail
    assert infinite_prime_ratio > k

    local = twin = arb(1)
    deficit = arb(0)
    exceptions = []
    for p in range(3, LIMIT, 2):
        if prime[p]:
            gap = k * arb(p).log() - unit / local
            if not gap < 0:
                assert gap > 0
                exceptions.append(p)
                deficit += gap
            inverse = 1 / arb(p - 1)
            local *= 1 - inverse
            twin *= 1 - inverse**2
    normalized_lower = 2 * (-arb.const_euler()).exp() * twin * tail * (1 - v)
    assert normalized_lower > unit
    assert deficit < defect
    print("C times (1-v), lower comparison", normalized_lower.str(19))
    print("large-prime coefficient, lower comparison", infinite_prime_ratio.str(19))
    print("positive deficits", exceptions, "sum", deficit.str(19))


if __name__ == "__main__":
    certify_support()
