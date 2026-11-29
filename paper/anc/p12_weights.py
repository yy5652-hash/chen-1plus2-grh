"""P8 Buchstab children with a certified lower-mass stop on actual moduli."""
from fractions import Fraction
from functools import cache
from math import prod

from flint import arb, fmpq

from p8_weights import finite_weights, subsets

R = arb
SCALE = 1 << 38
GRID = 8000
DEPTH = GRID // 2
GROWTH = 1024
HEAD = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43)
SPEED = R(".9982")
RAW_HEAD = HEAD[:5]


def ceil_upper(x):
    return int(x.upper().ceil().unique_fmpz())


def ball(x):
    return R(fmpq(x.numerator, x.denominator)) if isinstance(x, Fraction) else R(x)


def ticks(x):
    return ceil_upper(x*SCALE)


def harmonic_error(t):
    return 3*t*(-t/2).exp()/(8*R.pi())


def fee_vectors(lo, hi, price, degree):
    """Every entry bounds log(m)/L <= i/GRID. The price is per character."""
    length = DEPTH + 1
    v = (-lo/2).exp()
    inc = (R(lo)/GRID).exp()
    factors = []
    for _ in range(length):
        factors.append(v)
        v *= inc
    # Price is a nonnegative polynomial of degree <= degree in log(m).
    # If (1/2-i/GRID)*lo >= degree, the whole price times its exponential
    # decreases for all L >= lo. The other ticks use the full global hi.
    modulus_logs = []
    for i in range(length):
        exponent = R(i)/GRID
        endpoint = lo if (R(1)/2-exponent)*lo >= degree else hi
        modulus_logs.append(exponent*endpoint)
    def at_head(h, head_log):
        return [ticks(f*(1 << h)*price(m+head_log))
                for m, f in zip(modulus_logs, factors)]
    return at_head


def step(upper, lower, shift, denominator, implicit):
    """For one prime read old children, for a continuous slab read new ones."""
    n = len(upper)
    assert 0 < shift < n and denominator >= 1
    order = range(n-1, -1, -1) if implicit else range(n)
    for i in order:
        u, l = upper[i], lower[i]
        if i+shift < n:
            child_l = lower[i+shift]
            child_u = upper[i+shift]
            lower[i] = min(SCALE, l+(l+child_u+denominator-1)//denominator)
        else:
            # Beyond sqrt(N) the zero polynomial is the available lower
            # witness. Without an upper witness the parent lower also clips.
            child_l = SCALE
            lower[i] = SCALE
        upper[i] = u+(u+child_l+denominator-1)//denominator


@cache
def cap_options():
    """Exact P8 model-clipped polynomials at all head caps and all N-deletions."""
    caps = sorted(prod(s) for s in subsets(RAW_HEAD))
    maxima = {(cap, side): [Fraction(0), Fraction(0)] for cap in caps for side in (0,1)}
    for primes in subsets(RAW_HEAD):
        build = finite_weights(primes)
        divisors = [(prod(s), prod(p-1 for p in s), prod(p-2 for p in s))
                    for s in subsets(primes)]
        phi = {u: v for u,v,_ in divisors}
        vol = prod((Fraction(p-2,p-1) for p in primes), start=Fraction(1))
        for cap in caps:
            for side, (mass, weights) in enumerate(build(cap)):
                assert all(abs(c)==1 and e<=cap for e,c in weights.items())
                assert mass == sum(Fraction(c,phi[e]) for e,c in weights.items())
                for pattern, _, _ in divisors:
                    value = sum(c for e,c in weights.items() if pattern%e == 0)
                    actual = int(pattern == 1)
                    assert (value >= actual) if side == 0 else (value <= actual)
                gap = (mass/vol-1) if side == 0 else (1-mass/vol)
                folded = sum(n*abs(sum(Fraction(c,phi[e]) for e,c in weights.items() if e%u==0))
                             for u,_,n in divisors)/vol
                assert gap >= 0
                for target,value in enumerate((gap,folded)):
                    maxima[cap,side][target] = max(maxima[cap,side][target],value)
    # Ceil the spectral multiplier to an integer. Discard dominated options.
    result = []
    for side in (0,1):
        pairs = {(ticks(ball(gap)), -(-mass.numerator//mass.denominator))
                 for (cap,k),(gap,mass) in maxima.items() if k == side}
        result.append(sorted((g,c) for g,c in pairs if not any(
            (gg,cc)!=(g,c) and gg<=g and cc<=c for gg,cc in pairs)))
    return result


def capped_head(head_fees, log_divisor):
    head_log = R(prod(RAW_HEAD)).log()
    # General head polynomials use the maximum log conductor. For an exact
    # head, the ordinary affine fee can use its mean instead.
    base = head_fees(0, head_log)
    exact = head_fees(len(RAW_HEAD), head_log/log_divisor)
    sides = []
    for options in cap_options():
        best = exact.copy()
        for gap, count in options:
            best = [min(old, gap+count*fee) for old,fee in zip(best,base)]
        sides.append(best)
    return sides[0], [min(v,SCALE) for v in sides[1]], head_log


def exact_and_recursive_head(lo, hi, price, degree):
    head_fees = fee_vectors(lo, hi, price, degree)
    log_divisor = 2 if degree == 1 else 1
    upper, lower, head_log = capped_head(head_fees, log_divisor)
    for h, p in enumerate(HEAD[len(RAW_HEAD):], 1+len(RAW_HEAD)):
        shift = ceil_upper(R(p).log()*GRID/lo)
        step(upper, lower, shift, p-2, False)
        head_log += R(p).log()
        exact = head_fees(h, head_log/log_divisor)
        upper = list(map(min, upper, exact))
        lower = list(map(min, lower, exact))
    return upper, lower


def table(lo, hi, cutoff, price, degree, inject_every=24):
    """One domain: a head profile enters at X_head/L, then all L share the same envelope."""
    lo, hi, cutoff = ball(lo), ball(hi), ball(cutoff)
    volume = prod(Fraction(p-2, p-1) for p in HEAD)
    coordinate = R(".74130")/ball(volume)
    x = (coordinate/hi).lower()
    last_start = (coordinate/lo).upper()
    upper = [0]*(DEPTH+1)
    lower = upper.copy()
    end = (cutoff/(1-harmonic_error(cutoff*lo))).upper()
    ratio = 1+R(1)/GROWTH
    slabs = 0
    while x < end:
        if slabs % inject_every == 0 and x <= last_start:
            # Lower-rounding each substep makes this product an upper bound on
            # all head-entry coordinates until the next refresh.
            injection_end = (x*ratio**inject_every).upper()
            local_lo = lo.max((coordinate/injection_end).lower())
            if not local_lo > hi:
                # Nested half-lines, all ending at the same global hi.
                hu, hl = exact_and_recursive_head(local_lo, hi, price, degree)
                upper = list(map(max, upper, hu))
                lower = list(map(max, lower, hl))
        right = (x*ratio).lower()  # dyadic lower endpoint, ratio <= 1+1/GROWTH
        assert right > x
        shift = ceil_upper(right*GRID/SPEED)
        step(upper, lower, shift, GROWTH, True)
        slabs += 1
        x = right
    for curve in (upper, lower):
        assert all(l <= r for l,r in zip(curve, curve[1:]))
    return upper, lower, slabs
