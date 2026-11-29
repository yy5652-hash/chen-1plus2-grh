"""One-sided Buchstab bounds with a choice of lower truncation at every node."""
from fractions import Fraction as F
from functools import cache

from flint import arb, ctx
import codex2_windows as window_bounds
from codex2_ordinary import prime_bins
from codex2_support import HEAD, ball, cost, head_sums, integer_part, masks, primes_to
from codex2_windows import SCALE, prime_mass

Z = F(11, 2)
Y = F(165, 8)
ctx.prec = 384
TICKS = 32
HEAD_LEVELS = range(0, 193, 4)


def upper(x):
    # Arb supplies an exact dyadic upper endpoint. Scale and ceil with integers.
    mantissa, exponent = map(int,x.upper().man_exp())
    numerator = mantissa*SCALE
    if exponent >= 0:
        return numerator << exponent
    return -((-numerator) >> -exponent)


# The audited spectral routine resolves its rounding helper in its own module.
window_bounds.upper = upper


@cache
def volumes(z=Z):
    v = arb(1)
    rows = []
    for p in primes_to(integer_part(ball(z).exp()))[1:]:
        v *= arb(p - 2) / (p - 1)
        rows.append((p, cost(p), v))
    return rows, v


@cache
def head_options(z):
    # Raw signed local sum and exact absolute primitive masses for each head rule.
    den = masks()[-1][0]
    rows, volume = volumes(z)
    head_volume = next(v for p, tick, v in rows if p == 47)
    options = [[], []]
    for side in (0, 1):
        for level in HEAD_LEVELS:
            if side == 1 and level < HEAD[-1][1]:
                continue
            signed = sum((-1)**i.bit_count() * (den // row[0])
                         for i, row in enumerate(masks()) if row[2 + side] <= level)
            gap = (1 - 2*side) * (arb(signed)/den - head_volume) / volume
            coeff = head_sums(level, side, False)
            mass = sum(coeff.values())
            moment = sum(u * n for (u, _), n in coeff.items())
            options[side].append((gap, arb(mass)/den, arb(moment)/den))
    return options


def add_prime(up, down, p, tick, before, here):
    new_up, new_down = [], []
    for k in range(len(up)):
        child = k + tick
        if child < len(up):
            up_loss = up[k] + (min(before, down[child]) + p-2)//(p-1)
            down_loss = min(here, down[k] + (up[child] + p-2)//(p-1))
        else:
            up_loss = up[k] + (before + p-2)//(p-1)
            down_loss = here
        new_up.append(up_loss)
        new_down.append(down_loss)
    return new_up, new_down


@cache
def deviations(a,z):
    rows, volume = volumes(z)
    outer_limit = int(TICKS*(a*F(3,5)+4))
    unit = 6 * (-ball(a)/2).exp() / volume
    chain = 5000 * (-ball(a)/2).exp()
    slope = ball(F(254602, 10**6))
    sides = [[], []]
    for side, options in enumerate(head_options(z)):
        for k in range(outer_limit + 1):
            log_m = arb(k)/TICKS
            nonpole = (slope*log_m-ball(F(9378, 10**5))).max(arb(0)) + chain
            fee = unit * log_m.exp()
            fixed = fee*nonpole + unit*ball(F(7, 12))
            best = min(upper(gap + fixed*mass + fee*slope*moment/8)
                       for gap, mass, moment in options)
            sides[side].append(best)
    up, down = sides
    # Append each p using only the previous sieve's two bounds. A zero
    # lower bound is available for every nonnegative underlying sequence.
    for index, (p, _, v_here) in enumerate(rows):
        if p <= 47:
            continue
        tick = integer_part(TICKS*arb(p).log())+1
        before = upper(rows[index-1][2] / volume)
        here = upper(v_here / volume)
        up, down = add_prime(up,down,p,tick,before,here)
    return up, down


@cache
def small_bin(j):
    lo = integer_part((arb(j-1)/8).exp())
    hi = integer_part((arb(j)/8).exp())
    primes = [p for p in primes_to(hi) if p > lo]
    return (sum((1/arb(p-1) for p in primes),arb(0)),
            sum((1/(arb(p)*(p-1)) for p in primes),arb(0)))


@cache
def medium_density(j):
    if j <= int(8*Z):
        return small_bin(j)[0]
    if j <= int(8*Y):
        return prime_bins()[j][1]
    l, r = F(j-1,8), F(j,8)
    return prime_mass(l,r)/(1-(-ball(l)).exp())


def ordinary(a, b, y=Y, z=Z):
    assert 42 <= a <= b <= 120 and 4 <= z <= 12 and z < y <= 75
    assert 8*y == int(8*y) and 8*z == int(8*z)
    up, down = deviations(a,z)
    volume = volumes(z)[1]
    half, squares = arb(0), arb(0)
    for j in range(int(8*z)+1, int(8*y)+1):
        half += medium_density(j) * (1 + arb(up[j*(TICKS//8)])/SCALE) / 2
    for j in range(int(8*z)+1, 97):
        square = small_bin(j)[1] if j <= 8*Z else prime_bins()[j][2]
        squares += square * (1 + arb(up[2*j*(TICKS//8)])/SCALE)
    tail = ball(b)/(3*volume*integer_part(arb(12).exp()))
    tail += 9*ball(a)*(-ball(a)/2).exp()/(2*volume)
    return SCALE - down[0] - upper(half) - upper(squares) - upper(tail)


if __name__ == "__main__":
    for a in (58, 60, 62, 64, 66):
        print(a, ordinary(F(a), F(a+1)), flush=True)
