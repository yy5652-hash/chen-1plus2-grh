"""Outward-rounded lower bound for the range 200 <= log N <= 468.438103 (paper, Section 6)."""
import os
from fractions import Fraction
from importlib.metadata import version
from sys import argv

from flint import arb, ctx

ctx.prec = 160
from p12_weights import GRID, SCALE, ball, ceil_upper, harmonic_error, table
from p12_checks import complete_units, contours, coordinate, split_prime
from p12_triples import MASS, RAMP, check_mass, check_spectrum, spectral_price

R = arb
a, b, d = R(".094"), R(1)/3, R(".17")
unit = R(".74130")


def ordinary_price(log_conductor):
    return 6*(R(".26")*log_conductor+R(".51"))


def medium_integral(upper, lo):
    left = a
    total = R(0)
    for i in range(ceil_upper(a*GRID), ceil_upper(b*GRID)+1):
        right = b.min(R(i)/GRID)
        if right > left:
            total += (right/left).log()*(1+R(int(upper[i]))/SCALE)
            left = right
    assert (left-b).contains(0)
    maximum = 1+R(int(upper[ceil_upper(b*GRID)]))/SCALE
    z = (a*lo).exp()
    return (total+2*harmonic_error(a*lo)*maximum)/(1-1/z)


def certify():
    left, right = Fraction(200), Fraction("468.438103")
    lo, hi = ball(left), ball(right)
    print("python-flint", version("python-flint"), "bits", ctx.prec,
          "process nice", os.getpriority(os.PRIO_PROCESS, 0), flush=True)
    contours(lo)
    split_prime()
    complete_units()
    twin_lower, ratio = coordinate()
    print("C* lower bound and coordinate ratio", twin_lower.str(13), ratio.str(13))
    assert (a*lo-RAMP)/2 > 8 and b*lo-RAMP > 5 and a*lo > 5
    assert (1-b)*lo > 5 and d*lo > 5
    assert 200 <= lo and lo <= hi and hi < 469 and b>d>a
    z = (a*lo).exp()
    assert a+3*b > 1
    ordinary_u, ordinary_l, ordinary_steps = table(lo, hi, a, ordinary_price, 1)
    half = medium_integral(ordinary_u, lo)/2
    difference = 1-R(int(ordinary_l[0]))/SCALE-half
    assert difference > 0
    relative = (1-harmonic_error(a*lo))*(1-lo/(R(2).log()*(z-1)))
    ordinary = relative*difference/a
    surface, discrepancy = check_mass(lo, a, b)
    check_spectrum(lo, hi, a, b)
    switch_u, _, switch_steps = table(lo, hi, d, spectral_price, 3)
    x = (d*lo).exp()
    volume = (1+harmonic_error(d*lo))/(1-1/(x-2))
    # Fraction retained after uniformly completing the nonunit residues.
    completion = (1-1/((a*lo-RAMP).exp()-1))**(-3)
    switch = MASS*(1+R(int(switch_u[0]))/SCALE)*volume*completion/(4*d)
    elementary = R(3)/2*lo**2/unit*(2/z+(-(1-b)*lo).exp()+(-lo).exp()
                    +lo/R(2).log()*(-lo/2).exp())
    margin = ordinary-switch-elementary
    assert margin > R(".01837997")
    print("scaled prime-coordinate steps (ordinary, switched)", ordinary_steps, switch_steps)
    print("ordinary root deficit, medium half-charge, switched root excess",
          int(ordinary_l[0]), half.str(13), int(switch_u[0]), "root scale", SCALE)
    print("triple angular upper and reciprocal discrepancy", surface.str(13), discrepancy.str(13))
    print("ordinary / switched / elementary / margin",
          *(v.str(16) for v in (ordinary, switch, elementary, margin)))
    print("CERTIFIED under Dirichlet GRH: [200, 468.438103]; closed L pieces = 1")


if __name__ == "__main__":
    if len(argv) != 1 or not __debug__:
        raise SystemExit("run with assertions enabled: python -B p12_certificate.py")
    certify()
