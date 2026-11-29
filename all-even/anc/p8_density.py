"""One table in the smoothness exponent, uniform for log(z) >= T."""
from fractions import Fraction
from math import prod

from flint import arb, ctx

GRID = 512
SMALL = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)


def check_prime_tail(T):
    # Lee--Nosal (4). The maximum of t^2 exp(-t/2) is at t=4.
    def err(t):
        return 3*t**2*(-t/2).exp()/(8*arb.pi())
    assert T > 30 and err(T) < arb("0.001") and err(arb(4)) < arb("0.26")
    suffix = arb(0)
    for p in (43, 41, 37, 31, 29, 23, 19, 17, 13, 11, 7, 5, 3, 2):
        suffix += arb(p).log()/p
        assert suffix+(arb(p)/44).log() < arb("0.108")
    assert arb("0.26")+arb("0.108")+arb("0.001") < arb("0.37")


def density_table(T, top=7, grid=GRID):
    check_prime_tail(T)
    residue = []
    for n in (0, 2, 4, 6, 10):
        v = prod((Fraction(p*p-1, p*p) for p in SMALL[:n]), start=Fraction(1, 2))
        residue.append((arb(v.numerator)/v.denominator, arb(2)**(n-1)))
    retreat = int((6*grid/T).upper().ceil().unique_fmpz())
    e6 = arb(-6).exp()
    density = [arb(1)]
    # sum d[k-i], 1 <= i <= grid. Use exact dyadic upper endpoints
    # in the running sum so subtraction cannot grow interval radii.
    window = arb(grid)
    for k in range(1, grid*top+1):
        s = arb(k)/grid
        inverse_x = (-s*T).exp()
        best = density[-1]
        for main, error in residue:
            best = best.min(main+error*inverse_x)
        oldest = density[max(0, k-grid)]
        integral = density[max(0, k-retreat)] + e6
        via_logs = (window/grid + (arb("0.37")*oldest+integral)/T)/s
        best = best.min(via_logs)
        upper = best.upper()
        density.append(upper if upper < density[-1] else density[-1])
        window += density[-1] - oldest
    return density


def density_at(table, s, grid=GRID):
    k = max(0, int((s*grid).lower().floor().unique_fmpz()))
    assert k < len(table)
    return table[k]


if __name__ == "__main__":
    ctx.prec = 160
    result = density_table(arb(60))
    for s in (2, 3, 4, 5, 6):
        print("log(z) >= 60, s =", s, "density upper", result[s*GRID].str(12))
