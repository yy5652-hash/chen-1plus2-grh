"""Rational cell and fixed group levels. No external verifier code or data at runtime."""
from fractions import Fraction as F
from flint import arb
from codex2_support import ball, integer_part, primes_to, support
from codex2_windows import integrals, prime_envelope, spacing, upper, SCALE

A = F(949,16)
B = F(15185,256)
Z = F(11,2)
Y = F(165,8)
LEVELS = (F(388,1000), F(368,1000), F(350,1000))
CAPS = tuple(int(8*theta*A) for theta in LEVELS)


def total(a=A, b=B, z=Z, y=Y):
    volume = arb(1)
    for p in primes_to(integer_part(ball(z).exp()))[1:]:
        volume *= arb(p-2)/(p-1)
    end = b-2*y
    assert z < end < y
    mesh = F(1,48)
    breaks = [z]+[mesh*((z+f*(end-z))//mesh) for f in (F(54,100), F(8,10))]+[end]
    print("first-factor breaks:", *(str(x) for x in breaks))
    norm = 6*ball(a)*(-ball(a)/2).exp()/volume
    results = []
    for l, r, cap in zip(breaks, breaks[1:], CAPS):
        cutoff = F((cap-1)//3,8)
        short = (b-l)/2
        eta = min(F(4,5),(short-y)/2)
        narrow = F(1,40)
        assert z <= cutoff < y-narrow and y-narrow > 8
        bands, den = support(cap)
        qH,qB = spacing(l, r)
        rH,rB = spacing(y, short, eta)
        eH,eB = spacing(y-narrow, y)
        middle = prime_envelope(y, short, narrow, eta, b)
        charge = arb(0)
        for factor, lo, hi, left_width, right_width in (
                (F(1,4), y, short, F(1,100), eta),
                (F(1,2), short+eta, b-l-y, eta, F(4,5))):
            long = prime_envelope(lo, hi, left_width, right_width, b)
            family = arb(0)
            curves = {k:integrals(long, middle, arb(k)/8) for k,_ in bands}
            for (k, j), units in bands.items():
                inv = (-arb(j)/8).exp()
                q = (qH+qB*inv).sqrt()
                hard = (rH+rB*inv).sqrt()
                strip = (eH+eB*inv).sqrt()
                single, double = curves[k]
                bound = q*(hard*single).min(double+strip*single)
                family += units*bound
            charge += ball(factor)*family/den
        results.append(norm*charge)
        print("capacity", cap, "bands", len(bands), "charge <=", F(upper(results[-1]),SCALE))
    return sum(results)


if __name__ == "__main__":
    value = total()
    units = upper(value)
    print("remainder upper numerator at scale 10^62:", units)
