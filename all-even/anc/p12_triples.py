"""Uniform bounds for the positive triple mass and its nonprincipal characters."""
from flint import arb

from p12_weights import harmonic_error

R = arb
RAMP = R(".2")
MASS = R("1.086")


def check_mass(lo, a, b):
    # Enlarge the rising ramps and drop the upper cuts.
    low, high = a-RAMP/lo, b-RAMP/lo
    end = 1-2*high
    assert 0 < low < high < end and ((1-low-high)/high).log() < 1
    def kernel(t):
        return 2*((t-high)/high).log()/t
    # K(1-u) decreases. Integrate 1/u exactly on each subinterval.
    pieces = 8192
    surface = R(0)
    for j in range(pieces):
        left = low+(end-low)*j/pieces
        right = low+(end-low)*(j+1)/pieces
        surface += kernel(1-left)*(right/left).log()
    eq, er = harmonic_error(low*lo), harmonic_error(high*lo)
    mq, mr = (1/low).log()+2*eq, (1/high).log()+2*er
    error = 6*lo*R(4)/27*4*er*mq*mr + 2*eq*kernel(1-low)
    assert surface+error < MASS
    return surface, error


def check_spectrum(lo, hi, a, b):
    for l, h, ceiling in ((a,1-2*b,R(".98")), (b,1-a-b,R(".37"))):
        A = l*lo-RAMP
        ratio = (h*lo+1)/A
        assert A/2 > 8 and ratio > 1
        area = ratio.log()
        variation = 2*(1/RAMP+1)/A+5/A**2
        coeff = (area+variation)/2
        powers = (area+2*harmonic_error(A/2))/2+2/(3*(1-1/R(2).sqrt()))
        trivial = area*(-A/2).exp()/(1-(-2*A).exp())
        assert coeff < ceiling and 12*coeff+powers+trivial < 19*ceiling
    # Coefficientwise integration of the cubed envelope in log(f).
    c = 19+R(5).log()
    factor = R(".98")*R(".37")**2/R.pi()
    w = R(19)/15
    coeffs = (w*c**3+3*c**2+6*c+6, 3*w*c*c+6*c+6, 3*w*c+3, w)
    assert all(factor*x < R(".055")*y for x,y in zip(coeffs,(22**3,3*22**2,3*22,1)))
    assert 6*hi*R(".055")/MASS < 143


def spectral_price(log_conductor):
    return 143*(log_conductor+22)**3
