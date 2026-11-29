"""Independent quadratures for the two delicate normalizations, at L=469."""
from flint import acb, arb

import p8_certificate as p


def upper_linear_sieve(r, beyond_three, analytic):
    factor = 2*p.G/r
    if not beyond_three:
        return factor
    x = r-2
    if analytic and not x.real > 0:
        return acb(arb.nan())
    primitive = x.log(analytic=analytic)*(1+x).log(analytic=analytic) + (-x).polylog(2)
    return factor*(1+primitive+p.pi**2/12)


def ordinary_check():
    # Integrate the original ordinary sieve functions across their delay knots.
    te = p.t2+(1-p.k)*p.a
    rmax = p.t1/p.a-1
    low = (2*p.G*arb(3).log()+p.integral(
        lambda r, flag: upper_linear_sieve(r, True, flag), 3, rmax))/p.t1
    cut = te-3*p.a
    medium = p.integral(lambda u, flag: upper_linear_sieve((te-u)/p.a, True, flag)/u,
                        p.a, cut)
    medium += p.integral(lambda u, flag: upper_linear_sieve((te-u)/p.a, False, flag)/u,
                         cut, p.b)
    half = (medium/(2*p.a)+2*p.eps*p.G/(te-p.b))/(1-p.eps)
    direct = (1-p.eps)*(low-half)
    assert abs(direct-p.fixed()[0]) < arb("1e-44")
    print("direct lower minus half-upper", direct.str(18))


def angular(t):
    def f(u, flag):
        return 2*((t-u-p.b)/p.b).log(analytic=flag)/(u*(t-u))
    end = p.c.min(t-2*p.b)
    assert end > p.b
    return p.integral(f, p.a, p.b)+arb(2)/3*p.integral(f, p.b, end)


def convolution_check():
    L = arb(469)
    D = 1+p.ell/L
    intervals = 2048
    h = arb(18)/intervals
    shrink = (-h).exp()
    lo = hi = arb(0)
    right = angular(D)
    weight = 1-shrink
    for i in range(intervals):
        left = angular(D-(i+1)*h/(2*L))
        lo += weight*left
        hi += weight*right
        right = left
        weight *= shrink
    hi += arb(-18).exp()*right
    assert lo < hi
    # Mertens is absent in this test of the continuous triple convolution.
    allowed = 2*p.switch_integral()+p.fixed()[4]/L
    assert hi < allowed and allowed-lo < arb("0.0003")
    print("scaled continuous triple mass between", lo.str(13), "and", hi.str(13))
    print("analytic upper comparison", allowed.str(13))


if __name__ == "__main__":
    ordinary_check()
    convolution_check()
