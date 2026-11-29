"""Directed scalar certificate for the range log N >= 468.438103 (paper, Section 5)."""
from functools import cache
from sys import argv

from flint import acb, arb, ctx

from p8_density import density_at, density_table
from p8_weights import CREDIT, EPSILON, K, UNIT

ctx.prec = 176
R = arb
k, credit, eps, unit = map(R, (K, CREDIT, EPSILON, UNIT))
a, b, t1, t2, t3, ell = map(R, ("0.092096", "0.307217", "0.481080",
                                 "0.479382", "0.460291", "0.001582"))
c = 1-2*b
base = R(467)
change = R(640)
eta = R(1)/4
G = R.const_euler().exp()
pi = R.pi()


def q_grh(T):
    """Positive terms of Bordignon--Starichkova Lemma 3."""
    powers = ("0.165", "12.683", "254.980", "2607.854", "11605.056")
    main = sum(R(v)/T**i for i, v in enumerate(powers))
    return main + (-T/4).exp()*(R("1.314")*T + R("0.092")*T.log()
                + R("60.883") + (R("8.250")*T.log()+R("939.260"))/T)


def integral(callback, l, h):
    value = acb.integral(callback, l, h)
    assert value.imag.contains(0) and value.real.is_finite()
    return value.real


def delay_correction(s, extra):
    end = s-4
    def integrand(x, analytic):
        logs = ((s-1)/(3+x)).log(analytic=analytic)
        if extra:
            logs += (1+end-x).log(analytic=analytic)
        return (1+x).log(analytic=analytic)*logs/(2+x)
    return integral(integrand, 0, end)


def switch_integral():
    def integrand(u, analytic):
        return ((1-b-u)/b).log(analytic=analytic)/(u*(1-u))
    return integral(integrand, a, b) + R(2)/3*integral(integrand, b, c)


def boundary_slope(D):
    def integrand(u, analytic):
        x = D-u
        derivative = 1/(x*(x-b))-((x-b)/b).log(analytic=analytic)/x**2
        return 2*derivative/u
    return integral(integrand, a, b) + R(2)/3*integral(integrand, b, c)


@cache
def fixed(plain=False):
    T, Y = a*base, b*base
    assert 0 < a < b < c and c < 1-b and 1-a-b < 3*b
    assert a+3*b >= 1
    assert 4 < t1/a < 6 and 4 < t2/a < 6
    assert 1 < (t2-b)/a < 3 and 1 < t3/b < 3
    assert base > 100 and Y > T > R(10**8).log() and 0 < ell < 1
    for t in (t1, t2, t3):
        assert (R(1)/2-t/k)*base > 5
        assert (t*base-credit)/k > R(10**9).log()
    assert Y/6 > 5 and T > 5 and (1-b)*base > 5
    z = T.exp()
    e = 3*T*(-T/2).exp()/(8*pi)
    assert (1-e)*(1-base/(R(2).log()*(z-1))) > 1-eps
    assert (1+e)/(1-1/(z-2)) < 1+eps
    assert e < eps and 1/z < eps
    assert q_grh(Y) < R("0.64")
    # Lee, Cor. 4.4 and Table 5, row log(x0)=100.
    assert Y > 100 and (1-a-b)*change/4 < 100
    assert 1/(8*pi)+1/(2*pi)+(R("1.443")+R("2.671"))/100+R(1)/100**2 < R("0.25")
    alpha = R(3).sqrt()/2
    s = R(1)/2+alpha
    euler_series = (1/(s-1)**2+1/(R(1).exp()*s))*(s-1)
    assert (euler_series + 1/s + 1/(s-1))/alpha < 8
    assert ((s+1)/2).log() < pi.log()
    nu = 1/(3*b)+base**2*(-Y/2).exp()/(4*pi)+2*base*(-Y).exp()
    assert 1/(b-ell/base) < 4 and 1/(b*(b-ell/base)) < 12
    D = 1+ell/base
    assert D-a-b < 1 and ((D-a-b)/b).log() < 1
    r_short = 1/(b-ell/base)+base**2*(-Y/2).exp()/(4*pi*ell)+2*base*(-Y).exp()/ell
    weighted_q = (b/a).log()+R(2)/3*(c/b).log()+2*eps
    sigma = R(3)/4*weighted_q*r_short
    assert eta*(Y/6).exp() > 2
    assert 2+R("1.28")*(Y/2).exp()*base < 2*(Y/2).exp()*base
    assert (-2*Y/3).exp()/(eta*R(2).log()) < R("0.001")
    conductor_product = (R(1)/47).exp()
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        conductor_product *= 1 + 1/R(p*(p-1))
    assert conductor_product < R("1.32")

    # t2-k*u >= (t2+(1-k)*a)-u on the entire medium-prime interval.
    effective_t2 = t2+(1-k)*a
    s1, s2 = t1/a, effective_t2/a
    assert 4 < s2 < 6 and 1 < (effective_t2-b)/a < 3
    first = 2*G/t1*((s1-1).log()+delay_correction(s1, False))
    half = (G/effective_t2*(((s2-1)*b/(effective_t2-b)).log()+delay_correction(s2, True))
            +2*eps*G/(effective_t2-b))/(1-eps)
    ordinary = (1-eps)*(first-half)
    assert ordinary > 0

    # The head credit reduces the available log modulus by credit/k.
    def exponent(t):
        return (t-credit/base)/k
    if plain:
        assert (exponent(t2)-b)*base > R(10**6).log()
        d1 = R("0.500001")
        d2 = d1*((b/a).log()+2*eps)
    else:
        densities = density_table(T)
        d1 = density_at(densities, exponent(t1)/a)
        d2 = R(0)
        pieces = 512
        for i in range(pieces):
            lo = a+(b-a)*i/pieces
            hi = a+(b-a)*(i+1)/pieces
            d2 += ((hi/lo).log()+2*eps)*density_at(densities, (exponent(t2)-hi)/a)
    mass = 2*switch_integral()
    error_y = 3*Y*(-Y/2).exp()/(8*pi)
    mr, mq = (1/b).log()+2*eps, (c/a).log()+2*eps
    mass += 4*base*(e*mr**2+2*error_y*mr*mq)
    if plain:
        surface = ell*(c/a).log()/b**2
    else:
        surface = ell*boundary_slope(R(1))-boundary_slope(D)/2+1/(4*a*b*b*base)
        assert surface < 0
    assert ordinary > G*(1+eps)*(2*ell).exp()*mass/(2*t3)
    return ordinary, mass, d1, d2, surface, sigma, nu


def budget(L, long_conductor=False, plain=False):
    assert L >= base
    ordinary, mass, d1, d2, surface, sigma, nu = fixed(plain)
    def h(t):
        return ((t/k-R(1)/2)*L-credit/k).exp()
    def ap_coefficient(t):
        return ((t/(k*R(3).sqrt())+8/L)*(1+(-L/4).exp())
                +(4*L+10)*(-L/2).exp())
    ap = 2*L**2/unit*(ap_coefficient(t1)*d1*h(t1)+ap_coefficient(t2)*d2*h(t2)/2)
    main = G/(2*t3)*(1+eps)*(2*ell).exp()*(mass+surface/L)
    blocks = 1+(1-a-2*b)*L/ell
    root = (sigma*nu*ell).sqrt()
    conductor = root/L*(R("2.64")*h(t3)
                +R("1.10")*L*(1+L/2)*(-b*L/2).exp())
    center = 4*L**2*(-a*L).exp()
    if L < change and not long_conductor:
        geometric = (-b*L/4).exp()/(1-(-ell/4).exp())
        short = R("0.55")*(sigma*ell*L*eta+root/eta)
    else:
        geometric = (-b*L/6).exp()/(1-(-ell/6).exp())
        short = R("0.55")*(R("2.001")*sigma*ell*L*eta**2+root/eta)
    switch_error = 2*L**2*(2*ell).exp()/(3*unit)*(blocks*(conductor+center)+short*geometric)
    elementary = 2*L**2/unit*(2*(-a*L).exp()+(-(1-b)*L).exp()+(-L).exp()
                              +L/R(2).log()*(-L/2).exp())
    return ordinary*(1-(-L/2).exp())-main-ap-switch_error-elementary, main, ap, switch_error, elementary


def main():
    if len(argv) == 2 and argv[1] in ("--plain", "--one-piece"):
        plain = argv[1] == "--plain"
        endpoint = 735 if plain else 475
        previous = budget(R(endpoint-1), long_conductor=True, plain=plain)[0]
        margin = budget(R(endpoint), long_conductor=True, plain=plain)[0]
        assert previous < 0 < margin
        print(argv[1], "previous integer", endpoint-1, "margin", previous.str(14))
        print(argv[1], "certified half-line", endpoint, "margin", margin.str(14))
        return
    if len(argv) != 1:
        raise SystemExit("usage: p8_certificate.py [--plain | --one-piece]")
    ordinary, mass, d1, d2, surface, sigma, nu = fixed()
    print("ordinary, triple mass, boundary, D1, D2",
          *(v.str(14) for v in (ordinary,mass,surface,d1,d2)))
    print("normalized column constants", sigma.str(12), nu.str(12))
    for L in (base, R(469), R(500), R("827.47"), R(4600)):
        print("L", L.str(9), "margin / main / ordinary error / switch error / elementary",
              *(v.str(12) for v in budget(L)))
    lo, hi = int(base.unique_fmpz())*10**6, int(change.unique_fmpz())*10**6-1
    assert budget(R(lo)/10**6)[0] < 0 < budget(R(hi)/10**6)[0]
    while hi-lo > 1:
        mid = (hi+lo)//2
        val = budget(R(mid)/10**6)[0]
        if val > 0:
            hi = mid
        else:
            assert val < 0
            lo = mid
    for n in (lo, hi):
        print("endpoint in millionths", n, "margin", budget(R(n)/10**6)[0].str(16))
    assert budget(change, long_conductor=True)[0] > 0
    print("second interval, L =", change.str(7), "margin", budget(change)[0].str(13))
    for plain in (False, True):
        left, right = int(base.unique_fmpz()), 830
        assert budget(R(left), True, plain)[0] < 0 < budget(R(right), True, plain)[0]
        while right-left > 1:
            mid = (right+left)//2
            value = budget(R(mid), True, plain)[0]
            if value > 0:
                right = mid
            else:
                assert value < 0
                left = mid
        print("one-piece first integer, plain =", plain, right,
              "margin", budget(R(right), True, plain)[0].str(13))


if __name__ == "__main__":
    main()
