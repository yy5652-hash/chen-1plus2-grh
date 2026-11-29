"""Cross-check the two sieve masses in their original delay-equation variables."""
from flint import acb, arb, ctx

from p6_chen import a, b, t1, t2, g, v, constants


def direct_F(r, corrected, analytic):
    # For the r>3 branch, the primitive of log(w)/(1+w) is
    # log(w) log(1+w) + Li_2(-w), where w=r-2.
    if not corrected:
        return 2*g/r
    w = r-2
    if analytic and not w.real > 0:
        return acb(arb.nan())
    addition = w.log(analytic=analytic)*(1+w).log(analytic=analytic)
    addition += (-w).polylog(2) + arb.pi()**2/12
    return 2*g*(1+addition)/r


def main():
    ctx.prec = 176
    lower, upper, _, c_plus, _, _ = constants()
    # sf(s) starts at 0 at s=2, with derivative F(s-1).
    main0 = (2*g*arb(3).log() + acb.integral(
        lambda r, flag: direct_F(r, True, flag), 3, t1/a-1
    ).real)/t1
    split = t2-3*a
    main1 = acb.integral(lambda u, flag: direct_F((t2-u)/a, True, flag)/u,
                         a, split)
    main1 += acb.integral(lambda u, flag: direct_F((t2-u)/a, False, flag)/u,
                          split, b)
    main1 = (main1.real/(2*a) + 2*v*g/(t2-b))/(1-v)

    def switch_integrand(u, analytic):
        return ((1-b-u)/b).log(analytic=analytic)/(u*(1-u))
    c = (acb.integral(switch_integrand, a, b)
         + arb(2)/3*acb.integral(switch_integrand, b, 1-2*b)).real
    assert lower.contains(main0) and upper.contains(main1)
    assert 0 < c_plus-c < arb("1e-15")
    print("direct lower mass", main0.str(20))
    print("direct half-upper mass", main1.str(20))
    print("switch series overcharge", (c_plus-c).str(16))


if __name__ == "__main__":
    main()
