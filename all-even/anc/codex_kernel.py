"""Constants of the three-resolvent zero bound, Lemma 2.8(c) (python-flint 0.9.0)."""

from flint import arb, arb_series, ctx


def zeta_log_derivative(s):
    series = arb_series([s, 1], prec=2).zeta()
    return series[1] / series[0]


def main():
    ctx.prec = 288
    half = arb(1) / 2
    poles = [(3 * half, half / 2), (arb(17).sqrt() * half, half),
             (5 * half, half / 2)]
    slope, intercept, pole = arb(0), arb(0), arb(0)
    for alpha, weight in poles:
        sigma = alpha + half
        euler = -zeta_log_derivative(sigma) + 2 * zeta_log_derivative(2 * sigma)
        gamma = (((sigma + 1) / 2).digamma() - arb.pi().log()) / 2
        slope += weight / (2 * alpha)
        intercept += weight * (gamma + euler) / alpha
        pole += weight / alpha * (1 / sigma + 1 / (sigma - 1))
    assert slope < arb(254602) / 10**6
    assert intercept < -arb(9378) / 10**5
    assert (pole - arb(7) / 12).contains(0)  # Equality is algebraic.
    for name, value in [('slope', slope), ('intercept', intercept), ('pole', pole)]:
        print(name, value.str(66))


if __name__ == '__main__':
    main()
