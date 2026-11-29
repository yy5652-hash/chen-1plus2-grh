"""Primitive L-function window bounds and product-kernel moments under GRH."""

from fractions import Fraction as Q
from functools import cache
from math import factorial
from flint import arb_series
from p4_inputs import A, ONE, ZERO, arb, ex


def zlog(s):
    z = arb_series([s, 1], prec=2).zeta()
    return z[1] / z[0]


@cache
def euler_const(alpha):
    s = A(alpha) + A(Q(1, 2))
    # Maximize the real logarithmic derivative prime by prime, including p|f.
    return 2 * (-zlog(s) + 2 * zlog(2 * s)) + 1 / (3 * s * s) - (2 * arb.pi()).log()


@cache
def stairs():
    # Rational staircase, rounded upwards in fixed 1/128 frequency units.
    grid = [0, 12]
    while grid[-1] < 128 * 8192:
        grid.append(grid[-1] + max(8, (grid[-1] + 15) // 16))
    xs = [Q(i, 128) for i in grid]
    # Each column selects a valid affine count at a different target log mass.
    targets = (4, 10, 20, 40, 100, 300)
    tables = [[] for _ in targets]
    for t in xs[1:]:
        r = A(t)
        choices = []
        for alpha in map(
            Q,
            (".5625", ".625", ".75", ".9", "1.05", "1.25", "1.5", "1.8", "2.25", "2.5"),
        ):
            a = A(alpha)
            constant = euler_const(alpha)
            local = (a * a + r * r) / (2 * a)
            choices.append((local, local * constant))
            # Integrate the Poisson bound over [-r-e,r+e], exact endpoint arctangents.
            # Symmetry/triangle inequality pays at most mean log(1+|v|/4).
            for e in (
                a / 2,
                a,
                2 * a,
                3 * a,
                5 * a,
                (a * r).sqrt(),
                (2 * a * r).sqrt(),
            ):
                z = r + e
                count = z / ((e / a).atan() + ((2 * r + e) / a).atan())
                shift = (1 + 4 / z) * (1 + z / 4).log() - 1
                choices.append((count, count * (constant + shift)))
        for target, tab in zip(targets, tables):
            # Selection alone may use a midpoint. The retained expressions are ball bounds.
            tab.append(min(choices, key=lambda v: float(v[0] * target + v[1])))
    return xs, tables


@cache
def large_powers(l):
    s = ZERO
    for k in range(3, 25):
        x = ex(l / k).max(arb(2))
        rate = A(Q(k, 2))
        s += (x ** (-rate) + x ** (1 - rate) / (rate - 1)) / k
    r = ONE / arb(2).sqrt()
    return s + (r**25) * (1 + arb(4) / 23) / (25 * (1 - r))


@cache
def window(primes, a, b, wl, wr):
    l = a - wl
    h = b + wr
    assert 8 <= l < a <= b < h
    L, X, Y, U = map(A, (l, a, b, h))
    w, v = map(A, (wl, wr))
    mass = (Y / X).log() + U / v * (U / Y).log() - L / w * (X / L).log()
    c = [1 / X, 1 / X - 1 / Y, 1 / Y]
    d = [2 / (w * L), 2 / (X * X), 2 * U / (v * Y * Y)]
    # Variation of phi' is twice total positive jumps/rises; simplified expression.
    jump = (1 / L + 1 / X) / w + (1 / Y + 1 / U) / v
    var = (
        (L / w) * (1 / L**2 - 1 / X**2)
        + (1 / X**2 - 1 / Y**2)
        + (U / v) * (1 / Y**2 - 1 / U**2)
    )
    second = jump + var
    xs, tables = stairs()
    heights = [mass]
    for x in xs[1:-1]:
        t = A(x)
        piece = sum((u.min(y / t) for u, y in zip(c, d)), ZERO) / t
        heights.append(mass.min(piece).min(second / (t * t)))
    # Each difference is nonnegative for the true decreasing envelope.
    heights.append(ZERO)
    diffs = [v - w for v, w in zip(heights, heights[1:])]
    # Tail: width 2 around each local midpoint, alpha=1, count coefficient 1.
    # Decreasing integrands log(1+(u+1)/4)/u^2 and 1/u^2 start at X-2.
    T = A(xs[-1] - 2)
    tailA = second / T
    tailB = tailA * (euler_const(Q(1)) + (1 + (T + 1) / 4).log() + 1)
    trivial = mass * ex(-l / 2) / (1 - ex(-2 * l))
    squares = primes.harm(l / 2, h / 2) / 2
    powers = large_powers(l)
    per = ex(-l / 2) / L
    result = []
    for tab in tables:
        slope = tailA + sum((step * n for step, (n, _) in zip(diffs, tab)), ZERO)
        intercept = tailB + sum((step * b0 for step, (_, b0) in zip(diffs, tab)), ZERO)
        result.append((intercept + trivial + squares + powers, slope, per))
    return result


def choose(values):
    return min(values, key=lambda v: v.upper()).upper()


@cache
def envelopes(primes, b, a, u, wl, wr):
    # Once all costs have their signs, clip only the complete constant.
    out = []
    for c, s, p in window(primes, a, u, wl, wr):
        out.append(((c + A(b) * p).max(ZERO).upper(), (s + p).upper(), s.upper()))
    return out


@cache
def mellin(beta):
    if not beta:
        m = 2000
        t = arb(m).log()
        v = arb(5).log()
        fac = ex(Q(3, 2000)) / arb.pi()
        return tuple(
            fac * y
            for y in (
                A(Q(5, 3)) + t,
                2 * v / 3 + t * t / 2 + 4 * (1 - ONE / m) + t + 1 + 2 * ONE / m,
                2 * v * v / 3
                + t**3 / 3
                + 16
                + t * t
                + 2 * t
                + 2
                + (4 * t + 2) / m
                + 16 * ONE / (3 * m * m),
            )
        )
    # Independent quadrature by Darboux sums on v=4/(4+tau): integrate (-log v)^j
    # exactly in each panel and minorize each positive quadratic denominator.
    out = [ZERO, ZERO, ZERO]
    size = 2048
    log4 = arb(4).log()

    def integral(x, j):
        if x == 0:
            return ZERO
        t = log4 - x.log()
        return x * sum((factorial(j) * t**k / factorial(k) for k in range(j + 1)), ZERO)

    prev = [ZERO] * 3
    for i in range(size):
        l = arb(i) / size
        r = arb(i + 1) / size
        q = []
        for n in (9, 25):
            z = (arb(64) / (64 + n)).max(l).min(r)
            q.append(64 * (1 - z) ** 2 + n * z * z)
        bound = 16 / (q[0] * q[1]).sqrt()
        for j in range(3):
            now = integral(r, j)
            out[j] += bound * (now - prev[j])
            prev[j] = now
    return tuple(x / arb.pi() for x in out)


def kernel_factor(c):
    n = int(c.opt.get("prime-log-steps", [0])[0])
    b = A(c.b)
    if "beta-weight" in c.opt:
        assert n <= 4
        H = sum((ONE / j for j in range(1, n + 1)), ZERO)
        assert H < b
        discount = sum(
            (A(Q(15, j * (2 * j + 3) * (2 * j + 5))) for j in range(1, n + 1)), ZERO
        )
        return 1 - (1 - H / (2 * b)) * discount / b
    # Globally valid <=1 without relying on public log(2)'s directed rounding.
    return ONE


if __name__ == "__main__":
    from p4_inputs import PrimeData

    p = PrimeData()
    for alpha in map(Q, (".7", "1", "1.25", "1.35")):
        s = A(alpha) + A(".5")
        base = 2 * (-zlog(s)) + 1 / (3 * s * s) - A("6.28").log()
        print(
            "alpha",
            alpha,
            "Euler upper additive constant",
            euler_const(alpha),
            "unrefined exact-zeta",
            base,
        )
    print("quadratic paired moments", mellin(True))
    print(
        "sample envelopes",
        envelopes(p, Q(43), Q("15.1875"), Q(19), Q(".01"), Q(".8"))[:2],
    )
