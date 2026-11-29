"""Independent checks of the displayed GRH constants and the paper's distinct Section 2 bridge."""

from fractions import Fraction as Q
from itertools import combinations
from math import prod, factorial
from flint import fmpq_poly
from p4_inputs import A, ONE, ZERO, arb, ex
from p4_spectrum import zlog


def subsets(seq, limit):
    return [v for k in range(limit + 1) for v in combinations(seq, k)]


def section4_constants():
    for a, ceiling in [(".7", "7.321177325"), ("1", "1.325453322"), ("1.35", "0")]:
        s = A(a) + A(".5")
        d = s - 1
        den = sum(arb(n) ** (-s) for n in range(1, 65)) + arb(65) ** (-d) / d
        num = sum(arb(n).log() * arb(n) ** (-s) for n in range(1, 65)) + arb(64) ** (
            -d
        ) * (arb(64).log() / d + 1 / d**2)
        raw = 2 * num / den + 1 / (3 * s * s) - A("6.28").log()
        assert raw < A(ceiling)
        print("M=64 count offset at alpha", a, raw)
    assert -zlog(A("1.2")) < A("5.1") and 2 * arb.pi() > A("6.28")
    # Exact rational Chebyshev identity, pp.11-12 and Global pp.15-16.
    X = fmpq_poly([0, 1])
    t = 2 * X - 1
    ts = [fmpq_poly([1]), t]
    for i in range(2, 19):
        ts.append(2 * t * ts[-1] - ts[-2])
    p = (
        sum(c * T for c, T in zip([7709, 5359, -784, -1363, -431, 67, 107, 35], ts))
        / 10000
    )
    q = (64 * (1 - X) ** 2 + 9 * X**2) * (64 * (1 - X) ** 2 + 25 * X**2)
    rem = q * p * p / 256 - 1
    coeff = []
    for T in reversed(ts):
        c = rem[T.degree()] / T[T.degree()]
        coeff.append(c)
        rem -= c * T
    assert rem == 0 and Q(str(coeff[-1])) == Q(24660375623, 6553600000000)
    assert sum(Q(str(abs(c))) for c in coeff[:-1]) == Q(1881613801, 655360000000)
    expected = [Q(839581, 1050000), Q(27199673, 55125000), Q(8141266457, 11576250000)]
    integ = [
        sum(Q(str(c)) * Q(factorial(j), (k + 1) ** (j + 1)) for k, c in enumerate(p))
        for j in range(3)
    ]
    assert integ == expected and Q(str(p[0])) == Q(2503, 10000)
    from math import comb

    bounds = [
        sum(A(integ[j]) * comb(i, j) * arb(4).log() ** (i - j) for j in range(i + 1))
        for i in range(3)
    ]
    assert all(b < A(c) for b, c in zip(bounds, (".79961", "1.60191", "3.60801")))
    print("beta positive-half-line moment bounds", bounds)


def bridge_conductors():
    head = (3, 5, 7)
    tail = (11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53)
    co = {}
    for h in subsets(head, 3):
        for t in subsets(tail, 2):
            d = h + t
            coeff = Q((-1) ** len(d), prod(q - 1 for q in d))
            for f in subsets(d, len(d)):
                co[f] = co.get(f, Q(0)) + coeff
    assert len(co) == 632
    moments = [[ZERO for _ in range(3)] for _ in range(2)]
    for f, coeff in co.items():
        if not f:
            continue
        mass = A(abs(coeff) * prod(q - 2 for q in f))
        root = A(prod((Q(2 * q - 3, q * (q - 2)) for q in f), start=Q(1))).sqrt()
        logf = arb(prod(f)).log()
        for k in range(3):
            moments[0][k] += mass * logf**k
            moments[1][k] += mass * root * logf**k
    limits = [["166.575", "1433.487", "12916.281"], ["11.3860", "80.7824", "637.8431"]]
    assert all(m < A(v) for row, vs in zip(moments, limits) for m, v in zip(row, vs))
    print("bridge six moment bounds", moments)
    return moments, [[A(v) for v in row] for row in limits]


def harmonic(l, r):
    l, r = A(l), A(r)
    return (r / l).log() + 3 * (l * (-l / 2).exp() + r * (-r / 2).exp()) / 25


def global_bridge():
    mom, printed_mom = bridge_conductors()
    volume = prod(
        Q(p - 2, p - 1)
        for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53)
    )
    assert volume > Q(".1803254")
    q = arb(2)
    deriv = (
        q ** A("-1.75") * q.log() + q ** A("-.75") * (4 * q.log() / 3 + ONE * 16 / 9)
    ) / (1 + q ** A("-1.75") + 4 * arb(3) ** A("-.75") / 3)
    assert deriv < A(".964") and 2 * A(".964") + 1 / (3 * A("1.75") ** 2) - (
        2 * arb.pi()
    ).log() < A(".2")
    assert (A("1.6")).atan() > 1
    total = ZERO
    y = Q("15.1875")
    a = A(y)
    low = y - Q(".1")
    fees = [
        [Q(".00332"), Q("1.60"), Q(".80"), Q("1.58"), Q(".795"), Q(".94"), 60],
        [Q(".00504"), Q("1.21"), Q(".55"), Q("1.20"), Q(".540"), Q(".60"), 229],
    ]
    for i, (l, h) in enumerate([(Q("4.0625"), Q(9)), (Q(9), Q("12.625"))]):
        fee, C, D, raw_c, raw_d, qh, qb = fees[i]
        B = 43 - l - y + Q(".1")
        b = A(B)
        H = (b / a).log() + A(".1") / (2 * A(low)) + 1 / (2 * b)
        T = 2 / (a * H)
        I = H * T
        Js = ZERO
        for ci, di in [
            (1 / a, 2 / (A(".1") * A(low))),
            (1 / b, 2 * (b + 1) / b**2),
            (1 / a - 1 / b, 2 / a**2),
        ]:
            if di > ci * T:
                s = (di / (ci * T)).log()
                I += ci * (1 + s)
                Js += ci * (1 + s + s * s / 2)
            else:
                I += di / T
                Js += di / T
        J = I * (1 + (T + 2) / 4).log() + Js
        d = (2 * H + I) / 2
        c = A(".2") * d + (2 * H * A("1.5").log() + J) / 2
        c += (
            H * ex(-low / 2) / (1 - ex(-2 * low))
            + harmonic(low / 2, (B + 1) / 2) / 2
            + A(".22")
        )
        power = sum(
            (ex(-low / 2) + ex((Q(1, k) - Q(1, 2)) * low) / A(Q(k, 2) - 1)) / k
            for k in (3, 4, 5)
        )
        power += (ONE / 4) / (6 * (1 - ONE / arb(2).sqrt()))
        assert power < A(".22") and c < A(raw_c) and d < A(raw_d)
        Hq = harmonic(l, h)
        Bq = Hq * (ex(h) - ex(l)) / 2
        assert Hq.sqrt() < A(qh) and Bq.sqrt() < A(qb)
        # Verify the printed rounding path as well as the actual conductor moments.
        C, D = A(C), A(D)
        pol = [
            A(".255") * C * C + A("1.022") * C * D + A("1.15") * D * D,
            2 * D * (A(".255") * C + A(".511") * D),
            A(".255") * D * D,
        ]
        cost = A(qh) * sum(x * v for x, v in zip(pol, mom[0])) + A(qb) * sum(
            x * v for x, v in zip(pol, mom[1])
        )
        factor = 6 * A("42.83") * ex(-Q("42.83") / 2) / (4 * A(".18032"))
        printed_cost = factor * sum(
            A(root) * sum(x * v for x, v in zip(pol, row))
            for root, row in zip((qh, qb), printed_mom)
        )
        cost *= factor
        assert cost < A(fee) and printed_cost < A(fee)
        print("Global bridge piece", l, "raw c,d", c, d, "charge upper", cost)
        total += cost
    assert total < A(".00836")
    print("Global bridge charge total upper", total)


def high_endpoint():
    # Global pp.18,21-24: only the switched progression remainder on the half-line.
    a = A(".089")
    L = arb(4600)
    delta = A(".0001")
    ell = (1 + delta).log()
    logH = L / 2 - 6 * L.log()
    assert logH > 9 * arb(10).log() and a * L > arb(4 * 10**18).log()
    assert 2 * a * L > ell and 5 / L < a / 6
    primes = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59)
    prod0 = prod(1 - Q(1, (p - 1) ** 2) for p in primes)
    tail = sum(Q(1, 30 * (44 + r)) for r in (1, 7, 11, 13, 17, 19, 23, 29))
    assert 2 * A(prod0 * (1 - tail)) * (-arb.const_euler()).exp() > A(".74")
    assert A("2.2") / (4 * arb(2).log()) < 1
    assert A("1.1") / 2 * (2 + A("1.28") + 1 / (2 * arb(2).log())) < 6
    assert A("2.2") * 2 * arb(12).sqrt() < 16
    err = 36 * (1 + delta).sqrt() / (A(".74") * ell * L**3)
    err += 13 * (1 + delta) * L**5 * (-a * L / 6).exp() / (A(".74") * ell)
    assert err < A(".000007")
    print("Global (3.10) at L=4600", err)


if __name__ == "__main__":
    section4_constants()
    global_bridge()
    high_endpoint()
