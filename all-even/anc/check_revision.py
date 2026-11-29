"""Directed checks for the derivations in Sections 2, 3 and 5 and Appendices A-C.

Every inequality is an assertion on Arb balls or exact integers. Lines marked
"consistency" test finite instances of statements proved in the paper.
"""
from fractions import Fraction
from math import prod
from operator import le

from flint import arb, ctx

import p8_certificate as p8
import p8_crosscheck as cross
import p8_weights
import p12_weights as w
from p12_certificate import ordinary_price
from p12_checks import coordinate
from p12_triples import MASS, RAMP, spectral_price

if not __debug__:
    raise SystemExit("run with assertions enabled")

R = arb
PI = R.pi
a, b, c, ell = p8.a, p8.b, p8.c, p8.ell


def lee_nosal(t):
    return 3*t*(-t/2).exp()/(8*PI())


def H(t):
    """The triple density; its support starts at a+2b."""
    end = c if not t < 1 else t-2*b
    def f(u, flag):
        x = t-u
        return 2*((x-b)/b).log(analytic=flag)/(u*x)
    if end < b:
        return p8.integral(f, a, end)
    return p8.integral(f, a, b)+R(2)/3*p8.integral(f, b, end)


def slope(t):
    """H'(t): the same limits, with no boundary term because g(2b)=0."""
    end = c if not t < 1 else t-2*b
    def f(u, flag):
        x = t-u
        return 2*(1/(x*(x-b))-((x-b)/b).log(analytic=flag)/x**2)/u
    if end < b:
        return p8.integral(f, a, end)
    return p8.integral(f, a, b)+R(2)/3*p8.integral(f, b, end)


def boundary_repair():
    D = 1+ell/467
    C = 1/(a*b**2)
    H1, S1, SD = H(R(1)), slope(R(1)), slope(D)
    t0 = a+2*b
    # H(t0) is an integral over a single point. The old global tangent is negative there.
    tangent = H1+(t0-1)*S1
    assert t0.overlaps(R("0.70653")) and t0 < 1 and (t0-2*b-a).contains(0)
    assert R("-0.0499487066339") < tangent < R("-0.0499487066338")
    print("H(t0) = 0 at t0 =", t0.str(8), "; old right side", tangent.str(15))

    # g is increasing and strictly concave on its whole argument range [2b, D-a].
    left, right, pieces = 2*b, D-a, 256
    assert ((right-b)/b).log() < 1
    for i in range(pieces):
        lo = left+(right-left)*i/pieces
        hi = left+(right-left)*(i+1)/pieces
        x = lo.union(hi)
        lam = ((x-b)/b).log()
        assert 1/(x*(x-b))-lam/x**2 > 0
        assert -1/(x*(x-b)**2)-2/(x**2*(x-b))+2*lam/x**3 < 0
    # Values at the moving edge x=2b, where the zero extension of g has its kink.
    assert ((2*b-b)/b).log().contains(0)
    edge = 1/(2*b*(2*b-b))
    assert edge.overlaps(1/(2*b**2)) and (2*edge/a).overlaps(C)
    # Order of the points where an integration limit or rho changes.
    assert t0 < 3*b and 3*b < 1 and 1 < D
    for t in (t0+R("1e-30"), 3*b-R("1e-30"), 3*b+R("1e-30"), 1-R("1e-30"), R(1)):
        assert 0 < slope(t)
    assert slope(t0+R("1e-30")) < R("1e-27")
    assert abs(slope(3*b+R("1e-30"))-slope(3*b-R("1e-30"))) < R("1e-27")
    assert abs(slope(R(1))-slope(1-R("1e-30"))) < R("1e-27")
    print("consistency: no jump of H' at a+2b, 3b and 1 to 1e-27")

    S = ell*S1-SD/2+C/(4*467)
    script = p8.fixed()[4]
    assert SD < S1 and S.overlaps(script) and abs(S-script) < R("1e-40")
    assert R("-2.6128383796344") < S < R("-2.6128383796343")
    assert S1.overlaps(p8.boundary_slope(R(1))) and SD.overlaps(p8.boundary_slope(D))
    assert (2*p8.switch_integral()).overlaps(H1)
    print("H(1), H'(1), H'(D*):", H1.str(16), S1.str(16), SD.str(16))
    print("C:", C.str(16), "; S:", S.str(16), "; difference from the script's S below 1e-40")

    for t in ("0.5", "0.70653", "0.75", "0.85", "0.95", "0.999", "1"):
        x = R(t)
        value = slope(x) if x > t0 else R(0)
        assert value > SD-C*(D-x)
    for L in (R(467), R("468.438103"), R(640)):
        top, intervals = 1+ell/L, 1024
        h = R(18)/intervals
        shrink = (-h).exp()
        hi, r, weight = R(0), cross.angular(top), 1-shrink
        for i in range(intervals):
            hi += weight*r
            r = cross.angular(top-(i+1)*h/(2*L))
            weight *= shrink
        hi += R(-18).exp()*r
        bound = H1+S/L
        assert hi < bound
        print("consistency: L =", L.str(9), "scaled triple mass <", hi.str(11),
              "< H(1)+S/L =", bound.str(11))


def input_ranges():
    # Schoenfeld's bound is false at 3; its range starts at 2657.
    error = abs(2-R(3).li())
    allowed = R(3).sqrt()*R(3).log()/(8*PI())
    assert error > allowed
    assert R("0.1635885") < error < R("0.1635887") and R("0.0757120") < allowed < R("0.0757122")
    print("x=3: error", error.str(8), "> bound", allowed.str(8))
    # Every Schoenfeld argument is at least y=N^b, L >= 467.
    for low in (b*467, a*467):
        assert low > R(2657).log()
    # Every Lee--Nosal argument: Section 5 cutoffs, both prime cutoffs, the final
    # coordinates, the widened windows, and the prime-square sums of Appendix C.
    from p12_certificate import a as a12, b as b12, d as d12
    arguments = [a*467, b*467, R(10**6).log(), R(10**8).log(), a12*200, d12*200,
                 a12*200-RAMP, b12*200-RAMP, (a12*200-RAMP)/2, (b12*200-RAMP)/2]
    for t in arguments:
        assert t > R("24.4").log()
    assert 44 > R("43.1") and a*467 > R("43.1").log()
    print("smallest logs of Schoenfeld and Lee-Nosal arguments:", (b*467).str(8),
          min(arguments, key=lambda t: float(t)).str(8))
    # Lee: r <= R0 <= e^100 <= x at the fixed x0=e^100, for all 467 <= L <= 640.
    assert b*467 > 100 and (1-a-b)*640/4+p8.eta.log() < 100
    coefficient = 1/(8*PI())+1/(2*PI())+(R("1.443")+R("2.671"))/100+R(1)/100**2
    sharp = (1/(8*PI())+1/(2*PI())+(R("1.44270")+R("2.67049"))/100+R("2.16984e-18")/100**2)
    assert sharp < coefficient < R("0.2401837") < R("0.25")
    print("Lee coefficient", coefficient.str(10), "< 0.25; log R0 at L=640:",
          ((1-a-b)*640/4+p8.eta.log()).str(8))
    # The class bound is used for moduli r with 3 <= r <= R0, R0^2 <= Y^(1/3) < y.
    assert (1-a-b)/3 < b and b*467 > R(4*10**18).log()
    assert (p8.t3*467-p8.credit)/p8.k > R(10**9).log()


def tail_factor():
    k, unit, eps = map(R, (p8_weights.K, p8_weights.UNIT, p8_weights.EPSILON))
    limit = R(p8_weights.LIMIT)
    factor = (1-lee_nosal(limit.log()))*(1-1/(limit-2))
    actual = (1-eps)*factor
    assert actual > R("0.99978001934") > k
    twin_lower, _ = coordinate()
    fixed_unit = unit/twin_lower*factor
    assert fixed_unit < R("0.999770") < k
    assert R(2) < limit.log()  # the Mertens error decreases beyond this point
    print("tail factor for X_p", actual.str(15), "> k; the u0 coordinate would give <",
          fixed_unit.upper().str(9, radius=False))


def contour_constants():
    e = R(1).exp()
    # L'/L at real part 3/2, one digamma shift, two Binet bounds at real part >= 3/4.
    euler = R(1)/2*(4+1/(R(3)/2*e))
    binet = 1/(2*R("0.75"))+1/(12*R("0.75")**2)
    line = PI().log()+euler+2+binet+PI()/2
    assert line < 8 and abs(R("0.75").log()) < R(4).log()
    # (2 pi)^(-1) int dv/(v^2+1/4) = 1 and the logarithmic part costs 2log5+2/pi.
    assert 20+2*R(5).log()+2/PI() < 25 < 40
    print("contour: constant on the line", line.str(6), "< 20; integrated constant",
          (20+2*R(5).log()+2/PI()).str(6), "< 25")
    for alpha2, p, q in ((R(3)/4, R(1)/4, R(9)/4), (R(15)/4, R(9)/4, R(25)/4)):
        assert (p*q).overlaps(alpha2**2) and p+q > 2*alpha2
    assert R("1.93")**2 < R(15)/4

    # The exact total variation of H' for each window, against J=12/A+5/A^2.
    from p12_certificate import a as a12, b as b12
    for lo, hi in ((a12, 1-2*b12), (b12, 1-a12-b12)):
        A, P, Q, B = lo*200-RAMP, lo*200, hi*200, hi*200+1
        s = 1/RAMP
        # H = s(1-A/v), 1/v, B/v-1 on the three pieces.
        jumps = (abs(s/A), abs(-1/P**2-s*A/P**2), abs(-B/Q**2+1/Q**2), abs(1/B))
        inside = s*A*(1/A**2-1/P**2)+(1/P**2-1/Q**2)+B*(1/Q**2-1/B**2)
        variation = sum(jumps, R(0))+inside
        J = 12/A+5/A**2
        assert J.overlaps(2*(1/RAMP+1)/A+5/A**2) and variation < J
        print("consistency: TV(H')", variation.str(8), "< J", J.str(8), "for A =", A.str(8))


def monotonicity_exponents():
    assert (467*a).overlaps(R("43.008832")) and 467*a > 6
    # Degree bounds for L times each remaining loss.
    for t in (p8.t1, p8.t2, p8.t3):
        assert (R(1)/2-t/p8.k)*467 > 5
    assert b*467/2 > 5 and b*467/6 > 4 and (1-b)*467 > 3 and R(467)/2 > 4
    print("467a =", (467*a).str(10), "> 6, the degree of the centering term")


TABLE = {
    "469": ("2.94859865230", "0.0460940998848", "0.0160642105731", "0.000805396867"),
    "500": ("2.94926903784", "0.0276599305764", "0.00467625845916", "0.0299571327"),
    "827.47": ("2.95328283158", "9.06905373e-5", "2.89136993e-8", "0.0581888085"),
    "4600": ("2.95830890011", "1.13755803e-35", "1.12649681e-71", "0.0532534595"),
}


def table_three():
    for L, (main, ordinary, switched, margin) in TABLE.items():
        m, e_p, e_a, e_s, _ = p8.budget(R(L))
        assert e_p < R(main) and e_a < R(ordinary) and e_s < R(switched) and m > R(margin)
        # Each entry is within one unit of its last printed digit.
        for value, text in ((e_p, main), (e_a, ordinary), (e_s, switched)):
            assert R(text)-value < unit_of(text)
        assert m-R(margin) < unit_of(margin)
    assert p8.budget(R("469"))[1] > R("2.94859865229")  # the former entry was a midpoint
    assert p8.budget(R("468.438102"))[0] < R("-5.97e-10")
    assert p8.budget(R("468.438103"))[0] > R("8.49e-10")
    assert p8.budget(R(640))[0] > R("0.0574981511")
    half = p8.budget(R(4600))[0]/2
    assert R("0.0266267") < half < R("0.0420627")
    print("Table 3: every printed charge is an upper bound and every margin a lower bound;",
          "K6(4600)/2 =", half.str(8), "< 0.0420627")


def unit_of(text):
    mantissa, _, power = text.partition("e")
    digits = len(mantissa.partition(".")[2])
    return R(10)**(int(power or 0)-digits)


def nondecreasing(v):
    return all(map(le, v, v[1:]))


def trace_slabs(name, cutoff, price, degree, expected):
    """Run the unmodified table() and test every hypothesis of Lemma A.1 on its calls."""
    lo, hi = R(200), w.ball(Fraction("468.438103"))
    slabs, heads = [], []
    floors = []  # arrays the next slab input must dominate
    original_step, original_head = w.step, w.exact_and_recursive_head

    def traced_step(upper, lower, shift, denominator, implicit):
        assert nondecreasing(upper) and nondecreasing(lower)
        assert upper[0] >= 0 and lower[0] >= 0 and lower[-1] <= w.SCALE
        old_u, old_l = upper.copy(), lower.copy()
        original_step(upper, lower, shift, denominator, implicit)
        assert all(map(le, old_u, upper)) and all(map(le, old_l, lower))
        n = len(upper)
        if implicit:
            # New children, also after clipping: the rounded slab update.
            assert denominator == w.GROWTH
            slabs.append(shift)
            for floor_u, floor_l in floors:
                assert all(map(le, floor_u, old_u)) and all(map(le, floor_l, old_l))
            floors.clear()
            floors.append((upper.copy(), lower.copy()))
            child_u, child_l = upper, lower
        else:
            child_u, child_l = old_u, old_l
        for i in range(n):
            inside = i+shift < n
            cl = child_l[i+shift] if inside else w.SCALE
            assert denominator*(upper[i]-old_u[i]) >= old_u[i]+cl
            if inside:
                grown = old_l[i]*denominator+old_l[i]+child_u[i+shift]
                assert lower[i]*denominator >= min(w.SCALE*denominator, grown)
            else:
                assert lower[i] == w.SCALE
        assert nondecreasing(upper) and nondecreasing(lower)

    def traced_head(local_lo, top, *rest):
        hu, hl = original_head(local_lo, top, *rest)
        assert nondecreasing(hu) and nondecreasing(hl)
        assert hu[0] >= 0 and 0 <= hl[0] and hl[-1] <= w.SCALE
        assert (top-hi).contains(0)
        heads.append((len(slabs), local_lo))
        floors.append((hu.copy(), hl.copy()))
        return hu, hl

    w.step, w.exact_and_recursive_head = traced_step, traced_head
    try:
        upper, lower, count = w.table(Fraction(200), Fraction("468.438103"), cutoff, price, degree)
    finally:
        w.step, w.exact_and_recursive_head = original_step, original_head
    assert count == len(slabs) == expected

    # Rebuild the dyadic mesh, then compare it with the recorded calls at
    # higher precision, where the products below are exact.
    X = R(".74130")/w.ball(prod(Fraction(q-2, q-1) for q in w.HEAD))
    ratio = 1+R(1)/w.GROWTH
    mesh = [(X/hi).lower()]
    for _ in slabs:
        mesh.append((mesh[-1]*ratio).lower())
    end = (cutoff/(1-lee_nosal(cutoff*200))).upper()
    working = ctx.prec
    ctx.prec = 2*working+80
    lo, hi = R(200), w.ball(Fraction("468.438103"))
    X = R(".74130")/w.ball(prod(Fraction(q-2, q-1) for q in w.HEAD))
    speed = R(".9982")
    assert mesh[0] < X/hi
    for left, right, shift in zip(mesh, mesh[1:], slabs):
        assert left < right <= left*ratio
        assert R(shift) >= right*w.GRID/speed
    assert mesh[-1] >= end
    # The entry point X/L of every L in [200, hi] lies in a covered group.
    covered = mesh[0]
    for start, local_lo in heads:
        assert start % 24 == 0 and mesh[start] <= covered
        covered = mesh[min(start+24, len(mesh)-1)]
        # Every L >= 200 with X/L <= the end of the group has L >= local_lo.
        assert local_lo <= lo or local_lo <= X/covered
    assert covered > X/lo
    ctx.prec = working
    print("slab trace,", name+":", count, "slabs,", len(heads), "head entries; order,",
          "child index, rounding, monotonicity and coverage agree with Lemma A.1")


if __name__ == "__main__":
    ctx.prec = 176
    boundary_repair()
    input_ranges()
    tail_factor()
    contour_constants()
    monotonicity_exponents()
    table_three()
    ctx.prec = 160
    trace_slabs("ordinary", R(".094"), ordinary_price, 1, 2472)
    trace_slabs("switched", R(".17"), spectral_price, 3, 3079)
    print("ALL REVISION CHECKS PASSED")
