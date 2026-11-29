"""Independent Arb certificates for Global_1_2.pdf, §§2–3, at d5de7d8.

Run with python-flint 0.9.0. No repository code, generated modules or tables
are used. Inputs are integers or decimal strings; comparisons require strictly
separated balls. The displayed intervals include the decimal printing error.
"""

from math import isqrt
from flint import arb, ctx

ctx.prec = 224
R = arb
L = R(4600)
a, b = R(".089"), R(1) / 3
t, t3 = R(".4786"), R(".474")
s = t / a
H = s - 4
d = R(".0001")
ell = d.log1p()
v = R("1e-10")
U = R(".74")
eg = R.const_euler().exp()


def certify(name, value, *, lo=None, hi=None):
    if lo is not None and not R(lo) < value:
        raise ArithmeticError(f"{name}: insufficient lower bound {value} vs {lo}")
    if hi is not None and not value < R(hi):
        raise ArithmeticError(f"{name}: insufficient upper bound {value} vs {hi}")
    print(f"{name:32s} {value.str(14)}")
    return value


def primes_to(n):
    return [p for p in range(2, n + 1) if all(p % k for k in range(2, isqrt(p) + 1))]


def interfaces():
    v_min = R(1)
    for p in primes_to(58)[1:]:
        v_min *= R(p - 2) / (p - 1)
    certify("section 2 cutoff", (R(65) / 16).exp(), lo=58, hi=59)
    certify("section 2 product lower input", v_min, lo=".18032")
    left = R("42.83")
    certify("log(4e18)", R(4 * 10**18).log(), lo="42.83282603", hi="42.83282604")
    certify("log(2^7000)", 7000 * R(2).log(), lo=4600)
    end = 6 * 43 * (2 * R(65) / 16 - 2 * left).exp() / R(".18032")
    certify("section 2 endpoint charge", end, hi="3.038e-31")
    certify("section 2 printed subtotal", R(".19019") - R(".173826765508")
            - R(".00836") - R("3.1e-31"), lo=".00800323449")


def support():
    # pp. 18–20, (3.2) and the two half-line support slacks.
    pi = R.pi()
    zmass = 2 + R.const_euler() - (4 * pi).log()
    certify("zeta reciprocal-square mass", zmass, hi=".0463")
    x = R(18)
    certify("integrated psi coefficient", zmass + 1 / (2 * x**2 * x.sqrt()
            * (1 - 1 / x**2)), hi=".047")
    x = R(23)
    certify("minimum backward endpoint", x - R(".44") * x**(R(3)/4), lo=18)
    certify("maximum relative step", R(".44") / x.sqrt().sqrt(), hi=".21")
    certify("backward derivative cost", R(".22") + 2 * R(".047") / R(".44"), hi=".44")
    certify("forward derivative cost", R(".22") + R(".047") / R(".44")
            * (1 + R("1.21")**(R(3)/2)), hi=".48")
    l = x.log()
    certify("integrated kernel coefficient", R(".047") * (1 + 1/l
            + 2*(2 + 3/l + 2/l**2)), hi=".36")
    zlog = a * L
    certify("upper endpoint in (3.2)", (R(".48") * (-zlog/4).exp()
            + R(".36") * (-zlog/2).exp()) / zlog, hi=".0001")
    def label_loss(u):
        return (R(".44") / u.sqrt().sqrt() + R(".36") / u.sqrt()
                + u.log() / (u-2) - R(".012") * u.log())
    primes = primes_to(1400)
    small = sum(R(p).log() for p in primes if 3 <= p <= 19)
    loss = sum(label_loss(R(p)).max(0) for p in primes if p >= 23)
    certify("R(1400), decreasing thereafter", label_loss(R(1400)), hi=0)
    certify("sum of positive prime losses", loss, hi=25)
    certify("small prime log support", small, hi="15.4")
    for exponent, k, slack in [(t, R(7)/2, "1.2"), (t3, R(6), "1.5")]:
        log_cap = L/2 - k * L.log()
        certify(f"support slack ({k.str(2)})", log_cap
                - (exponent * L + 25) / R(".9879") - R("15.4"), lo=slack)
        certify("minimum slope of slack", R(1)/2 - exponent/R(".9879") - k/L, lo=0)
    certify("minimum log(H3/10^9)", L/2 - 6*L.log() - R(10**9).log(), lo=0)
    certify("ordinary support/H1", (-R("1.2")).exp(), hi=".305")
    certify("Lean AP normalized cost", R("1.5")*R(".305")*R("4.4")/(U*R("67.8")),
            hi=".0402")


def qplus(u):
    # Bordignon–Starichkova, arXiv:2211.08844v1, p. 3, Lemma 3.
    logu = u.log()
    return (R(".165") + R("12.683")/u + R("254.980")/u**2
            + R("2607.854")/u**3 + R("11605.056")/u**4
            + (-u/4).exp() * (R("1.314")*u + R(".092")*logu + R("60.883")
            + (R("8.250")*logu + R("939.260"))/u))


def distribution():
    # Equations (3.3)–(3.5).
    c59 = R(1)
    for p in primes_to(59)[1:]:
        c59 *= 1 - R(1)/(p-1)**2
    residues = (1, 7, 11, 13, 17, 19, 23, 29)
    tail = sum(R(1)/(30*(44+r)) for r in residues)
    certify("prime product through 59", c59, lo=".66234")
    certify("tail loss in odd product", tail, hi=".00462")
    certify("singular-series lower bound", 2*c59*(1-tail)/eg, lo=".74")
    zlog = a * L
    z = zlog.exp()
    e1 = 3 * zlog * (-zlog/2).exp() / (8*R.pi())
    e2 = (1/(z-2)).expm1()
    e3 = L/(R(2).log()*(z-1))
    certify("relative V deficit", 1-(1-e1)*(1-e3), hi="1e-10")
    certify("relative V excess", (1+e1)*(1+e2)-1, hi="1e-10")
    certify("harmonic error times L^2", e1 * L**2, hi=1)
    u = R(20)
    # li(exp u) = Ei(u). Signs at 20 extend by differentiation for u>=20.
    certify("li lower slack at 20", u.ei() - u.exp()/u*(1+1/u), lo=0)
    certify("li upper slack at 20", u.exp()/u*(1+1/u+3/u**2) - u.ei(), lo=0)
    certify("prime count uniform error", L**3 * (-L/6).exp()/(72*R.pi())
            + 27/L, hi=1)
    certify("deleted primes lower |A|", L**3 * (-L/2).exp()/(8*R.pi())
            + L**3 * (-L).exp()/R(2).log(), hi=1)
    certify("q+(409.4)", qplus(zlog), hi=".64")
    certify("q+(4600)", qplus(L), hi=".175")
    certify("centered AP coef", qplus(L) + 1/(16*R.pi())
            + 2*(-L/2).exp()/R(2).log(), hi=".195")
    # p. 23: divide the low-conductor estimate by W L² exp(-aL/6);
    # log H <= L/2, log Y <= L/3, and Y >= exp(aL).
    certify("low conductor coefficient", R("1.1")/2 *
            (2/L + R("1.28")/3 + 1/(2*R(2).log())), hi=6)
    certify("dyadic middle coefficient", R("4.4")*R(12).sqrt(), hi=16)
    certify("dyadic leading coefficient", 24*R(1).exp(), hi=72)
    certify("nonunit cost coefficient", R("2.2")/(4*R(2).log()), hi=1)


def integral(first, last, function, curvature):
    """Composite midpoint with a global proven |f''| bound; error <= length*h²*M/24."""
    n = 4096
    h = (last-first)/n
    value = sum(function(first + (2*i+1)*h/2) for i in range(n)) * h
    error = (last-first) * h**2 * curvature / 24
    return value + (-error).union(error)


def large_budget():
    # pp. 23–24. The report proves the two global second derivative bounds.
    def ij(j):
        def integrand(x):
            return x.log1p()/(2+x) * (((3+H)/(3+x)).log() + j*(H-x).log1p())
        return integral(R(0), H, integrand, 6)
    i0 = certify("I0", ij(0), lo=".0322011", hi=".0322013")
    i1 = certify("I1", ij(1), lo=".1288045", hi=".1288047")
    c = certify("c(a,b)", integral(a, b, lambda u: (2-3*u).log()/(u*(1-u)), 4000),
                lo=".5605398", hi=".5605402")
    certify("e^gamma", eg, lo="1.78107", hi="1.78108")
    certify("log(s-1)", (s-1).log(), lo="1.47648")
    certify("ordinary upper logarithm", ((s-1)*b/(t-b)).log(), hi="2.30706")
    certify("log(b/a)", (b/a).log(), hi="1.32051")
    m0 = certify("M0", (1-v)*2*eg/t*((s-1).log()+i0), lo="11.22890")
    m1 = certify("M1", (1+2/L)*(1+v)/(2*a*(1-R("1e-15")))
                 * (2*eg/s*(((s-1)*b/(t-b)).log()+i1) + 4*eg*a/((t-b)*L**2)),
                 hi="9.06881")
    m2 = certify("M2", (1+v)*eg/t3*(1+d)*(1+4/L)
                 * (c + 2/L**2 + ((b/a).log()+2/L**2)*(6*ell/L+8/L**2)), hi="2.10830")
    ap = certify("E_AP", R(".2925")/(U*L.sqrt()), hi=".00582795")
    sw = certify("E_sw", 36*(1+d).sqrt()/(U*ell*L**3)
                 + 13*(1+d)*L**5/(U*ell)*(-a*L/6).exp(), hi=".000005841")
    res = certify("normalized residual bound", L**2/U *
                  (2*(-a*L).exp()+(-(1-b)*L).exp()+(-L).exp()), hi="9.061e-171")
    certify("endpoint expression (3.11)", m0-m1-m2-ap-sw-res, lo=".04596")
    printed_net = R("11.2273")-R("9.0704")-R("2.1090")-R(".000007")-R(".0000003")
    certify("paper rounded budget", printed_net-R(".00583"), lo=".0059")
    certify("Lean rounded budget", printed_net-R(".0402"), lo=".0059")


if __name__ == "__main__":
    interfaces()
    support()
    distribution()
    large_budget()
