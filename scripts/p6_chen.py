"""Arb certificate for the symmetric large-prime switching bound in CODEX_P6.md."""
from functools import lru_cache

from flint import arb, ctx
from p6_support import DEFECT, K, UNIT, V


ctx.prec = 176
R = arb
a, b, t1, t2, t3, ell = map(R, (
    "0.091486", "0.302838", "0.473687", "0.475743", "0.470274", "0.001265"
))
k, defect, unit, v = map(R, (K, DEFECT, UNIT, V))
base = R(827)
g = R.const_euler().exp()
pi = R.pi()


def q_plus(T):
    """BS Lemma 3 with the negative summand removed, T = log x."""
    return (R("0.165") + R("12.683")/T + R("254.980")/T**2
            + R("2607.854")/T**3 + R("11605.056")/T**4
            + (-T/4).exp()*(R("1.314")*T + R("0.092")*T.log() + R("60.883")
                             + R("8.250")*T.log()/T + R("939.260")/T))


def size_checks():
    L = base
    T, B = a*L, b*L
    z = T.exp()
    # The decimal exponents have a+3b exactly 1 (integer check).
    assert 91486 + 3*302838 == 10**6
    assert a < b and b > R("0.30") and b < R(1)/3
    assert 4 < t1/a < 6 and 4 < t2/a < 6
    assert 1 < (t2-b)/a < 3 and 1 < t3/b < 3
    assert 3 < t2/a-1 < 5
    assert T > R(10**7).log() and B > 20 and 1-a-b < 3*b
    for t in (t1, t2, t3):
        log_level = (t*L+defect)/k
        assert (R(1)/2-t/k)*L > 5 and log_level < L/2
        assert log_level > R(10**9).log()
    # Schoenfeld and elementary li bounds at log x = 20, followed by differentiation.
    assert 20*R(20).ei()/R(20).exp() > 1+R(1)/20
    assert 20*R(20).ei()/R(20).exp() < 1+R(1)/20+R(3)/400
    assert q_plus(L)+(1/R(2).log()+1/L)*(-L/2).exp() < R("0.182")
    assert q_plus(B) < R("0.64")
    assert 1/b+3/(b*b*L)+L*B**2*(-B/2).exp()/(8*pi) < R("3.36")
    assert (1+R("3.36")/L)/b < 4
    assert 1+1/T+3/T**2+T**2*(-T/2).exp()/(8*pi) < 2
    harmonic_error = 3*T*(-T/2).exp()/(8*pi)
    assert harmonic_error < v
    assert (1-harmonic_error)*(1-L/(R(2).log()*(z-1))) > 1-v
    assert (1+harmonic_error)/(1-1/(z-2)) < 1+v
    assert 1/(1-1/z) < 1/(1-v)
    assert R("0.43") > R(96)/225+4/3000
    assert R("8.1").exp() > 3000
    assert R("0.182") > 1/(8*pi)
    assert 1/(b-ell/L)+L**2*(-B/2).exp()/(4*pi*ell)+2*L*(-B).exp()/ell < 4
    assert 4*(((1-2*b)/a).log()+2*v) < 6
    assert 1/(b-ell/L) < 4 and 1/(b*(b-ell/L)) < 12
    assert 2*((1-b)/b).log()/(2*b) < 3
    assert ((1-b)/b).log() < 1 and 1/(1-b) > 1
    assert 8*(R(1)/2).exp() < 14
    assert 2+R("1.28")*B.exp().sqrt()*L < 2*B.exp().sqrt()*L
    assert B/6 > 5 and ell*(T+B).exp() > 1


def smooth_fraction(s):
    """Uniform squarefree odd z-smooth count divided by X, X >= z**s."""
    T = a*base
    assert s*T > R(3000).log()
    answer = R("0.43")
    product = R(1)
    for j in range(1, 6):
        product *= s-7/T-(j-1)
        if (s-j)*T > R("8.1"):
            assert product > 0
            moment = R(-7).exp()+R("0.43")*(1+2/T)**j/product
            answer = answer.min(moment)
    return answer


def sieve_integral(t, j):
    """Composite Simpson with a complex-disc bound on the fourth derivative."""
    H = t/a-4
    n = 2048
    h = H/n
    accum = R(0)
    for i in range(1, n):
        x = i*h
        value = (1+x).log()/(2+x)*(((3+H)/(3+x)).log()+j*(1+H-x).log())
        accum += (4 if i % 2 else 2)*value
    # Both endpoint values vanish. Bound 4! * 16 * 2**4 < 6200.
    error = 6200*H**5/(180*n**4)
    return h*accum/3 + R(0,error.upper())


def c_upper(lo, hi, cutoff):
    """Truncated power series, every omitted integral coefficient is negative."""
    const = ((1-cutoff)/cutoff).log()
    result = const*(hi/lo).log()
    partial = R(0)
    ratio = 1/(1-cutoff)
    assert const < ratio
    for n in range(1, 61):
        partial += ratio**n/n
        result += (const-partial)*(hi**n-lo**n)/n
    return result


@lru_cache(maxsize=1)
def constants():
    lower = 2*g/t1*((t1/a-1).log()+sieve_integral(t1,0))
    upper = (g/t2*(((t2/a-1)*b/(t2-b)).log()+sieve_integral(t2,1))
             +2*v*g/(t2-b))/(1-v)
    ordinary = (1-v)*(lower-upper)
    assert ordinary > 0
    c = c_upper(a,b,b)+R(2)/3*c_upper(b,1-2*b,b)
    lower_count = smooth_fraction(t1/(k*a))
    medium_count = R(0)
    subdivisions = 256
    for i in range(subdivisions):
        u = a+(b-a)*i/subdivisions
        w = a+(b-a)*(i+1)/subdivisions
        medium_count += ((w/u).log()+2*v)*smooth_fraction((t2/k-w)/a)
    return lower,upper,ordinary,c,lower_count,medium_count


def budget(L):
    assert L >= base
    lower, upper, ordinary, c, count1, count2 = constants()
    def relative_level(t):
        return ((t/k-R(1)/2)*L+defect/k).exp()
    ap = R("0.182")/unit*L**3*(count1*relative_level(t1)
                               +count2*relative_level(t2)/2)
    main = (g/t3*(1+v)*ell.exp()*(1+R("2.36")/L)
            *(c+3*v+(((1-2*b)/a).log()+2*v)*(4*v+6*ell/L)))
    boxes = 1+(1-a-2*b)*L/ell
    small = 24*ell*L*(-b*L/6).exp()
    large = ((24*ell).sqrt()/L
             *(14*relative_level(t3)+16*L**2*(-b*L/2).exp()
               +R("2.2")*L*(-b*L/6).exp()))
    center = 4*L**2*(-a*L).exp()
    switched_error = boxes*L**2*ell.exp()/(3*unit)*(small+large+center)
    elementary = L**2/unit*(2*(-a*L).exp()+(-(1-b)*L).exp()+(-L).exp())
    margin = ordinary-ap-main-switched_error-elementary
    return margin,ap,main,switched_error,elementary


def bs_comparison():
    # Fixed-a ideal leading coefficient for BS at common level 1/2-alpha.
    # Enclose the integral from both sides by bounding the omitted series tail.
    z0, y0 = R(1)/8, R(1)/3
    c = c_upper(z0,y0,y0)
    # Sum_{j<=n} (3/2)^j/j < 3*(3/2)^n. Geometric tail at y0=1/3.
    c += R(0,(R(3)/R(2)**60).upper())
    t = (z0+y0+((z0-y0)**2+4*z0*y0*c.exp()).sqrt())/2
    alpha_max = R(1)/2-t
    print("BS ideal common-level alpha limit",alpha_max.str(15))
    print("BS ideal necessary L, u=9551", (9551/alpha_max).str(13))
    print("BS ideal necessary L, u=400", (400/alpha_max).str(13))
    assert R(4600)/24 < 400


def main():
    size_checks()
    bs_comparison()
    lower, upper, ordinary, c, count1, count2 = constants()
    for name,value in zip(("lower","half-upper","ordinary","switch integral upper",
                           "lower support fraction","medium support fraction"),
                          (lower,upper,ordinary,c,count1,count2)):
        print(name,value.str(17))
    for endpoint in ("827","828","4600"):
        values = budget(R(endpoint))
        print("L",endpoint,"margin/AP/main/switch error/end",
              " ".join(value.str(13) for value in values))
    assert budget(R(827))[0] < 0 and budget(R(828))[0] > 0
    # Integer grid in units of 10^-6. Only interval-proved comparisons choose a side.
    lo, hi = 827_000_000, 828_000_000
    while hi-lo > 1:
        mid = (lo+hi)//2
        value = budget(R(mid)/10**6)[0]
        if value > 0:
            hi = mid
        else:
            assert value < 0
            lo = mid
    print("zero bracket, endpoints in millionths",lo,hi)
    for n in (lo,hi):
        print(n,budget(R(n)/10**6)[0].str(12))


if __name__ == "__main__":
    main()
