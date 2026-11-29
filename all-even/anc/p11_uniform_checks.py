"""Finite raw-modulus, Fourier-moment and contour checks used by the P11 proof."""
from fractions import Fraction
from functools import cache
from math import prod

from flint import arb as R, ctx
from codex_kernel import main as single_character_constants
from p8_weights import finite_weights, subsets
from p12_checks import complete_units, coordinate
from p11_uniform_sieve import S, HEAD, fast_transport, update


def raw_tails():
    """Compare the raw P8 polynomials and all three marked folded moments."""
    primes = (5, 7, 11, 13, 17, 19)
    tested = 0
    for degree in range(6):
        cap = prod(primes[len(primes)-degree:]) if degree else 1
        if cap >= prod(primes[:degree+1]):
            continue
        for eligible in subsets(primes):
            assert sum(Fraction(1,p-1) for p in eligible) < 1
            side = degree % 2
            weights = finite_weights(eligible)(cap)[side][1]
            divisors = list(subsets(eligible))
            assert weights == {prod(d): (-1)**len(d) for d in divisors if len(d)<=degree}
            direct = [Fraction(0)]*3
            for conductor in divisors:
                f = prod(conductor)
                folded = sum(Fraction(weights.get(prod(d),0),prod(p-1 for p in d))
                             for d in divisors if prod(d)%f == 0)
                amount = abs(folded)*prod(p-2 for p in conductor)
                # Any scalar mark may be substituted for log p in this identity.
                mark = sum(conductor)
                for j in range(3):
                    direct[j] += amount*mark**j
            mass = [Fraction(1)]+[Fraction(0)]*degree
            first = [Fraction(0)]*(degree+1)
            second = first.copy()
            for p in eligible:
                g = Fraction(1,p-1)
                b = 1-2*g
                a = p*(1-g)
                for j in range(degree,0,-1):
                    second[j] += b*second[j-1]+2*a*first[j-1]+a*p*mass[j-1]
                    first[j] += b*first[j-1]+a*mass[j-1]
                    mass[j] += b*mass[j-1]
            assert direct == list(map(sum,(mass,first,second)))
            tested += 1
    assert tested >= 128
    return tested


@cache
def check_inputs():
    """Run once per process; certify() always calls this."""
    single_character_constants()
    ctx.prec = 160
    q = R(59)
    slope = intercept = R(0)
    for alpha,w in ((R(3)/2,R(1)/4),(R(17).sqrt()/2,R(1)/2),(R(5)/2,R(1)/4)):
        s = alpha+R(1)/2
        deriv = q**(-s)*(q.log()*(1+1/(s-1))+1/(s-1)**2)+q.log()/((q-1)*(q**s-1))
        slope += w/(2*alpha)
        intercept += w/alpha*((s.digamma()-(2*R.pi()).log())/2+deriv)
    assert slope<R(".254602") and intercept<R("-.29718")
    assert R(prod(HEAD[:20])).log()+5*R(HEAD[79]).log()<200
    complete_units()
    unit,speed = coordinate()
    assert unit>R(".74130") and speed>R(".9982")
    if fast_transport is not None:
        import numpy as np
        u = [i*i*S//17 for i in range(43)]
        l = [min(S,i*S//19) for i in range(43)]
        a,b = np.array(u,dtype=np.int64),np.array(l,dtype=np.int64)
        shifts = [4,5,5,7,8]
        for shift in shifts:
            update(u,l,shift,37,True)
        fast_transport(a,b,np.array(shifts,dtype=np.int64),37)
        assert u==a.tolist() and l==b.tolist()
    print('raw-cap and exact folded-moment checks',raw_tails(),
          'coordinate lower bounds',unit.str(12),speed.str(12),flush=True)
