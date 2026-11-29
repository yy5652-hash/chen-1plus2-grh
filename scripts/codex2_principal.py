"""Principal contribution via convolution of two prime reciprocal measures."""
from fractions import Fraction as F
from functools import cache
from flint import arb
from codex2_support import ball, cost, integer_part, primes_to
from codex2_windows import SCALE, prime_mass, upper
from codex2_cell import B, Z, Y, CAPS


def principal_multiplier(cap,b):
    cut = (cap-1)//3
    tp = [arb(0) for _ in range(cap+1)]
    tm = tp.copy()
    ratio = arb(1)
    budget_product = 1
    product_limit = integer_part(ball(b).exp())
    for p in primes_to(integer_part((arb(cut)/8).exp()))[1:]:
        j = cost(p)
        g = 1/arb(p-1)
        if j > 8*Z:
            ratio *= 1-g
            budget_product *= p
            if budget_product <= product_limit:
                ratio /= 1-g
        # Descending capacities refer only to previous-prime child states.
        for k in range(cap,-1,-1):
            tp[k] = (tp[k]+g*(tm[k-j] if k > 3*j else 1))/(1-g)
            if k >= j:
                tm[k] = (tm[k]+g*tp[k-j])/(1-g)
    return ratio*(1+tp[cap])


Y0 = Y-F(1,100)
STEP = F(1,16)


@cache
def f_integral(t,b):
    # Tail integral of F from t to infinity for the degree-four log majorant.
    x = (-ball(t)).exp()
    def pair(k):
        return x**k/k - x**(k+1)/(k+1)
    return pair(2)-sum(pair(j+2)/(ball(b)*j) for j in range(1,5))


def kernel(w):
    if w <= Y+Y0:
        return arb(0)
    return ball((w-Y)*(w-Y0)/(Y*Y0)).log()/ball(w)


def pair_mass(ell,b):
    end = ell-Y-Y0
    if end <= 0:
        return arb(0)
    total = arb(0)
    t = F(0)
    while t < end:
        nxt = min(t+STEP, end)
        total += kernel(ell-t)*(f_integral(t,b)-f_integral(nxt,b))
        t = nxt
    tv = ball(F(4,27))*(2+ball(F(25,12)/b))
    def eps(t):
        return 3*ball(t)*(-ball(t)/2).exp()/25
    h = ball((ell-Y0)/Y).log() + 2*eps(Y)
    return total + tv*(eps(Y0)*h + eps(Y)*ball((ell-Y)/Y0).log())


def main(b=B):
    last = b-2*Y
    breaks = [Z]+[F(int(48*(Z+t*(last-Z))),48) for t in (F(54,100),F(8,10))]+[last]
    terms = []
    for l,r,cap in zip(breaks,breaks[1:],CAPS):
        cut = F((cap-1)//3,8)
        prev = None
        x = l
        charge = arb(0)
        while x < r:
            h = pair_mass(b-x,b)
            if x <= cut:
                h *= 1+1/(ball(x).exp()-2)
            current = upper(h)
            if prev is not None:
                assert current <= prev
                charge += arb(prev-current)/SCALE*prime_mass(l,x)
            prev = current
            x = min(x+STEP,r)
        charge += arb(prev)/SCALE*prime_mass(l,r)
        term = ball(6*b/4)*charge*principal_multiplier(cap,b)
        terms.append(term)
        print("capacity",cap,"principal upper numerator",upper(term))
    return sum(terms)


if __name__ == "__main__":
    print("principal upper numerator at scale 10^62:",upper(main()))
