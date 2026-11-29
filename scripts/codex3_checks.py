"""Small independent checks of the new recursions, with exact rational weights."""
from fractions import Fraction as F
from itertools import combinations
from math import ceil, prod

from codex3_certificate import SCALE, all_large, full_factors
from codex3_ordinary import add_prime, ball, integer_part, primes_to


def buchstab():
    primes, ticks, cap = (3,5,7), (2,3,4), 6
    full = 7
    def members(mask):
        return (i for i in range(3) if mask & (1<<i))
    def h(mask):
        return F(1,prod(primes[i]-1 for i in members(mask)))
    def volume(mask):
        return prod(1-F(1,primes[i]-1) for i in members(mask))
    for pattern in range(4):
        up, down = [0]*(cap+1), [0]*(cap+1)
        states = []
        for active in range(full+1):
            # An empirical positive measure; a deleted prime divides no sample.
            weights = {m:h(m)*volume(active^m)*(1+(m*5+pattern*3)%11)
                       for m in range(full+1) if m & ~active == 0}
            mass = sum(weights.values())
            for j in range(4):
                passed = (1<<j)-1
                for v in range(full+1):
                    k = sum(ticks[i] for i in members(v))
                    if v & (~active|passed) or k>cap:
                        continue
                    actual = sum(w for m,w in weights.items()
                                 if m&v == v and not m&passed)/mass
                    mean = h(v)*volume(active&passed)
                    diff = (actual-mean)*SCALE/(h(v)*volume(active))
                    if j == 0:
                        up[k] = max(up[k],ceil(diff))
                        down[k] = max(down[k],ceil(-diff))
                    states.append((j,k,diff))
        for j in range(4):
            assert all(-down[k] <= diff <= up[k] for level,k,diff in states if level == j)
            if j<3:
                before = ceil(SCALE*volume((1<<j)-1)/volume(full))
                here = ceil(SCALE*volume((2<<j)-1)/volume(full))
                up, down = add_prime(up,down,primes[j],ticks[j],before,here)


def signed_upper():
    # Enumerate every subset independently of the equal-tick polynomial updates.
    for cap in (40,64,89):
        last = integer_part(ball(F((cap-1)//3,8)).exp())
        primes = primes_to(last)[1:][::-1]
        ticks = {p:1+integer_part(8*ball(p).log()) for p in primes}
        total = F(0)
        for size in range(len(primes)+1):
            for subset in combinations(primes,size):
                left = cap
                for i,p in enumerate(subset):
                    j = ticks[p]
                    if left < (j if i%2 else 3*j+1):
                        break
                    left -= j
                else:
                    total += F((-1)**size,prod(p-1 for p in subset))
        assert full_factors()[cap].contains(ball(total))


def direct_triples():
    primes = [p for p in primes_to(150) if p>54]
    volume = prod(F(p-2,p-1) for p in primes_to(54)[1:])
    bound = F(all_large(F(12),F(13),F(4),F(4)),SCALE)
    for n in (170000,300000,440000):
        assert integer_part(ball(12).exp()) < n <= integer_part(ball(13).exp())
        # exp(4)>54 and exp(5)<149; the list covers every possible factor.
        exact = sum(m*(n-m) for q,r,s in combinations(primes,3) if (m:=q*r*s)<n)
        assert 0 <= F(6*13*exact,n**3)/volume <= bound
        if n == 440000:
            assert exact > 0
    assert ball(F(4283,100)).exp() < 4*10**18


if __name__ == "__main__":
    buchstab()
    signed_upper()
    direct_triples()
    print("Exact toy sieve, signed subset sums, direct triples and finite overlap checked.")
