"""Exact finite comparisons for the Selberg model and one production Buchstab group."""
from fractions import Fraction as Q
from math import gcd, lcm, prod

from flint import arb
from codex2_support import ball, primes_to
from codex4_certificate import lower_g
from codex4_ordinary import DEN, grouped_losses


def selberg():
    cases = 0
    for radius in (17,40,100):
        primes = primes_to(radius)[1:]
        factors = {n: tuple(p for p in primes if n%p==0)
                   for n in range(1,radius+1,2) if all(n%(p*p) for p in primes)}
        h = {n:prod((Q(1,p-2) for p in ps), start=Q(1)) for n,ps in factors.items()}
        g = lambda ps: prod((Q(1,p-1) for p in ps), start=Q(1))
        assert lower_g(arb(radius).log()) <= ball(sum(h.values()))
        for n_even in (2,6,30,210):
            ds = [d for d in factors if gcd(d,n_even)==1]
            total = sum(h[d] for d in ds)
            rho = {d:(-1)**len(factors[d])*h[d]/(g(factors[d])*total)
                     *sum(h[e] for e in ds if e*d<=radius and gcd(d,e)==1) for d in ds}
            assert rho[1]==1 and max(map(abs,rho.values()))==1
            assert sum(map(abs,rho.values()))==sum(d*h[d] for d in ds)/total
            q = next(p for p in primes if gcd(p,n_even)==1)
            expectation = conditional = Q(0)
            for i in ds:
                for j in ds:
                    term = rho[i]*rho[j]*g(set(factors[i])|set(factors[j]))
                    expectation += term
                    if lcm(i,j)%q:
                        conditional += term
            assert expectation==1/total
            assert 0<=conditional<=expectation/(1-g([q]))
            cases += 1
    return cases


def group():
    # The old head/primewise state is a shared input. Perform the next full
    # group one prime at a time, without its Taylor bound or integer rounding.
    a = Q(120)
    old_u,old_d = grouped_losses(a,44)
    bound_u,bound_d = grouped_losses(a,45)
    ps = primes_to(277)[1:]
    small, group_ps = [p for p in ps if p<=244],[p for p in ps if p>244]
    assert 244<ball(Q(44,8)).exp()<245 and 277<ball(Q(45,8)).exp()<278
    v0 = DEN*prod((Q(p-2,p-1) for p in small), start=Q(1))
    last = len(old_u)-1
    for mask in range(1<<len(group_ps)):
        u,d = list(map(Q,old_u)),list(map(Q,old_d))
        before = v0
        for i,p in enumerate(group_ps):
            h = Q(1,p-1)
            here = before*(1-h)
            if mask & (1<<i):
                new_u = [u[k]+h*(min(before,d[k+45]) if k+45<=last else before)
                         for k in range(last+1)]
                d = [min(here,d[k]+h*u[k+45]) if k+45<=last else here for k in range(last+1)]
                u = new_u
            else:
                d = [min(here,v) for v in d]
            before=here
        assert all(x<=y for x,y in zip(u,bound_u,strict=True))
        assert all(x<=y for x,y in zip(d,bound_d,strict=True))
    return 1<<len(group_ps), last+1


if __name__=='__main__':
    print("exact Selberg cases", selberg())
    print("production group: deletion masks, conductor states", *group())
