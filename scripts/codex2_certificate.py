"""End-to-end directed margins in units (N/6)V_N(exp(11/2))."""
from fractions import Fraction as F
from math import isqrt
from flint import arb
from codex2_cell import A,B,Z,Y,CAPS,total
from codex2_ordinary import ordinary,prime_bins
from codex2_principal import main as principal
from codex2_support import ball,integer_part,primes_to,support
from codex2_windows import SCALE,upper


def prime_count(n):
    # Independently count primes using Eratosthenes on the distinct floor
    # quotients of n; no segmented marks and no prime data are used.
    root = isqrt(n)
    keys = sorted({*range(1,root+1),*(n//k for k in range(1,root+1))},reverse=True)
    s = {v:v-1 for v in keys}
    for p in range(2,root+1):
        if s[p] == s[p-1]:
            continue
        for v in keys:
            if v < p*p:
                break
            s[v] -= s[v//p]-s[p-1]
    return s[n]


def check(a,b):
    assert Z+3*Y>b and 3*Y>b>2*Y+Z and b-Z<4*(Y-F(1,100))
    assert 8*Z == int(8*Z) and 8*Y == int(8*Y)
    v = arb(1)
    for p in primes_to(integer_part(ball(Z).exp()))[1:]:
        v *= arb(p-2)/(p-1)
    endpoint = sum(6*ball(b)*(2*(arb((k-1)//3)/8-ball(a))).exp()/v for k in CAPS)
    o = ordinary(a,b)
    m, r, e = upper(principal(b)), upper(total(a,b)), upper(endpoint)
    margin = o-m-r-e
    print("CERT",a,b,"scale",SCALE)
    print("ordinary",o,"principal",m,"remainder",r,"endpoint",e,"margin",margin,flush=True)
    assert margin > 0


if __name__ == "__main__":
    bands,den = support(40)
    assert F(sum(bands.values()),den) == F(9,8)
    assert sum(n for n,_,_ in prime_bins().values()) == (
        prime_count(integer_part(ball(Y).exp()))-prime_count(integer_part(ball(Z).exp())))
    for a,b in ((A,B),(F(58),F(59)),(F(59),F(60))):
        check(a,b)
