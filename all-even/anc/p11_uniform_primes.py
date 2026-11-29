"""Finite two-sided Mertens and volume envelopes for moving log cutoffs."""
from functools import cache
from flint import arb as R
from p8_weights import odd_primes
from p11_uniform_sieve import ceil, floor, err, UNIT

TICKS=256
HIGH=16
BREAK=19*R(10).log()
F=1<<64

@cache
def envelopes():
    # At high t the RH product estimates already suffice. Use the harmonic
    # discrepancy at HIGH to anchor the otherwise unnecessary Mertens constant.
    n=HIGH*TICKS
    ends=[int((R(j)/TICKS).exp().floor().unique_fmpz()) for j in range(n+1)]
    lo=[0]*(n+1)
    hi=lo.copy()
    ratio=lo.copy()
    total=count=0
    vol=R(1)
    primes=iter(odd_primes(ends[-1]+1))
    p=next(primes,None)
    for j in range(1,n+1):
        t0,t1=R(j-1)/TICKS,R(j)/TICKS
        prev=total
        while p is not None and p<=ends[j]:
            total+=F//p
            count+=1
            vol*=1-1/R(p-1)
            p=next(primes,None)
        if j>1:
            lo[j]=floor((R(prev)/F-t1.log())*F)
            hi[j]=ceil((R(total+count)/F-t0.log())*F)
            ratio[j]=ceil(F*UNIT/(vol*t0))
    delta=R(total)/F-R(HIGH).log()
    anchor=err(R(HIGH))
    dl,du=theta_signed(R(HIGH))
    low_tail=floor((delta+dl-du)*F)
    high_tail=ceil((delta+R(count)/F+du-dl)*F)
    # W log x >= C*(1-e); P12 established C*>UNIT.
    rt=ceil(F/(1-anchor))
    for j in reversed(range(2,n+1)):
        low_tail=min(lo[j],low_tail)
        high_tail=max(hi[j],high_tail)
        rt=max(rt,ratio[j])
        lo[j],hi[j],ratio[j]=low_tail,high_tail,rt
    return lo,hi,ratio,delta,R(count)/F


def discrepancy(t):
    if t>=HIGH:
        dl,du=theta_signed(t)
        return (du-dl).min(2*err(t))
    lo,hi,*_=envelopes()
    j=floor(t*TICKS)+1
    return R(hi[j]-lo[j])/F


def coordinate_ratio(t):
    if t>=HIGH:
        return 1/(1-err(t))
    return R(envelopes()[2][floor(t*TICKS)+1])/F

@cache
def signed_tick(j):
    t=R(j)/TICKS
    if j>=HIGH*TICKS:
        return theta_signed(t)
    lo,hi,_,at,rounding=envelopes()
    # Center at the limiting odd-prime Mertens constant, known to lie
    # within err(HIGH) of the anchored finite sum.
    dl,du=theta_signed(R(HIGH))
    return R(lo[j+1])/F-at-rounding+dl, R(hi[j+1])/F-at+du

def signed(t):
    return signed_tick(floor(t*TICKS))

def theta_signed(t):
    # Uniform for every t' >= t, compared to the limiting Mertens constant.
    if t>=BREAK:
        return -err(t),err(t)
    assert t>R(10**6).log()
    rate=R("1.95")*(-t/2).exp()/t
    at=R("1.95")*(-BREAK/2).exp()/BREAK
    return -rate-err(BREAK), 2*rate*(1+1/t)+at+err(BREAK)


def scaled_excess(v, lo, hi):
    # Upper bound for L times the positive interval discrepancy on
    # any subinterval of [v*L,infinity). In the finite theta range the
    # partial-summation integral and its right boundary are nonpositive.
    t=v*lo
    answer=2*lo*err(t)
    assert t>R(10**6).log()
    return answer.min(R("1.95")*(-t/2).exp()/v+2*hi*err(BREAK))
