"""Head-prime accounting for the support of P6's averaged Rosser weights."""
from collections import defaultdict
from functools import lru_cache
from math import prod
from fractions import Fraction

from flint import arb, ctx

from p6_support import UNIT

ctx.prec = 176
R = arb
k, unit = R(".99938"), R(UNIT)
HEAD = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61)
FOLD = (3,5,7,13)
HEAD_COUNT = 2**len(HEAD)
HEAD_DIVISOR_SUM = prod(1+p for p in HEAD)
HEAD_PRODUCT = prod(HEAD)


@lru_cache(maxsize=2)
def head_caps(fold=False):
    """(ceil(-log cap), sum of caps) grouped independently of any N."""
    smallest_tail = k*R(HEAD[-1]).log()
    W = R(1)
    label = {}
    for p in HEAD:
        label[p] = unit/W
        W *= 1-1/R(p-1)
    bins = defaultdict(lambda: R(0))
    assert sum(Fraction(1,p-1) for p in FOLD)==1

    def descend(i, total, test_next, test_after, weight):
        # The two possibilities have opposite parity at the next included prime.
        if i < 0:
            bill = total.max(test_next.min(test_after))/k
            bucket = int(bill.upper().ceil().unique_fmpz())
            bins[bucket] += weight*(-bill).exp()
            return
        descend(i-1, total, test_next, test_after, weight)
        p=HEAD[i]
        if fold and p in FOLD:
            if p==3:
                return
            weight*=1-2/R(p-1)
        t=label[p]
        descend(i-1, total+t, test_after, test_next.max(total+3*t), weight)

    descend(len(HEAD)-1, R(0), smallest_tail, 2*smallest_tail, R(1))
    return tuple(sorted(bins.items()))


@lru_cache(maxsize=1)
def rough_bounds():
    limit=2_000_000
    flags=bytearray([1])*(limit+1)
    flags[0]=0
    for p in (2,)+HEAD:
        flags[p::p]=bytes(limit//p)
    count=0
    for n in range(1,limit+1):
        count+=flags[n]
        if n>=67:
            assert 1000*count<=159*n
        if n>=1000:
            assert 1000*count<=153*n
    volume=prod(1-1/R(p) for p in (2,)+HEAD if p<=43)
    assert volume+R(8192)/limit < R(".153")
    return R(".159"),R(".153")


@lru_cache(maxsize=256)
def smooth_table(quarter_floor, log_ceiling=85, steps=160, maximum=6):
    """Uniform log-identity recursion for rough squarefree z-smooth counts."""
    T=R(quarter_floor)/4
    # A shell in v=log(p)/log(z) contributes its Lebesgue length; the
    # upper-tail discrepancy is charged once at v=1 by partial summation.
    assert T>R(HEAD[-1]).log() and T>4
    assert 3*R(4)**2*(-R(2)).exp()/(8*R.pi()) < R(".26")
    discrepancy=R(".26")+3*T**2*(-T/2).exp()/(8*R.pi())
    volumes=[]
    density=R(1)
    for i,p in enumerate((2,)+HEAD):
        density*=1-1/R(p)
        volumes.append((density,2**i))
    cap67,cap1000=rough_bounds()
    shell=(-T/steps).exp()
    integral=R(1)
    bounds=[R(1)]
    # Start the length-one sliding sum with the trivial estimates at negative indices.
    total=R(steps)
    for j in range(1,steps*maximum+1):
        s=R(j)/steps
        integral=(1-shell)*bounds[-1]+shell*integral
        end=bounds[max(0,j-steps)]
        correction=integral+discrepancy*end-R(HEAD[-1]).log()*bounds[-1]
        candidate=(total/steps+(correction/T).max(correction/log_ceiling))/s
        e=(-s*T).exp()
        rough=bounds[-1].min(e.max(cap67))
        if s*T>R(1000).log():
            rough=rough.min(cap1000)
        for vol,err in volumes:
            rough=rough.min(vol+err*e)
        # Store a safe endpoint so that many subtractions in the sliding
        # sum do not enlarge the radii of the recurrence.
        next_bound=min(bounds[-1],rough.min(candidate).upper())
        assert next_bound>=0
        bounds.append(next_bound)
        total+=bounds[-1]-end
    return steps,bounds


def table_fraction(s, T, table, fold=True, singleton=True):
    """Cap-weighted density, with the exceptional single tail prime included."""
    steps,bounds=table
    caps=head_caps(fold)
    value=R(0)
    if singleton and not (s-1)*T>caps[-1][0]:
        value=HEAD_COUNT*((-(s-1)*T).exp()+(-s*T).exp())
    for bill,mass in caps:
        idx=int(((s-bill/T)*steps).lower().floor().unique_fmpz())
        value+=mass*bounds[min(max(0,idx),len(bounds)-1)]
    return value

def main():
    caps=head_caps()
    assert sum(mass for _,mass in caps)<R(".100916") and caps[-1][0]==55
    print("head subsets, largest bill bucket, sum of caps",
          HEAD_COUNT,caps[-1][0],sum(m for _,m in caps).str(15))
    print("head divisor sum",HEAD_DIVISOR_SUM)
    table=smooth_table(4*38)
    print("sample normalized support caps",
          *(table_fraction(R(s),R(38),table).str(12) for s in ("2.5","3","5.2")))


if __name__=="__main__":
    main()
