"""Independent checks for the variable-level sieve integral and small-prime folding."""
from fractions import Fraction
from itertools import combinations
from math import prod

from flint import acb, arb
from p6_integrals import direct_F
from p7_cover import G, PARAMETERS, V, masses
from p7_support import FOLD


def check_integrals():
    row=PARAMETERS
    a,b,t1,t2,_,_,_=row.values()
    knot=t2-3*a
    left_slope,right_slope=arb(row.slope),arb(row.rise)
    lower=(2*G*arb(3).log()+acb.integral(lambda r,flag: direct_F(r,True,flag),
                                         3,t1/a-1).real)/t1
    def left(u,flag):
        return direct_F((t2+left_slope*(knot-u)-u)/a,True,flag)/u
    def right(u,flag):
        return direct_F((t2+right_slope*(u-knot)-u)/a,False,flag)/u
    upper=(acb.integral(left,a,knot)+acb.integral(right,knot,b)).real/(2*a)
    upper=(upper+2*V*G/(t2+right_slope*(b-knot)-b))/(1-V)
    ordinary=(1-V)*(lower-upper)
    assert masses(row)[0].contains(ordinary)
    def switched(u,flag):
        return ((1-b-u)/b).log(analytic=flag)/(u*(1-u))
    c=(acb.integral(switched,a,b)+arb(2)/3*acb.integral(switched,b,1-2*b)).real
    assert 0 < masses(row)[1]-c < arb("1e-15")
    print("direct integral O",ordinary.str(18),"switch series excess",(masses(row)[1]-c).str(12))


def check_folding():
    subsets=[frozenset(s) for size in range(len(FOLD)+1) for s in combinations(FOLD,size)]
    signed={s:prod(Fraction(-1,p-1) for p in s) for s in subsets}
    primitive={s:prod(p-2 for p in s) for s in subsets}
    folded={s:prod(1-Fraction(2,p-1) for p in s) for s in subsets}
    # Every downward-closed family of subsets is included, even the empty family.
    parents=[sum(1<<subsets.index(s-{p}) for p in s) for s in subsets]
    count=0
    for mask in range(1<<len(subsets)):
        if any(mask&(1<<j) and mask&req!=req for j,req in enumerate(parents)):
            continue
        allowed=[s for j,s in enumerate(subsets) if mask&(1<<j)]
        norm=sum(primitive[j]*abs(sum(signed[e] for e in allowed if j<=e)) for j in subsets)
        assert norm==sum(folded[e] for e in allowed)
        count+=1
    assert count==168
    print("exact head-conductor norm identities",count)


if __name__=="__main__":
    check_integrals()
    check_folding()
