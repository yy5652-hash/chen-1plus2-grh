"""Section 4 pp. 1-5 and 10-11: check constants and small exact Rosser cases."""
from bisect import bisect_right
from fractions import Fraction as Q
from itertools import combinations
from math import prod

from flint import arb
from p3_primes import A, S, Capacities, expfloor, rosser_table, up


def analytic_inputs():
    x=arb(8).exp()
    t=8
    lower=Q(1,2)
    upper=Q(13,20)
    # Derivative residual in (2), after removing the positive factor x/t^4.
    assert (lower-Q(1,2))*t-3*lower/2<0
    assert (upper-Q(1,2))*t-3*upper/2>0
    initial=x*(x+1)/2+x**2*A((1+Q(1,2*t)+upper/t**2)/(2*t))+x*x.sqrt()*8/25
    assert initial<8000000 and Q(1,25)*(1+Q(2,3))==Q(1,15)
    # PDF p. 11. The smallest d=(k+1)t is 16.  The residual linear
    # polynomial in d is (c-6)d-4c; the signs persist for every d>=16.
    assert (8-6)*16-4*8==0
    assert -4*6<0
    m0=(1+Q(1,16)+Q(2,16**2))/16+Q(8,16**4)
    assert 1+A(m0)+8*(-arb(4)).exp()/25<2
    # Four algebraic coefficients of the decreasing upper envelope for W_J.
    for terms in (0,4):
        b=Q('42.83')
        assert sum(Q(1,j) for j in range(1,terms+1))<b
        for power in range(1,5):
            def diff(k,up):
                if power==4:
                    a,c=(8,6) if up else (6,8)
                else:
                    a=c=(2 if power==3 else 1)
                return Q(a,(k+1)**power)-Q(c,(k+2)**power)
            safe=diff(1,True)-sum(max(Q(0),diff(1+j,False))/(b*j)
                                  for j in range(1,terms+1))
            assert safe>0
    # Pages 1-2 put 25 in place of 8*pi, and e^8 above the theta threshold.
    assert 8*arb.pi()>25 and x>2657
    print('prime moment inequalities: k=1 in (2), all k>=1 on p. 11; J=0,4')


def rosser_check():
    ps=(3,5,7,11,13,17,19)
    h=Q(1,2)
    class TinyMeasure:
        def __init__(self):
            self.ps=ps

        def endpoint(self,t):
            return bisect_right(ps,expfloor(t)),0
    need=Capacities({j:set(range(1,25)) for j in range(1,7)})
    tab=rosser_table(TinyMeasure(),h,need)
    states=0
    for j in need:
        eligible=ps[:bisect_right(ps,expfloor(j*h))]
        prices={p:next(i for i in range(1,j+1) if expfloor(i*h)>=p) for p in eligible}
        for size in range(len(eligible)+1):
            for keep in combinations(eligible,size):
                vol=prod(1-Q(1,p-1) for p in keep)
                for k in need[j]:
                    principal=Q(1)
                    for n in range(1,len(keep)+1):
                        for path in combinations(reversed(keep),n):
                            cap=k
                            for depth,p in enumerate(path,1):
                                if depth%2 and cap<=3*prices[p]:
                                    break
                                cap-=prices[p]
                            else:
                                principal+=Q((-1)**n,prod(p-1 for p in path))
                    assert principal>=vol
                    assert Q(up(tab[j,k]),S)>=principal/vol
                    states+=1
    print('small exact subset/capacity cases',states)


if __name__=='__main__':
    analytic_inputs()
    rosser_check()
