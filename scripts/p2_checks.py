"""Direct rational checks of the small finite polynomial and conductor recursions."""
from fractions import Fraction as Q
from functools import cache
from itertools import combinations
from math import prod
from p2_inputs import A, S, exp_floor
from p2_sieve import Folded, Rosser
from p2_audit import finite_rows


class SmallTable:
    # The last four primes share a bin and use the grouped elementary polynomials.
    small = (3, 5, 11, 101, 103, 107, 109)

    @cache
    def bin(self, u, v):
        group = [p for p in self.small if exp_floor(u) < p <= exp_floor(v)]
        return len(group), sum(-(-S//(p-1)) for p in group)


def subsets(items):
    return [frozenset(s) for i in range(len(items)+1) for s in combinations(items,i)]


def phi(s):
    return prod(p-1 for p in s)


def phistar(s):
    return prod(p-2 for p in s)


def volume(s):
    return prod((Q(p-2,p-1) for p in s),start=Q(1))


def direct_rosser():
    table=SmallTable()
    h,cap=Q(1),30
    root=Rosser(table,h,cap)
    root.advance(5)
    head=frozenset(table.small[:3])
    profiles=[Folded(table,h,cap,b,3) for b in (False,True)]
    for model in profiles:
        model.advance(5)
    divisors=subsets(table.small)
    cost={p:next(j for j in range(1,6) if p<=exp_floor(j*h)) for p in table.small}
    for k in range(cap+1):
        for side in range(2):
            if side==1 and k<5:
                continue
            coeff={}
            for d in divisors:
                budget=k
                for depth,p in enumerate(sorted(d,reverse=True)):
                    j=cost[p]
                    if budget<j or (depth%2==side and budget<=3*j):
                        break
                    budget-=j
                else:
                    coeff[d]=(-1)**len(d)
            assert len(coeff)==root.count[side][k]
            for active in divisors:
                score=sum(t for d,t in coeff.items() if d<=active)
                assert (1 if side==0 else -1)*(score-int(not active))>=0
            v=volume(table.small)
            principal=sum(Q(t,phi(d)) for d,t in coeff.items())
            gap=(principal/v-1)*(1 if side==0 else -1)
            assert 0<=gap<=Q(root.gaps[side][k],S) and 0<Q(root.volume,S)<=v
            grouped={}
            for d,t in coeff.items():
                v,c=d-head,d&head
                for u in subsets(c):
                    key=(v,u)
                    grouped[key]=grouped.get(key,0)+Q(t,phi(c))
            for model,count in zip(profiles,(phi,phistar)):
                mass=sum(abs(t)*count(u) for (v,u),t in grouped.items())
                degree=sum(abs(t)*count(u)*sum(cost[p] for p in v|u) for (v,u),t in grouped.items())
                assert mass*model.den==model.count[side][k]
                assert degree*model.den==model.degree[side][k]


def direct_bonferroni():
    primes=SmallTable.small
    for row in finite_rows(primes):
        head,outer=primes[:row.head],primes[row.head:row.primes]
        active=head+outer
        divisors=subsets(active)
        coeff={d:(-1)**len(d) for d in divisors if len(d.intersection(outer))<=2}
        grouped={f:sum((Q(t,phi(d)) for d,t in coeff.items() if f<=d),start=Q(0))
                 for f in divisors}
        assert row.main.contains(A(grouped[frozenset()]))
        mass=sum(abs(t)*phistar(f) for f,t in grouped.items())
        assert row.mass.contains(A(mass))
        # A separate log sum over all individual conductors with nonzero weight.
        moment=sum((A(abs(t)*phistar(f))*A(prod(f)).log() for f,t in grouped.items()),start=A(0))
        assert row.moment.overlaps(moment)
        for deleted in divisors:
            rest=[d for d in divisors if d.isdisjoint(deleted)]
            principal=sum(Q(coeff.get(d,0),phi(d)) for d in rest)
            assert principal/volume(set(active)-deleted)<=grouped[frozenset()]/volume(active)
            deleted_mass=sum(phistar(f)*abs(sum((Q(coeff.get(d,0),phi(d)) for d in rest if f<=d),
                                                start=Q(0))) for f in rest)
            assert volume(deleted)*deleted_mass<=mass


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Assertions must be enabled.')
    direct_rosser()
    direct_bonferroni()
    print('PASS direct signed-subset and deletion checks for the finite majorants.')
