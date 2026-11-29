"""Four closed-panel certificates for the low Chen range. No archived cell inputs."""
from fractions import Fraction as Q
from itertools import combinations
from math import prod
import os

from flint import arb, ctx
from codex_kernel import main as individual_zero_check
from p9_ordinary import SCALE, ZERO, ball, elementary_tail, ordinary_coefficients, up, volume
from p9_switch import DELTA, folded, group_endpoints

# a,b,Z,Y, fractions of panel length for the two ordinary optimizations,
# and (number of exactly sifted head primes, last Bonferroni prime) by q-band.
PANELS = (
    ('42.83',47,'4.5','15.875','3/20','27/40',((4,89),(4,89),(4,89),(3,31),(3,11))),
    (47,'51.25',5,'17.25','1/4','7/10',((6,139),(6,139),(5,139),(3,89),(3,19))),
    ('51.25','55.5','5.375','18.625','1/5','5/8',((7,211),(6,577),(6,577),(4,211),(3,29))),
    ('55.5',60,'5.8125','20.25','1/5','5/8',((8,331),(7,907),(7,967),(6,353),(3,127))),
)


def twist_zero_check():
    q = arb(59)
    slope,offset = ZERO,ZERO
    for alpha,w in ((arb(3)/2,Q(1,4)),(arb(17).sqrt()/2,Q(1,2)),(arb(5)/2,Q(1,4))):
        s = alpha+arb(1)/2
        deriv = q**(-s)*(q.log()*(1+1/(s-1))+1/(s-1)**2)+q.log()/((q-1)*(q**s-1))
        slope += ball(w)/(2*alpha)
        offset += ball(w)/alpha*((s.digamma()-(2*arb.pi()).log())/2+deriv)
    assert slope < ball(Q('.254602')) and offset < ball(Q('-.29718'))


def small_polynomial_check():
    # Independent exact Fourier transform on a small tail, including conductor 1.
    ps = (5,7,11,13,17,19)
    sets = [tuple(s) for k in range(len(ps)+1) for s in combinations(ps,k)]
    phi = lambda d: prod(p-1 for p in d)
    for k in range(1,6):
        signed = {d:Q((-1)**len(d),phi(d)) for d in sets if len(d)<=k}
        coeff = {u:sum((c for d,c in signed.items() if set(u)<=set(d)),Q(0)) for u in sets}
        assert all(c*(-1)**len(u)>=0 for u,c in coeff.items())
        abs_mass = {u:abs(c)*prod(p-2 for p in u) for u,c in coeff.items()}
        projected = sum(prod(Q(p-3,p-1) for p in d) for d in signed)
        assert projected == sum(abs_mass.values())
        for p in ps:
            marked = Q(p-2,p-1)*sum(prod(Q(r-3,r-1) for r in d if r!=p) for d in signed if p in d)
            assert marked == sum(m for u,m in abs_mass.items() if p in u)
        for event in sets:
            poly = sum(c*phi(d) for d,c in signed.items() if set(d)<=set(event))
            assert (-1)**k*(poly-int(not event)) >= 0


def small_switched_check():
    # Sifting 3,5 exactly and sieving 7,11 to degree two is exact on all
    # four primes. Every nontrivial conductor carries the same mass.
    relative_gap, head_volume, bands = folded(2,11)
    assert relative_gap.contains(1) and head_volume.contains(arb(3)/8)
    assert sum(bands.values()) == 15*(3*SCALE//4)


def panel(entry):
    a,b,z,y,f0,f1 = map(Q,entry[:6])
    assert Q('42.83') <= a < b <= 60 and 0 <= f0 <= f1 <= 1
    assert 3*y > b and z+3*y > b and b-z < Q(7,2)*(y-DELTA)
    last = b-2*y
    edges = (z,z+1,z+Q(5,2), z+Q(5,8)*(last-z),z+Q(7,8)*(last-z),last)
    assert last<y and all(l<r for l,r in zip(edges,edges[1:]))
    switches = [group_endpoints(a,b,z,y,l,r,h,c)
                for l,r,(h,c) in zip(edges[:-1],edges[1:],entry[6],strict=True)]
    assert len(entry[6]) == len(switches) == len(edges)-1
    ordinary = [ordinary_coefficients(a,a+f*(b-a),z,y) for f in (f0,f1)]
    e0,e1 = (row[2]+row[4] for row in ordinary)
    # Nonnegative second derivative of the interpolated progression allowance.
    curvature = (b-a)*min(e0,e1)-4*(e1-e0)
    assert curvature >= 0, (a,b,curvature)
    margins = []
    for i,(ell,(base,gap,fee,sg,se)) in enumerate(zip((a,b),ordinary)):
        decay = (-ball(ell-a)/2).exp()
        p,c,end = (sum(row[i][k] for row in switches) for k in range(3))
        budgets = (base,gap,up(decay*fee/SCALE),sg+up(decay*se/SCALE),
                   elementary_tail(ell,z,y),p,c,end)
        margin = SCALE-sum(budgets)
        print('END',a,b,ell,'losses',*budgets,'margin',margin,flush=True)
        assert margin > 0
        margins.append(margin)
    # A uniform diagnostic, independent of which endpoint is tight. Bound
    # the increasing main tail at b and the small sampling term at a.
    elementary = elementary_tail(b,z,y)+up(9*ball(a)*(-ball(a)/2).exp()/(2*volume(z)))
    square_cap = max(row[3] for row in ordinary)+max(row[4] for row in ordinary)+elementary
    print('PANEL',a,b,'margin',min(margins),'curvature_units',curvature,
          'square_and_terminals_cap',square_cap,flush=True)
    return min(margins)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    print('scale',SCALE,'nice',os.getpriority(os.PRIO_PROCESS,0),flush=True)
    individual_zero_check()
    twist_zero_check()
    small_polynomial_check()
    small_switched_check()
    assert ctx.prec >= 256
    assert Q(PANELS[0][0])==Q('42.83') and Q(PANELS[-1][1])==60
    assert all(Q(x[1])==Q(y[0]) for x,y in zip(PANELS,PANELS[1:]))
    minimum = min(map(panel,PANELS))
    assert ball(Q('42.83')).exp()<4*10**18
    print('CERTIFIED',Q('42.83'),60,'panels',len(PANELS),'minimum_numerator',minimum)
