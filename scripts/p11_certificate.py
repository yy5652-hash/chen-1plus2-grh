"""Closed interval certificate for Chen 1+2 under Dirichlet GRH."""
from fractions import Fraction as Q
from functools import cache
import os
import sys

from flint import ctx
from p11_sieve import A, GRID, S, down, expfloor, inv_volume, up
from p11_ordinary import ordinary
from p11_norms import switched


def tail(z,y,ell):
    iv = inv_volume(int(z*GRID))
    return (A(ell)/6*(1/A(expfloor(max(z,Q(12))))+1/A(expfloor(y)))
            +9*A(ell)*(-A(ell)/2).exp()/2)*iv


def probe(a,b,z,y,verbose=True):
    a,b,z,y=map(Q,(a,b,z,y))
    assert 60<=a<b<=200 and z+3*y>b and z<b-2*y<=y
    assert y>12 and expfloor(z)>59
    width=b-a
    max_k=int((b/2+2)*GRID)
    sw,pars=switched(a,b,z,y,(a+b)/2,max_k)
    refs=[a+width*f for f in (Q(1,4),Q(5,8))]
    ordinary_bounds=[tuple(up(v) for v in ordinary(a,b,z,y,r)) for r in refs]
    (g0,e0),(g1,e1)=ordinary_bounds
    # Fixed-witness continuation, including the case where the two witnesses
    # cross inside the panel and their affine interpolation is not convex.
    convex=width*min(e0,e1)>=4*(e1-e0)
    points=[(a,sw[0]),(b,sw[1])]
    if not convex and e0!=e1:
        t=Q(g1-g0,e0-e1)
        if 0<t<1:
            cross=A(a)-2*A(t).log()
            if cross<A(b):
                assert cross>A(a)
                theta=(cross-A(a))/A(width)
                # The same fixed window bounds are convex throughout the panel.
                row=[(1-theta)*x+theta*y1 for x,y1 in zip(*sw)]
                points.append((cross,row))
            else:
                assert cross>=A(b)
    margins=[]
    for i,(ell,sw_row) in enumerate(points):
        dec=(-(A(ell)-A(a))/2).exp()
        if convex:
            g,e=ordinary_bounds[i]
            ov=(A(g)+A(e)*dec)/S
        else:
            ov=min((A(g)+A(e)*dec)/S for g,e in ordinary_bounds)
        margin=1-ov-tail(z,y,ell)-sum(sw_row)
        margins.append(down(margin))
    if verbose:
        print('PANEL',str(a),str(b),'Z,Y',str(z),str(y),'margins',
              *margins,'curvature',int(convex),'bands',len(pars),flush=True)
    return min(margins)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    print('precision',ctx.prec,'nice',os.getpriority(os.PRIO_PROCESS,0),flush=True)
    if len(sys.argv)==5:
        probe(*sys.argv[1:])
