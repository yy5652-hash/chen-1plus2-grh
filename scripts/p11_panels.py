"""Bernstein certificate for a closed L panel, with no subdivision of its sign test."""
from fractions import Fraction as Q
from math import comb
from p11_sieve import A, GRID, S, up, table
from p11_certificate import tail
from p11_ordinary import ordinary
from p11_norms import switched
from p11_switch import bulk,ratio

NDEG=64
MDEG=128
RAMP=Q(1,16)


def principal_curve(a,b,z,y,pars,max_k):
    knots=[A(0) for _ in range(5)]
    for l,r,(w,h,k) in pars:
        ug=table(int(w*GRID),h,max_k)[0][k]
        factor=(1+A(ug)/S)*ratio(z,w,b)*(A(2)/3 if l>=y else 1)
        if w>l:
            factor/=1-1/(A(l).exp()-1)
        for j in range(5):
            ell=a+(b-a)*j/4
            knots[j]+=factor*bulk(a,b,l,y,Q(0),RAMP,ell,r)
    return knots


def check(a,b,z,y,verbose=True,spread=Q(3,10)):
    a,b,z,y=map(Q,(a,b,z,y))
    assert 60<=a<b<=200 and 4<z<b-2*y and y>12
    assert (z*GRID).denominator==(y*GRID).denominator==(b*GRID).denominator==1
    width=b-a
    max_k=int((b/2+2)*GRID)
    rows=[]
    center=y
    for f in (Q(1,16),Q(1,2),Q(15,16)):
        ref=a+width*f
        y=Q(round(GRID*(center+spread*(f-Q(1,2))*width)),GRID)
        assert z+3*y>b and b-z<Q(7,2)*(y-RAMP) and b-2*y>z
        g,e=ordinary(a,b,z,y,ref)
        sw,pars=switched(a,b,z,y,ref,max_k)
        knots=principal_curve(a,b,z,y,pars,max_k)
        assert knots[0].overlaps(sw[0][0]) and knots[-1].overlaps(sw[1][0])
        rows.append((g,e,knots,sw[0][1]/A(a),sw[0][2],y))
    # Each row is bounded by a convex function of t=(L-a)/(b-a).
    # Jensen bounds it on [0,1] by the Bernstein polynomial of its samples.
    n,m=NDEG,MDEG
    assert m%n==0 and m%4==0
    samples=[[],[],[]]
    for j in range(m+1):
        theta=Q(j,m)
        t=A(theta)
        ell=A(a)+A(width)*t
        decay=(-A(width)*t/2).exp()
        idx=min(3,int(4*theta))
        u=A(4*theta-idx)
        oo,sw=[],[]
        for g,e,knots,c,end,yy in rows:
            oo.append(up(g+e*decay+tail(z,yy,ell)))
            sw.append(up((1-u)*knots[idx]+u*knots[idx+1]+c*ell*decay+end))
        samples[0].append(oo)
        samples[1].append(sw)
        samples[2].append(0)
    numer=[0]*(n+m+1)
    bins=[comb(m,j) for j in range(m+1)]
    for k in range(n+1):
        idx=k*(m//n)
        io=min(range(len(rows)),key=samples[0][idx].__getitem__)
        iw=min(range(len(rows)),key=samples[1][idx].__getitem__)
        if spread:
            io=iw=min(range(len(rows)),key=lambda s:samples[0][idx][s]+samples[1][idx][s])
        # Interpolate valid ordinary and switched witnesses independently with
        # the same nonnegative Bernstein basis. Multiply the two bases exactly.
        c=comb(n,k)
        for j,weight in enumerate(bins):
            loss=samples[0][j][io]+samples[1][j][iw]+samples[2][j]
            numer[k+j]+=c*weight*loss
    bounds=[(v+comb(n+m,i)-1)//comb(n+m,i) for i,v in enumerate(numer)]
    margin=S-max(bounds)
    if verbose:
        print('PANEL',a,b,'Z center',z,center,'Bernstein margin',margin,'index',bounds.index(max(bounds)),
              'endpoint floors',S-bounds[0],S-bounds[-1],flush=True)
    return margin
