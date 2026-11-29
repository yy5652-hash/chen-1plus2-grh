"""Ordinary and switched columns for one row, uniform in L.

The row is covered by boxes [A,H] in L. Each box gives head bounds and one
slab sweep; terminal arrays are maximized over all boxes before one sign test.
"""
from fractions import Fraction as Q
from p11_uniform_sieve import S,R,ball,ceil,anchored,OrdinaryPrice
from p11_uniform_primes import discrepancy,signed,coordinate_ratio,UNIT
from p11_uniform_triples import principal_band,SwitchPrice
from p11_uniform_checks import check_inputs


def exact(value):
    """Accept only exact inputs. A float such as 42.83 is a different rational."""
    assert type(value) in (str,int,Q),("inexact input",value)
    return Q(value)


def medium_samples(lo,ap,yp,rp,grid,upper_ticks):
    """24 monotone reciprocal integrals, each with its signed endpoint credit."""
    L=ball(lo)
    data=[]
    x=ap
    i=-(-ap*grid//1)
    previous=R(0)
    result=R(0)
    for j in range(1,25):
        stop=yp+rp*j/24
        while x<stop:
            right=min(stop,Q(i,grid))
            if right>x:
                height=1+R(upper_ticks[i])/S
                result+=ball(right/x).log()*height-(height-previous)*signed(ball(x)*L)[0]
                previous=height
                x=right
            if right==Q(i,grid):
                i+=1
        data.append((result+previous*signed(ball(stop)*L)[1]+signed(ball(ap)*L)[0])/2)
    return data


def ordinary_cost(lo,ap,yp,rp,grid,ou,ol,medium_bounds):
    L,a,y,flat=map(ball,(lo,ap,yp,yp+rp))
    def upper(i):
        return 1+R(ou[i])/S
    medium_cost=sum(medium_bounds)/24
    ss=Q(23,100)
    assert ap<ss<yp and 2*ss<Q(1,2)
    # Bound sum over q^-2 by partial summation of the cumulative prime
    # measure on [a,s], with interval discrepancy. Decrease the multiplier
    # exp(-uL) separately on each moving bin to retain the joint endpoint.
    # A crude all-integer bound suffices: sum_{n>z}1/(n(n-1))=1/floor(z).
    square=R(0)
    for j in range(24):
        l=ap+(ss-ap)*j/24
        r=ap+(ss-ap)*(j+1)/24
        t=ball(l)*L
        harmonic=(ball(r)/ball(l)).log()+discrepancy(t)
        square+=upper(ceil(ball(2*r)*grid))*harmonic/(2*(t.exp()-1))
    square=square.min(upper(ceil(ball(2*ss)*grid))/(2*((a*L).exp()-1)))
    # 1/(q-1)-1/q=1/(q(q-1)). Below the square split the increasing
    # square-modulus curve also bounds the first-power curve.
    split=ball(ss)*L
    medium_cost+=square+upper(ceil(flat*grid))*(1/split+discrepancy(split))/(2*(split.exp()-1))
    iv=a*L*coordinate_ratio(a*L)/UNIT
    tail=L*iv/6*((1/split+discrepancy(split))*(-split).exp()+(1/(y*L)+discrepancy(y*L))*(-y*L).exp())+R(9)/2*L*iv*(-L/2).exp()
    # Numerator and volume contribute at most L^2 before the decreasing exp.
    assert min(ss,yp, Q(1,2))*lo>2
    return R(ol[0])/S+medium_cost+square+tail




def profile(lo,hi,a,y,r,d,grid,growth,step,kind):
    # Ascending bins in s=(UNIT/W(47))/L, represented without roundoff by
    # s/(UNIT/W(47))=1/L. The two full-domain tables can use different grids.
    v=Q(1,hi)
    stop=Q(1,lo)
    size=grid//2+1
    upper=[0]*size
    lower=[0]*size
    count=0
    samples=[0]*24
    mid=(a+1-2*y)/2
    bands=((a,mid),(mid,1-2*y))
    while v<stop:
        end=min(stop,v*step)
        small,big=1/end,1/v
        if kind=="ordinary":
            u,_=anchored(small,big,a,OrdinaryPrice(small,big,True),grid,growth,True,a)
            _,l=anchored(small,big,a,OrdinaryPrice(small,big),grid,growth,True,a)
            if lo<60:
                row=medium_samples(small,a,y,r,grid,u)
                samples=[max(old,ceil(z*S)) for old,z in zip(samples,row)]
        else:
            amount=sum(principal_band(small,big,left,right,y,y+r) for left,right in bands)
            fee=SwitchPrice(small,big,a,y,y+r,bands,amount)
            u,l=anchored(small,big,d,fee,grid,growth,False,a)
            # Use the same absolute model mass for all stored upper ordinates.
            # No corresponding ordinary value is computed at this entry.
            u=[ceil(amount*(S+tick)) for tick in u]
        upper=list(map(max,upper,u))
        if kind=="ordinary":
            lower=list(map(max,lower,l))
        count+=1
        v=end
    assert v==stop and all(x<=y for x,y in zip(upper,upper[1:]))
    if kind=="ordinary":
        uniform=medium_samples(lo,a,y,r,grid,upper)
        data=[v.min(R(k)/S) for v,k in zip(uniform,samples)] if lo<60 else uniform
    else:
        data=[]
    return upper,lower,data,count

def certify(lo,hi,a,y,r,d,grid,growth,step,kind):
    """Upward-rounded uniform column in units of 10^-12, and the number of boxes."""
    assert __debug__
    check_inputs()
    lo,hi,a,y,r,d,step=map(exact,(lo,hi,a,y,r,d,step))
    assert type(grid) is int and type(growth) is int and grid>0 and growth>0
    assert Q('42.83')<=lo<hi<=200 and 3*y>1 and a<1-2*y and a<d<y
    assert r>0 and y+r<Q(1,2) and grid%2==0 and step>1 and growth>=1
    assert kind in ('ordinary','switch')
    assert (ball(a*lo)).exp()>59
    assert (1-d)*lo>1 and 2*Q(23,100)+Q(2,grid)<Q(1,2)
    u,l,samples,n=profile(lo,hi,a,y,r,d,grid,growth,step,kind)
    t=ball(a*lo)
    emin,emax=signed(t)
    if kind=="ordinary":
        v=ordinary_cost(lo,a,y,r,grid,u,l,samples)
    else:
        vol=ball(a/d)*(emin-signed(ball(d*lo))[0]).exp()
        debit=1/(1-1/(t.exp()-1))
        sw=R(u[0])/S*vol*debit/4
        tmax=1/(ball(a)*(t.exp()-1))
        assert sw*debit*(debit*tmax+emax-emin).exp()<R(1)/2
        tiny=6*ball(lo)*t*coordinate_ratio(t)/UNIT*(-2*ball((1-d)*lo)).exp()
        v=sw+tiny-emin/2
    print(kind,lo,hi,'boxes',n,'uniform cost',v.str(16),'ticks',ceil(v*10**12),flush=True)
    return ceil(v*10**12),n

