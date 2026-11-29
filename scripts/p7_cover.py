"""Continuous P7 certificate. Inputs are exact decimals; assertions use Arb balls."""
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
import sys

from flint import arb, ctx
from p6_chen import c_upper
from p6_support import DEFECT
from p7_support import (HEAD, HEAD_COUNT, HEAD_DIVISOR_SUM, HEAD_PRODUCT, head_caps, k, unit,
                        smooth_table, table_fraction)

ctx.prec = 176
R = arb
G, PI = R.const_euler().exp(), R.pi()
V = R("0.000004")
DEF = R(DEFECT)
TOP = R(828)
ETA = R(".31")


@dataclass(frozen=True)
class Row:
    a: str
    b: str
    t1: str
    t2: str
    t3: str
    ell: str
    rho: str
    slope: str = "0"
    rise: str = "0"

    def values(self):
        return tuple(map(R,(self.a,self.b,self.t1,self.t2,self.t3,self.ell,self.rho)))


# A single fixed parameter tuple on the entire certified closed interval.
PARAMETERS = Row(".09143", ".31642", ".48325", ".48222", ".45562",
                 "1.50", ".2263", ".0084", ".0137")
START = "312.8"


def auxiliary(L, row):
    a,b,t1,t2,t3,ell,rho = row.values()
    T,B = a*L,b*L
    z = T.exp()
    d = 1-(-ell).exp()
    c0 = 1-2*b
    assert Fraction(row.a)+3*Fraction(row.b) >= 1
    assert a*TOP < 85 and a < b < R(1)/3 and a < c0 and R(".30") < b
    assert 4 < t1/a < 6 and 4 < t2/a < 6
    assert 1 < t3/b < 3
    assert 0 < rho < R(".5") and 0 < ell and T > R(10**7).log()
    slope,rise=R(row.slope),R(row.rise)
    knot=t2-3*a
    first=t2+slope*(knot-a)
    last=t2+rise*(b-knot)
    assert a<knot<b and 0 <= slope and 0 <= rise < 1
    assert 3 < (first-a)/a < 5 and 1 < (last-b)/a < 3
    for t in (t1,first,last,t3):
        assert (t*L+DEF)/k < L/2 and (R(".5")-t/k)*L > 2
    assert (R(".5")-t3/k)*L>3
    for t in (t1,t2,t3):
        assert t*L/k > R(10**9).log()
    assert R(2)/3*t3*L/k > head_caps()[-1][0]
    assert ETA*L > R(HEAD_PRODUCT).log()
    assert ETA < R(".5") and (R(".5")-ETA)*L > 5 and ETA*L > 5
    assert min(a*L,b*rho*L,b*(R(".5")-rho)*L,b*L/2) > 5
    assert R("0.74130815")*(1-V) > unit
    limit = R(10**7)
    E = 3*limit.log()/(8*PI*limit.sqrt())
    assert (1-V)*(1-E)*(1-1/(limit-2)) > k
    E = 3*T*(-T/2).exp()/(8*PI)
    assert E < V and (1-E)*(1-L/(R(2).log()*(z-1))) > 1-V
    assert (1+E)/(1-1/(z-2)) < 1+V and 1/z < V
    assert 1+1/T+3/T**2+T**2*(-T/2).exp()/(8*PI) < 2
    # Explicit ordinary Mellin bound at alpha=1.93 and left-line/deletion fees.
    alpha = R("1.93")
    sig = alpha+R(".5")
    assert alpha**2 < R(15)/4 and 1/(2*alpha) < R(".26")
    euler = 1/(sig-1)**2+1/(R(1).exp()*sig)
    assert ((-PI.log()+((sig+1)/2).log())/2+euler)/alpha < R(".5")
    assert ((-PI.log()+(sig/2).log())/2+1/sig+1/(sig-1))/alpha < R(".5")
    assert ((L**2*2/R(2).log()+4*L+1)*(-L/2).exp()+(L+40)*(-L).exp()) < R(".01")
    # Prime counts for the two rectangular columns; P6's T>=20 li envelope.
    assert B-ell > 20 and (B/2).exp() > 2657
    column=1/(b-ell/L)+L**2*(-B/2).exp()/(4*PI*d)+2*L*(-B).exp()/d
    med,large=(b/a).log()+2*V,(c0/b).log()+2*V
    assert column*(R(3)/4*med+large/2) < R("3.6")
    assert column*(R(9)/16*med+large/2) < R("2.7")
    assert (1+1/B+3/B**2+B**2*(-B/2).exp()/(8*PI))/b < R("3.3")
    assert 1/b < 4 and 2*((1-b)/b).log()/(2*b) < 3 and ((1-b)/b).log() < 1
    # Weighted prime mass: after the continuous integral the RH/tiny-prime
    # allowance is at most sqrt(x)*(1+log x); absorb it in .01/L relatively.
    assert 6*L*B*(1+B)*(-B/2).exp() < R(".01")
    # Lee (Table 5, log x0=80 or 150). For each small primitive conductor
    # choose the first of those x0 at least as large as its conductor.
    assert B > 80 and (1-a-b)*rho*TOP < 150
    assert (1-a-b)*rho*150 < 80*b
    # Lee's bound, Abel summation over a prime prefix and deletion of primes of m.
    assert ((1-a-b)*(1/(8*PI)+rho/(2*PI))+(R("1.44270")+R("3.334")+1/B)/L)<R(".065")
    assert (1+L/R(2).log())*(-B/2).exp()/L < R(".001")
    assert R(".065")*(2+2/B)+R(".001") < R(".14")
    assert (L/2+R(2).log()+R("1.336"))/2 < R(".26")*L
    assert 58/R(2*10**9).sqrt()+R("1.333") < R("1.336")
    assert R("3.6")*R(".26")*R(".14") < R(".14")
    assert 1/(2*R(2).sqrt())<R(".354")
    assert (1-a-2*b)>0
    assert L>20 and L<=TOP


def integr(s,j,scale=1):
    H = s-4
    n = 2048
    dx = H/n
    total = R(0)
    for i in range(1,n):
        x = i*dx
        f = (1+x).log()/(2+x)*(((3+H)/(3+x)).log()+j*(1+(H-x)/scale).log())
        total += (4 if i%2 else 2)*f
    return dx*total/3+R(0,(6200*H**5/(180*n**4)).upper())


@lru_cache(maxsize=16)
def masses(row):
    a,b,t1,t2,_,_,_ = row.values()
    lo = 2*G/t1*((t1/a-1).log()+integr(t1/a,0))
    slope,rise=R(row.slope),R(row.rise)
    knot=t2-3*a
    first=t2+slope*(knot-a)
    last=t2+rise*(b-knot)
    left=G/(t2+slope*knot)*(((first-a)*knot/(3*a*a)).log()
                              +integr(first/a,1,1+slope))
    right=G/(t2-rise*knot)*((3*a*b)/((last-b)*knot)).log()
    hi=(left+right+2*V*G/(last-b))/(1-V)
    c0 = 1-2*b
    c = c_upper(a,b,b)+R(2)/3*c_upper(b,c0,b)
    assert lo>hi
    return (1-V)*(lo-hi),c


def third_prime_cap(X,cut,beta,L,fold,bins=12):
    """At most two tail primes can exceed exp(beta*L); convolve their measures."""
    if not beta<cut:
        return None
    t=beta*L
    low=int((4*t).lower().floor().unique_fmpz())
    high=int((beta*TOP).upper().ceil().unique_fmpz())
    table=smooth_table(low,high)
    step=(cut-beta)/bins
    masses=[((beta+(i+1)*step)/(beta+i*step)).log() for i in range(bins)]
    masses[-1]+=6*t*(-t/2).exp()/(8*PI)
    pairs=[R(0)]*(2*bins-1)
    for i,mu in enumerate(masses):
        for j,nu in enumerate(masses):
            pairs[i+j]+=mu*nu/2
    value=R(0)
    if not (X-cut)*L>head_caps(fold)[-1][0]:
        value=HEAD_COUNT*((-(X-cut)*L).exp()+(-X*L).exp())
    for j,weights in enumerate(([R(1)],masses,pairs)):
        for i,mu in enumerate(weights):
            exponent=(X-j*beta-(i+j)*step)/beta
            value+=mu*table_fraction(exponent,R(low)/4,table,fold,False)
    return value


def support_budget(L,row,panels,fold=True,third=True):
    a,b,t1,t2,_,_,_ = row.values()
    T = a*L
    tables={}
    def density(s,cut):
        # Round log-cutoff endpoints outwards to share the density tables.
        lo=int((4*cut).lower().floor().unique_fmpz())
        hi=int((cut*TOP/L).upper().ceil().unique_fmpz())
        key=(lo,hi)
        if key not in tables:
            tables[key]=smooth_table(lo,hi)
        return table_fraction(s,R(lo)/4,tables[key],fold)
    d1 = density(t1/(k*a),T)
    def harm(t):
        return 3*t*(-t/2).exp()/(8*PI)
    bands=[]
    for i in range(panels):
        u=a+(b-a)*i/panels
        w=a+(b-a)*(i+1)/panels
        knot=t2-3*a
        level=t2+R(0).max(R(row.slope)*(knot-u)).max(R(row.rise)*(w-knot))
        cut=a.min((level-u)/(3*k))
        # The upper weight tests its largest prime at the very first step.
        assert cut*L > R(HEAD[-1]).log()
        X=level/k-w
        cap=density(X/cut,cut*L)
        if third:
            extra=third_prime_cap(X,cut,(level-u)/(5*k),L,fold)
            if extra is not None:
                cap=cap.min(extra)
        bands.append((level,((w/u).log()+harm(u*L)+harm(w*L))*cap))
    return d1,bands


def budget(L,row,support):
    a,b,t1,t2,t3,ell,rho = row.values()
    d1,bands = support
    O,c = masses(row)
    c0 = 1-2*b
    def hf(t):
        return ((t/k-R(".5"))*L).exp()
    def fee(t):
        return R(".26")*(t/k+DEF/(k*L))+R(".51")/L
    medium=sum(mass*fee(level)*hf(level) for level,mass in bands)
    ordinary_error = 6*L**2/unit*(d1*fee(t1)*hf(t1)+medium/2)
    prime_allowance = (R(5)/(6*b)+R(19)/(9*b**2*L)+R(".01"))/L
    main = G/t3*(1+V)*(1+prime_allowance)*(1+1/((a*L).exp()-2))*(c+3*V+((c0/a).log()+2*V)*4*V)
    # A block is V0<=n<e^ell V0, Y=N/V0 and XY=e^ell N.
    boxes = 1+(1-a-2*b)*L/ell
    width = 1-(-ell).exp()
    caps = sum(mass for _,mass in head_caps())
    def geometric(power):
        return (-b*L*power).exp()/(1-(-ell*power).exp())
    small = R(".14")*width*L*geometric(R(".5")-rho)
    top = (R(".52")*L*((ETA-R(".5"))*L).exp()
           +2*(1/R(HEAD[-1])).exp()*caps*hf(t3))*(-ell/2).exp()
    mixed = R(".53")*L**2*(1+HEAD_COUNT)*(-b*L/2).exp()
    inverse = R(".26")*L*(geometric(rho)+boxes*HEAD_DIVISOR_SUM*(-ETA*L).exp())
    large = R(".354")*(R("2.7")*R("3.3")*width).sqrt()/L*(boxes*(top+mixed)+inverse)
    switch = 2*L**2*ell.exp()/unit*(small+large)
    elementary = 6*L**2/unit*(2*(-a*L).exp()+(-(1-b)*L).exp()+(-L).exp()
                              +L/R(2).log()*(-L/2).exp())
    return O,main,ordinary_error,switch,elementary,O-main-ordinary_error-switch-elementary


def run(lo,row,panels,required=True):
    L=R(lo)
    auxiliary(L,row)
    supp = support_budget(L,row,panels)
    values=budget(L,row,supp)
    print("base",lo,"panels",panels,"D1 D2",supp[0].str(12),sum(m for _,m in supp[1]).str(12))
    print("O main AP switch elementary K",*(v.str(14) for v in values))
    if required:
        assert values[0]>R("2.795209780")
        assert values[1]<R("2.710171334") and values[2]<R(".064013839")
        assert values[3]<R(".020803580") and values[4]<R(".000000602")
        assert values[-1]>R(".00022042")
        print("certified closed interval",lo,"828")
    return values[-1]


if __name__ == "__main__":
    if len(sys.argv)==1:
        run(START,PARAMETERS,1024)
    elif len(sys.argv) in (10,11,12):
        run(sys.argv[1],Row(*sys.argv[2:-1]),int(sys.argv[-1]),False)
    else:
        raise SystemExit("usage: p7_cover.py [L a b t1 t2 t3 ell rho [slope [rise]] panels]")
