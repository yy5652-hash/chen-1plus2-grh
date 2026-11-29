"""Head bounds and slab sweeps for one box [lo,hi] of values of L = log N."""
from fractions import Fraction as Q
from functools import cache
from math import prod

if not __debug__:
    raise SystemExit("Assertions are part of the certificate: do not use -O.")

from flint import arb, ctx
from p8_weights import odd_primes
from p12_weights import cap_options, SCALE as P12_SCALE

ctx.prec = 160

S = 1 << 33
FEE_EXTRA = 1 << 72
R = arb
HEAD = tuple(odd_primes(420))
SPEED = R(".9982")
UNIT = R(".74130")


def ball(v):
    return R(v.numerator)/v.denominator if isinstance(v, Q) else R(v)


def ceil(x):
    return int(x.upper().ceil().unique_fmpz())


def floor(x):
    return int(x.lower().floor().unique_fmpz())


def err(t):
    return 3*t*(-t/2).exp()/(8*R.pi())


def update(u, l, shift, den, implicit):
    order = reversed(range(len(u))) if implicit else range(len(u))
    for i in order:
        j = i+shift
        old = u[i]
        if j < len(u):
            u[i] += (old+l[j]+den-1)//den
            l[i] = min(S,l[i]+(l[i]+u[j]+den-1)//den)
        else:
            u[i] += (old+S+den-1)//den
            l[i] = S


def transport(u,l,shifts,den):
    n=len(u)
    for shift in shifts:
        # The source arrays contain nonnegative integer ticks. The only
        # unchecked sums below use at most three times this bound.
        if max(u.max(),l.max())>2**60 or den>2**30:
            raise OverflowError("integer transport bound")
        for i in range(n-1,-1,-1):
            j=i+shift
            if j<n:
                u[i]+=(u[i]+l[j]+den-1)//den
                l[i]=min(S,l[i]+(l[i]+u[j]+den-1)//den)
            else:
                u[i]+=(u[i]+S+den-1)//den
                l[i]=S

try:
    import numpy as np
    from numba import njit
    fast_transport=njit(cache=False)(transport)
except ImportError:
    fast_transport=None


@cache
def head_options(h):
    # Store the model gap and the first two marked moments of each raw-cap option.
    pset = HEAD[:h]
    opts = [[], []]
    for n in (k for k in (0,1,2,3,4,5,6,8,10,13,16,20) if k<=h):
        tail=pset[n:]
        gs=[1/R(p-1) for p in tail]
        if not sum(gs)<1:
            continue
        v=prod((1-g for g in gs),start=R(1))
        degree=min(5,len(tail))
        es=[R(1)]+[R(0)]*degree
        ms=es[:]
        js=[R(0) for _ in es]
        ks=js[:]
        for p,g in zip(tail,gs):
            beta=1-2*g
            lp=R(p).log()
            mark=(1-g)*lp
            for i in range(degree,0,-1):
                ks[i]+=beta*ks[i-1]+2*mark*js[i-1]+mark*lp*ms[i-1]
                js[i]+=beta*js[i-1]+mark*ms[i-1]
                ms[i]+=beta*ms[i-1]
                es[i]+=g*es[i-1]
        lh=R(prod(pset[:n])).log()
        var=sum((R(p).log()**2/4 for p in pset[:n]),R(0))
        for d in range(degree+1):
            # Only literal integer-cap P8 tails: exactly the subsets of
            # cardinality <= d fit this cap. This survives every deletion.
            cap=prod(tail[len(tail)-d:]) if d else 1
            if d<len(tail) and cap>=prod(tail[:d+1]):
                continue
            gap=abs(sum((-1)**i*es[i] for i in range(d+1))/v-1) if d<len(tail) else R(0)
            mult=sum(ms[:d+1])*(1<<n)/v
            tailj=(1<<n)*sum(js[:d+1])/v
            logmass=mult*lh/2+tailj
            second=mult*(lh**2/4+var)+lh*tailj+(1<<n)*sum(ks[:d+1])/v
            row=(ceil(gap*S),mult,logmass,second,1/v)
            if d==len(tail):
                opts[0].append(row)
                opts[1].append(row)
            else:
                opts[d%2].append(row)
    return opts


def base_table(lo, hi, grid, price, ordinary, hmax):
    fees = price.prepare(lo, hi, grid)
    # P12 raw clipped caps on the first five primes, exact head as an option.
    rawlog = R(prod(HEAD[:5])).log()
    base = fees(0,rawlog)
    exact = fees(5,rawlog/(2 if ordinary else 1))
    u,l = [],[]
    for side,dest in enumerate((u,l)):
        best = exact[:]
        for gap, count in cap_options()[side]:
            g = (gap*S+P12_SCALE-1)//P12_SCALE
            best = [min(v,g+count*b) for v,b in zip(best,base)]
        dest.extend(best if side==0 else [min(v,S) for v in best])
    for h, p in enumerate(HEAD[5:hmax],6):
        update(u,l,ceil(R(p).log()*grid/lo),p-2,False)
        rawlog += R(p).log()
        if h<=20:
            exact = fees(h,rawlog/(2 if ordinary else 1))
            u = list(map(min,u,exact))
            l = list(map(min,l,exact))
        if h in (6,8,10,13,16,20,24,30,40,55,75,hmax):
            for dest,rows in zip((u,l), head_options(h)):
                for gap,m,j,second,inv in rows:
                    if gap>=max(dest):
                        continue
                    vals=fees.option(gap,m,j,second,inv)
                    dest[:]=map(min,dest,vals)
    return u,l


class OrdinaryPrice:
    def __init__(self, lo, hi, twist=False):
        self.twist = twist
        # The exact prefix and at most five tail primes cost less than 200 extra log units.
        # Remove from the ordinary source only primes dividing N or the finite
        # head; imprimitive lifts at the outer modulus are charged chainwise.
        self.chains = 10*(ball(hi)+200)**2*(-ball(lo)/2).exp()
    def prepare(self,lo,hi,grid):
        beta=R(".254602")
        intercept=R(".29718" if self.twist else ".09378")
        scale=6*(-lo/2).exp()
        pole=ceil(S*scale*R(7)/12)
        inc=(lo/grid).exp()
        v0=[]
        v1=[]
        for i in range(grid//2+1):
            x=R(i)/grid
            # A negative intercept prevents a degree-only monotonicity test.
            # Use the right endpoint when the decreasing-product test is inconclusive.
            if (R(1)/2-x)*lo>=2 and beta*x*lo>=2*intercept:
                t=x*lo
            else:
                t=x*hi
            v0.append(ceil(FEE_EXTRA*S*scale*((beta*t-intercept).max(0)+self.chains)))
            v1.append(ceil(FEE_EXTRA*S*scale*beta))
            scale*=inc
        shift=1<<20
        def option(gap,m,j,second,inv):
            m,j,p=ceil(shift*m),ceil(shift*j),ceil(pole*inv)
            return [gap+p+(m*x+j*y+shift*FEE_EXTRA-1)//(shift*FEE_EXTRA) for x,y in zip(v0,v1)]
        def calc(h,head):
            return option(0,R(1<<h),R(1<<h)*head,R(0),R(1<<h))
        calc.option=option
        return calc

def anchored(lo,hi,cut,price,grid,growth,ordinary,a):
    """One entry profile for a range of the scaled finite-head coordinate."""
    L,H,v=map(ball,(lo,hi,cut))
    # All possible smaller ordinary cutoffs are obtained by deleting primes.
    # Folded switched head primes must lie below the first prime window.
    hmax=80 if ordinary else 30
    test=v*H if ordinary else ball(a)*L
    h=0
    for p in HEAD[:hmax]:
        if R(p).log()>test:
            break
        assert R(p).log()<=test
        h+=1
    assert h>=5
    u,l=base_table(L,H,grid,price,ordinary,h)
    if ordinary and h<hmax:
        assert all(x<=y for x,y in zip(u,u[1:])) and all(x<=y for x,y in zip(l,l[1:]))
        return u,l
    from p11_uniform_primes import coordinate_ratio
    vol=prod((Q(p-2,p-1) for p in HEAD[:h]),start=Q(1))
    x=(UNIT/ball(vol)/H).lower()
    end=(v*coordinate_ratio(v*L)).upper()
    ratio=1+R(1)/growth
    shifts=[]
    while x<=end:
        nx=(x*ratio).lower()
        assert nx>x
        shifts.append(ceil(nx*grid/SPEED))
        x=nx
    if shifts and fast_transport is not None and max(max(u),max(l))<=2**60:
        uu=np.array(u,dtype=np.int64)
        ll=np.array(l,dtype=np.int64)
        fast_transport(uu,ll,np.array(shifts,dtype=np.int64),growth)
        u,l=uu.tolist(),ll.tolist()
    else:
        for sh in shifts:
            update(u,l,sh,growth,True)
    assert all(v<=w for v,w in zip(u,u[1:])) and all(v<=w for v,w in zip(l,l[1:]))
    return u,l
