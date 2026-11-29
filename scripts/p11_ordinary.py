"""Buchstab continuation of finite head and clipped tail bounds at an outer modulus."""
from fractions import Fraction as Q
from functools import cache, lru_cache
from math import comb, factorial
from p11_sieve import A, GRID, S, SMALL, ceildiv, expfloor, mass, odd_primes, prime_groups, up, select_ordinary

EXACT = tuple(odd_primes(128))
SMALL_CUT = 7
DEGREES = (1,2,3,4,5)


@cache
def groups(cut):
    rows = []
    for p in odd_primes(expfloor(min(Q(cut,GRID),SMALL_CUT))+1):
        j = int((GRID*A(p).log()).floor().unique_fmpz())+1
        rows.append((j,1,up(1/A(p-2)),p))
    rows.extend((j,n,v,None) for j,_,n,v,p in prime_groups(cut) if j>SMALL_CUT*GRID)
    return rows


@lru_cache(maxsize=12)
def state(a,ref,b,cut):
    # Store the truncation component and the progression fee at ref separately.
    cap = int((b/2+3)*GRID)
    ts = [A(k)/GRID for k in range(cap+1)]
    scale = 6*(-A(ref)/2).exp()
    chains = 10*A(b+200)**2*(-A(a)/2).exp()
    slope = A('.2582')
    intercept = A('-.076')
    c = [up(scale*t.exp()*((slope*t+intercept).max(0)+chains)) for t in ts]
    d = [up(scale*t.exp()*slope) for t in ts]
    pole = up(scale*A(4)/7)
    ue = [k+pole for k in c]
    ug = [0]*len(ue)
    lg = [S if e>S else 0 for e in ue]
    le = [0 if e>S else e for e in ue]
    loghead = A(0)
    heads = [(0,0,A(0),A(1),A(0))]
    num = 0
    inv = A(1)
    harmonic = A(0)
    finite_tails={}
    last = -1
    finite_tails[0]=([A(1)],[A(1)]+[A(0)]*5,[A(1)]+[A(0)]*5,[A(0)]*6)
    for j,n,v,p in groups(cut):
        ou,oe,ol,of=ug,ue,lg,le
        ug,ue,lg,le=ou.copy(),oe.copy(),ol.copy(),of.copy()
        cu,ce,cl,cf=(ou,oe,ol,of) if p is not None else (ug,ue,lg,le)
        for k in range(cap,-1,-1):
            i=k+j
            ug[k]+=ceildiv(v*(ou[k]+(cl[i] if i<=cap else S)),S)
            ue[k]+=ceildiv(v*(oe[k]+(cf[i] if i<=cap else 0)),S)
            if i<=cap:
                lg[k]+=ceildiv(v*(ol[k]+cu[i]),S)
                le[k]+=ceildiv(v*(of[k]+ce[i]),S)
            if i>cap or lg[k]+le[k]>S:
                lg[k],le[k]=S,0
        num += n
        inv *= 1+A(v)/S
        harmonic += (1/A(p-1) if p else mass(Q(j-1,GRID),Q(j,GRID))[1]/(1-(-A(Q(j-1,GRID))).exp()))
        if p is not None:
            density=1/A(p-1)
            beta=1-2*density
            mark=(1-density)*A(p).log()
            for vv,es,ms,js in finite_tails.values():
                vv[0]*=1-density
                for deg in range(5,0,-1):
                    js[deg]+=beta*js[deg-1]+mark*ms[deg-1]
                    ms[deg]+=beta*ms[deg-1]
                    es[deg]+=density*es[deg-1]
        if p in EXACT:
            loghead += A(p).log()
            heads.append((num,num,loghead,inv,harmonic))
            finite_tails[num]=([A(1)],[A(1)]+[A(0)]*5,[A(1)]+[A(0)]*5,[A(0)]*6)
        if j==last and p not in EXACT:
            continue
        last=j
        if p not in EXACT and j%4 and j!=cut:
            continue
        top=A(j)/GRID
        for h,headn,lh,ih,hh in heads:
            if h>12 and h%3 and headn!=num:
                continue
            tailn=num-headn
            iv=inv/ih
            tau=harmonic-hh
            if tailn and not tau<1:
                continue
            for degree in ((0,) if not tailn else DEGREES):
                if degree>tailn:
                    continue
                assert lh+degree*top+ts[-1]<A(b+200)
                gap=0 if degree==tailn else up(iv*comb(tailn,degree+1)*(tau/tailn)**(degree+1))
                if gap>=S and degree%2:
                    continue
                cnt=sum(comb(tailn,i) for i in range(degree+1))
                count=up((1<<h)*iv*cnt)
                # For a selected tail divisor the log of its conductor is
                # at most its log modulus; aggregate lengths, including d=1.
                logsum=sum(i*comb(tailn,i) for i in range(1,degree+1))
                logmom=up((1<<h)*iv*(cnt*lh/2+logsum*top))
                principal=ceildiv(pole*up(iv*tau.exp()),S)
                if p is not None:
                    vv,es,ms,js=finite_tails[h]
                    signed=sum((-1)**i*es[i] for i in range(degree+1))
                    gap=0 if degree==tailn else up(((-1)**degree*(signed/vv[0]-1)).max(0))
                    folded=sum(ms[:degree+1])
                    count=up((1<<h)*folded/vv[0])
                    logmom=up((1<<h)*(lh*folded/2+sum(js[:degree+1]))/vv[0])
                    principal=ceildiv(pole*up(1/vv[0]),S)

                for gr,er in (((ug,ue),(lg,le)) if degree==tailn else
                              (((lg,le),) if degree%2 else ((ug,ue),))):
                    for k,(a0,a1) in enumerate(zip(c,d)):
                        if gap>=gr[k]+er[k]:
                            continue
                        fee=principal+ceildiv(count*a0+logmom*a1,S)
                        if gap+fee<gr[k]+er[k]:
                            gr[k],er[k]=gap,fee
    return ug,ue,lg,le


def integrate_steps(bins):
    # Abel summation uses one RH discrepancy per *change* of height.
    from p11_sieve import LIMIT,error
    exact=A(0)
    previous=None
    for lo,hi,h in bins:
        if hi<=LIMIT:
            exact+=mass(lo,hi)[1]*h
            continue
        assert lo>=LIMIT
        exact+=h*(A(hi)/A(lo)).log()
        exact+=error(lo)*(h if previous is None else abs(h-previous))
        previous=h
    if previous is not None:
        exact+=error(bins[-1][1])*previous
    return exact


@lru_cache(maxsize=40)
def ordinary(a,b,z,y,ref):
    cut=int(z*GRID)
    assert z*GRID==cut and expfloor(z)>=59
    ug,ue,lg,le=state(a,ref,b,cut)
    # The ordinary LOWER root always uses the literal raw-cap P8 tail.
    # Subtracted medium/square upper roots use the adaptive continuation.
    kmax=int((b/2+2)*GRID)
    gap,count,cap,lh=select_ordinary(cut,kmax,True,ref,Q(0))
    assert A(cap)+lh<A(b+200)
    rawfee=6*count*(-A(ref)/2).exp()*(A('.2582')*(A(cap)+lh/2)
                     +A('.572')+10*A(b+200)**2*(-A(a)/2).exp())
    totals=[gap,rawfee]
    for power,end in ((1,y),(2,max(z,Q(12)))):
        steps=[[],[]]
        left=z
        while left<end:
            right=min(end,left+Q(1,8))
            if left<18<right:
                right=Q(18)
            mult=1/(2*(1-(-A(left)).exp()))
            if power==2:
                mult*=(-A(left)).exp()
            k=int(power*right*GRID)
            assert k==power*right*GRID and k<len(ug)
            for bins,vv in zip(steps,(1+A(ug[k])/S,A(ue[k])/S)):
                bins.append((left,right,vv*mult))
            left=right
        for i,bins in enumerate(steps):
            totals[i]+=integrate_steps(bins)
    return totals[0],totals[1]*(A(ref-a)/2).exp()
