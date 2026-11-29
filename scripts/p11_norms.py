"""Switch with sharp first-prime bands, elementary character orthogonality and P8 weights."""
from bisect import bisect_left
from fractions import Fraction as Q
from functools import cache, lru_cache
from math import exp, sqrt

from p11_sieve import A, GRID, S, SMALL, HEADS, inv_volume, mass, raw_support, table
from p11_switch import bulk, envelope, moments, ratio


@cache
def spacing(lo,top,fall):
    right=top+fall
    edges=[lo]
    for last in (top,right):
        while edges[-1]<last:
            edges.append(min(edges[-1]+Q(1,2),last))
    tail=H=B=A(0)
    for x,y in reversed(list(zip(edges,edges[1:]))):
        h=A(1) if x<=top else A((right-x)/fall)
        a,b=(A(x)/2).exp(),(A(y)/2).exp()
        tail+=2*h*(b-a)
        m=mass(x,y)[1]
        H+=m*h*h
        B+=2*m*h*b*tail
    return H.sqrt(),B.min(H*A(right).exp()).sqrt()


@cache
def head_moments(h,power,shift):
    # Sum over all subsets of eligible head, with a positive factor per prime.
    total,mean,var=A(1),A(0),A(0)
    for p in SMALL[:h]:
        factor=(A(p-1)/(p-2)).sqrt()**power/A(p).sqrt()**shift
        prob=factor/(1+factor)
        total*=1+factor
        mean+=prob*A(p).log()
        var+=prob*(1-prob)*A(p).log()**2
    return total,mean,var


def head_curve(h,power,shift,co):
    total,mean,var=head_moments(h,power,shift)
    c0,c1,c2=co
    return (total*(c0+c1*mean+c2*(mean**2+var)),total*(c1+2*c2*mean),total*c2)


@lru_cache(maxsize=128)
def inverse_sums(cut,h,max_k):
    cnt=table(cut,h,max_k)[2]
    s1,s2=[],[]
    v1=v2=A(0)
    prev=0
    for j,n in enumerate(cnt):
        w=(-A(j)/(2*GRID)).exp()
        v1+=(n-prev)*w
        v2+=(n-prev)*w**2
        s1.append(v1.upper())
        s2.append(v2.upper())
        prev=n
    return cnt,s1,s2


def small_sums(cut,h,max_k,n):
    cnt,s1,s2=inverse_sums(cut,h,max_k)
    j=bisect_left(cnt,n)
    if j==0:
        return A(n),A(n)
    v=(-A(j)/(2*GRID)).exp()
    return s1[j-1]+(n-cnt[j-1])*v,s2[j-1]+(n-cnt[j-1])*v**2


@cache
def features(l,r,y,b,rise,fall,h):
    top=b-l-y
    Hq,Bq=spacing(l,r,Q(0))
    Hr,Br=spacing(y-rise,top,fall)
    g,f=envelope(y,top,rise,fall)
    m0,m1,m2=moments()[:3]
    two=(m0*g*g+2*m1*g*f+m2*f*f,2*f*(m0*g+m1*f),m0*f*f)
    one=(m0*g+m1*f,m0*f,A(0))
    def coeff(scale,power,shift,poly):
        return tuple(scale*x for x in head_curve(h,power,shift,poly))
    return ((coeff(Hq,1,0,two),coeff(Bq,1,1,two)),
            (coeff(Hq*Hr,2,0,one),coeff(Hq*Br+Bq*Hr,2,1,one),coeff(Bq*Br,2,2,one)))


def budget(curves,cap,weights):
    return min(sum(w*(p[0]+cap*(p[1]+cap*p[2])) for w,p in zip(weights,row))
               for row in curves)


def band(a,b,z,y,l,r,anchor,max_k,widths,cutoffs):
    rise,fall=widths
    assert l<r<=b-2*y and min(z,l)>4 and y-rise>max(cutoffs)
    ps=[bulk(a,b,l,y,Q(0),rise,ell,r) for ell in (a,b)]
    frac=A(anchor-a)/A(b-a) if b>a else A(0)
    mid=(1-frac)*ps[0]+frac*ps[1]
    # Dropping q from the inverse modulus is conditioning a nonnegative upper
    # polynomial at I_q=0. All r,s already exceed the largest sieve prime.
    corr=1/(1-1/(A(l).exp()-1))
    decay=3*A(anchor)*(-A(anchor)/2).exp()/2
    options=[]
    for w in cutoffs:
        main=float(mid*ratio(z,w,b)*(corr if w>l else 1))
        cut=int(w*GRID)
        for h in HEADS:
            ug,_,cnt=table(cut,h,max_k)
            actual,_=raw_support(cut,h,max_k,b)
            vals=features(l,r,y,b,rise,fall,h)
            curves=[[tuple(float(v) for v in p) for p in row] for row in vals]
            unit=float(decay*inv_volume(int(z*GRID),h))
            # A cheap proxy locates caps, then every finalist is evaluated with
            # the full directed support moments and exact Arb ordinates.
            def score(k):
                n=actual[k]
                weights=(n,1.2*sqrt(n),1+k/GRID/4)
                return main*(1+ug[k]/S)+unit*budget(curves,k/GRID,weights)
            k=min(range(0,max_k+1,4),key=score)
            options.append((score(k),cut,h,k))
    candidates=[]
    for _,cut,h,k0 in sorted(options)[:5]:
        w=Q(cut,GRID)
        ug,_,_=table(cut,h,max_k)
        actual,_=raw_support(cut,h,max_k,b)
        vals=features(l,r,y,b,rise,fall,h)
        corrw=ratio(z,w,b)*(corr if w>l else 1)
        unit=inv_volume(int(z*GRID),h)
        for k in range(max(0,k0-24),min(max_k,k0+24)+1,2):
            n=actual[k]
            v1,v2=small_sums(cut,h,max_k,n)
            charge=unit*budget(vals,A(k)/GRID,(n,v1,v2))
            factor=corrw*(1+A(ug[k])/S)
            candidates.append((float(factor*mid+decay*charge),factor,charge,(w,h,k)))
    _,factor,charge,pars=min(candidates,key=lambda x:x[0])
    tiny=6*inv_volume(int(z*GRID))*A(2*pars[0]).exp()
    ends=[(factor*p,3*A(ell)*(-A(ell)/2).exp()*charge/2,tiny*A(ell)*(-2*A(ell)).exp())
          for ell,p in zip((a,b),ps)]
    return ends,pars


def switched(a,b,z,y,anchor,max_k,step=Q(4),rise=Q(1,16),fall=Q(1)):
    l=z
    result=[[A(0)]*3 for _ in range(2)]
    witnesses=[]
    while l<b-2*y:
        r=min(l+step,b-2*y)
        if l<y<r:
            r=y
        rho=A(2)/3 if l>=y else A(1)
        # Pure P8 tail range may extend above q. Every sieve stays below r,s.
        ws=[z+i for i in (0,2,4,6) if z+i<y-rise]
        charges,param=band(a,b,z,y,l,r,anchor,max_k,(rise,fall),ws)
        for i,row in enumerate(charges):
            for j,val in enumerate(row):
                result[i][j]+=rho*val
        witnesses.append((l,r,param))
        l=r
    return result,witnesses
