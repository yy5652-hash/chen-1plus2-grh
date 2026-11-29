"""Independent arithmetic checks of Global_1_2.pdf, pp. 9-12 (distinct bridge proof)."""
from fractions import Fraction as Q
from math import isqrt, prod

from flint import arb, ctx
from p3_primes import A, Z, up

ctx.prec=320
Y=Q('15.1875')
ZLOG=Q('4.0625')
T0=Y-Q('.1')
B=43
COEFF=(Q(1),-Q(44,43),Q(1,86),Q(1,258),Q(1,516),Q(1,172))
TABLE=[
 ('4.0625','.227245181','.227738204'),('5','.209422322','.209582765'),
 ('6','.188043988','.188084766'),('7','.164010930','.164019106'),
 ('8','.136995097','.136996271'),('9','.106600445','.106600548'),
 ('10','.072543668','.072543673'),('11','.035847493','.035847494'),
 ('12','.005256965','.005256966'),('12.625','0','0')]


def table_entry(u):
    d=B-2*Y-u
    assert 0<=d/Y<Q('.57')
    if d==0:
        return Z
    # Moments of ((d-w)/Y)^n, integrated against each exp(-kw).
    # Use 32/33 terms, independently tightening the printed 8/9-term brackets.
    moment=[]
    for k,c in enumerate(COEFF,2):
        vals=[(1-(-k*A(d)).exp())/k]
        for n in range(1,34):
            vals.append((A((d/Y)**n)-n*vals[-1]/A(Y))/k)
        moment.append((A(c),vals))
    p=Z
    alpha=Q(0)
    for n in range(1,34):
        alpha=Q((-1)**(n-1),n)-alpha/2
        p+=A(alpha)*sum(c*m[n] for c,m in moment)
        if n==32:
            lower=p
    return (A(Q(129,2)/Y)*lower).union(A(Q(129,2)/Y)*p)


def rho(t):
    return 3*A(t)/25*(-A(t)/2).exp()


def main():
    assert sum(COEFF)==0
    assert 0<-sum(k*c for k,c in enumerate(COEFF,2))<1
    assert 0<sum(c/k for k,c in enumerate(COEFF,2))<Q(1,6)
    assert Q(129,2)/(3*Y**3)<Q('.0062')
    g={}
    for raw,l,r in TABLE:
        u=Q(raw); g[u]=table_entry(u)
        assert g[u]>=A(l) and g[u]<=A(r),(u,g[u],l,r)
        print('g',raw,g[u].str(14))
    grid=list(g)
    chord=Z
    partial=Z
    for l,r in zip(grid,grid[1:]):
        h=r-l
        log_ratio=(A(r)/A(l)).log()
        chord+=g[l]*log_ratio+(g[r]-g[l])/A(h)*(A(h)-A(l)*log_ratio)
        chord+=A(Q('.0062')*h*h/8)*log_ratio
        partial+=rho(l)*(g[l]-g[r])
    assert chord<A('.16092312') and partial<A('.00520405')
    # Global p. 7, (2.6): the Euler-product tail in this representation
    # of B1 is negative.  Truncation therefore certifies its upper endpoint.
    primes=[n for n in range(2,10001) if all(n%j for j in range(2,isqrt(n)+1))]
    b1_upper=arb.const_euler()+sum((1-arb(1)/p).log()+arb(1)/p for p in primes)
    assert b1_upper<A('.26157')
    assert sum(arb(1)/p for p in primes if p<=53)-A(ZLOG).log()-A('.26157')>A('.01714')
    continuous=chord+partial-A('.01544')*g[ZLOG]
    assert continuous<A('.16261851')
    t=A(T0)
    pole=2+arb.const_euler()-(4*arb.pi()).log()
    assert pole+1/(2*(1-(-2*t).exp()))*(-3*t/2).exp()<A('.047')
    boundary=t*(-t/2).exp()/25
    derivative=1+sum(abs(c)*(k-1) for k,c in enumerate(COEFF,2))+Q(4,27)/T0
    second=sum(abs(c)/Q(2*k-1,2)*((k-1)*(k-2)+abs(3-2*k)/T0+2/(T0*T0))
               for k,c in enumerate(COEFF,2))
    constant=A('.047')*(-t/2).exp()/t*A(derivative+second)
    assert boundary<A('.00032') and constant<A('.0000086')
    qmass=(A(B-2*T0)/A(ZLOG)).log()+rho(B-2*T0)-A('.01544')
    hmass=(A(B-ZLOG-T0)/t).log()+2*rho(T0)
    fee=A(Q(3*B,2))*qmass*(2*boundary/(6*t)+boundary**2*A(Q(4,27))+
                                    constant*(2*hmass+boundary))
    ramps=A(Q(3*B,2))*qmass*A(Q('.1')/(6*T0*T0))
    assert fee<A('.00109390') and ramps<A('.00536802')
    sharp=continuous+fee
    total=sharp+ramps
    assert sharp<A('.163713') and total<A('.169081')
    densities=[Q(1,p-1) for p in (11,13,17,19,23,29,31,37,41,43,47,53)]
    upper=1-sum(densities)+sum(x*y for i,x in enumerate(densities) for y in densities[:i])
    multiplier=upper/prod(1-x for x in densities)
    assert multiplier<Q('1.028068')
    for k,v in [('B1',b1_upper),('chord',chord),('positive discrepancy',partial),('continuous',continuous),
                ('boundary',boundary),('constant',constant),('error',fee),('ramps',ramps),
                ('sharp',sharp),('unscaled',total),('multiplier',A(multiplier)),('principal',total*A(multiplier))]:
        print(k,'upper',up(v,10**14),'/10^14')


if __name__=='__main__':
    main()
