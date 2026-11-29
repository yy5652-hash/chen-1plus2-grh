"""Moving scaled windows. Principal and spectral fees are uniform in the panel."""
from fractions import Fraction as Q
from functools import cache
from flint import arb as R
from p11_uniform_primes import discrepancy, scaled_excess
from p11_uniform_sieve import ball, ceil, S, FEE_EXTRA
@cache
def moments():
    # Integrate log(4+|t|)^j against |(3/2+it)(5/2+it)|^{-1} dt/(2 pi).
    n = 512
    acc = [R(0) for _ in range(3)]
    last = acc.copy()
    for i in range(1,n+1):
        r,l = R(i)/n,R(i-1)/n
        z = (4/r).log()
        den = 64*(1-r)**2
        dens = 16/(R.pi()*((den+9*l*l)*(den+25*l*l)).sqrt())
        nxt = [r,r*(z+1),r*(z*z+2*z+2)]
        acc = [v+dens*(b-a) for v,a,b in zip(acc,last,nxt)]
        last = nxt
    return tuple(acc)




@cache
def poisson(start, flat, top, end, lo):
    # The log-prime trapezoid is dilated by L/lo. Its L1 mass is
    # unchanged, its derivative bounds decrease. The prime-power estimates
    # below use only quantities uniform under this dilation.
    t,l,r,b=[ball(x*lo) for x in (start,flat,top,end)]
    w,h=l-t,b-r
    area=(r/l).log()-t/w*(l/t).log()+b/h*(b/r).log()
    masses=(1/l,1/l-1/r,1/r)
    vars=(2/(w*t),2/l**2,2*b/(h*r**2))
    grid=[R(0)]+[(R(17)/16)**j for j in range(-72,86)]
    heights=[area]+[area.min(sum(m.min(v/x) for v,m in zip(vars,masses))/x) for x in grid[1:]]
    opts=[]
    for a in map(ball,(Q(1),Q(5,4),Q(3,2),Q(2),Q(5,2),Q(3),Q(4))):
        mx=sum(vars)*(1+(a/grid[-1])**2)
        for ht,x in zip(heights,grid[1:]):
            mx=mx.max(ht*(a*a+x*x))
        s=a+R(1)/2
        # A direct Euler sum gives a much smaller bound than the integral
        # test commencing at 1. It bounds the modulus of the Euler logarithmic derivative.
        eu=R(0)
        for n in range(2,513):
            eu+=R(n).log()*R(n)**(-s)
        eu+=R(512)**(1-s)*(R(512).log()/(s-1)+1/(s-1)**2)
        eu/=sum((R(n)**(-s) for n in range(1,513)),R(0))
        c=((s+1)/(2*R.pi())).log()+1/s+1/(3*s**2)+2*eu
        slope=mx/(2*a)
        opts.append((slope*c.max(0),slope))
    g,f=min(opts,key=lambda q:float(q[0]+15*q[1]))
    assert t/2>R(25).log()
    powcost=((b/t).log()+discrepancy(t/2))/2
    for j in range(3,25):
        k=R(j)/2
        x=(t/j).max(R(2).log())
        powcost+=((-k*x).exp()+((1-k)*x).exp()/(k-1))/j
    powcost+=R(2)**(-R(25)/2)*(1+2/(R(25)/2-1))/(25*(1-1/R(2).sqrt()))
    return g+area*(-t/2).exp()/(1-(-2*t).exp())+powcost,f


def principal_band(lo,hi,left,right,start,flat):
    # The two independent ramp thresholds have uniform laws on [start,flat].
    # Integrate left Riemann sums in each threshold. Shifted, unequal lower
    # cuts have density log((s-T1)(s-T2)/(T1*T2))/s on s>=T1+T2.
    # Only the triangle of threshold pairs below the diagonal needs a second copy.
    a,b,lower,upper=map(ball,(left,right,start,flat))
    L=ball(hi)
    subdivisions=12
    mesh=64
    total=R(0)
    assert (1-a)/lower<R("3.6")
    coeff=[R(1),R(-1),R(0),R(0),R(0),R(0)]
    for m in range(1,5):
        coeff[m]-=1/(m*L)
        coeff[m+1]+=1/(m*L)
    for i in range(subdivisions):
        for j in range(i+1):
            t=lower+(upper-lower)*i/subdivisions
            v=lower+(upper-lower)*j/subdivisions
            def integ(x):
                w=1-x
                if w<=t+v:
                    return R(0)
                if not w>t+v:
                    return (((w-t)*(w-v)/(t*v)).log()/w).max(0)
                # tangent at w: valid as long as kernel increasing and concave
                k=((w-t)*(w-v)/(t*v)).log()/w
                slope=(1/(w-t)+1/(w-v)-k)/w
                assert slope>0
                # integrate positive part of tangent at w-y/L under F_b(y)
                d=k*L/slope
                return 6*sum(c*(k/n+slope/L*(-n*d).expm1()/n**2) for n,c in enumerate(coeff,2))
            # The true smoothed continuum kernel decreases in x; a step
            # majorant therefore only needs tangent bounds at its left ends.
            part=R(0)
            for s in range(mesh):
                x=a+(b-a)*s/mesh
                y=a+(b-a)*(s+1)/mesh
                part+=integ(x)*(y/x).log()
            part+=discrepancy(a*ball(lo))*integ(a)
            total+=(1 if i==j else 2)*part
    tmin=lower*ball(lo)
    ld=scaled_excess(lower,ball(lo),ball(hi))
    dub=ld/ball(lo)
    span=((1-a-lower)/lower).log().max(0)
    qmass=(b/a).log()+discrepancy(a*ball(lo))
    assert tmin>4
    return total/subdivisions**2+6*R(4)/27*ld*(2*span+dub)*qmass


def norm_coeff(l,r,lo):
    l,r,L=map(ball,(l,r,lo))
    delta=discrepancy(l*L)
    mass=(r/l).log()+delta
    c=(l+r)/2
    # Companion integral in both pair orientations; odd integers in a
    # single reduced class modulo odd m have spacing at least 2m.
    comp=2/L*(1/c+2*(1/l-1/c)*(-(r-c)*L/2).exp())+delta/2
    return mass.sqrt(),(mass/2).min(comp).sqrt()


class SwitchPrice:
    def __init__(self,lo,hi,a,start,flat,bands,amount):
        self.terms=[]
        for l,r in bands:
            top=max(flat,1-l-start)
            end=top+Q(1,50)
            g,f=poisson(start,flat,top,end,lo)
            m0,m1,m2=moments()[:3]
            two=(m0*g*g+2*m1*g*f+m2*f*f,2*f*(m0*g+m1*f),m0*f*f)
            one=(m0*g+m1*f,m0*f,R(0))
            H,B=norm_coeff(l,r,lo)
            Hr,Br=norm_coeff(start,end,lo)
            self.terms.append((ball(l),ball(r),ball(end),H,B,Hr,Br,two,one))
        self.amount=amount

    def prepare(self,lo,hi,grid):
        # Each band has two independent Cauchy bounds, each valid on all
        # conductors. Their minimum may be taken after summing a folded head.
        arrays=[]
        for l,r,top,H,B,Hr,Br,two,one in self.terms:
            ticks=[]
            for i in range(grid//2+1):
                x=R(i)/grid
                q=H+x/l*(-l*lo/2).exp()
                first=((R(1)/2-x,q),((1-r-x)/2,B))
                second=((R(1)/2-x,q*Hr),((1-r-x)/2,B*Hr),
                        ((1-top-x)/2,q*Br),((1-top-r)/2,B*Br))
                opts=[]
                for terms,co in ((first,two),(second,one)):
                    cs=[R(0)]*3
                    degree=3 if co is two else 2
                    for power,fac in terms:
                        endpoint=lo if power*lo>=degree else hi
                        exp_at=lo if power>0 else hi
                        factor=6/self.amount*endpoint*(-power*exp_at).exp()*fac
                        m=x*endpoint
                        cs[0]+=factor*(co[0]+m*(co[1]+m*co[2]))
                        cs[1]+=factor*(co[1]+2*m*co[2])
                        cs[2]+=factor*co[2]
                    opts.append(tuple(ceil(v*S*FEE_EXTRA) for v in cs))
                ticks.append(opts)
            arrays.append(ticks)
        scale=1<<20
        divisor=scale*FEE_EXTRA
        def option(gap,m,j,second,inv):
            a,b,c=[ceil(x*scale) if isinstance(x,R) else x*scale for x in (m,j,second)]
            accum=[divisor-1+gap*divisor]*(grid//2+1)
            for ticks in arrays:
                for i,((u,v,w),(y,z,_)) in enumerate(ticks):
                    accum[i]+=min(a*u+b*v+c*w,a*y+b*z)
            return [k//divisor for k in accum]
        def calc(h,head):
            return option(0,1<<h,(1<<h)*head,(1<<h)*head**2,1)
        calc.option=option
        return calc
