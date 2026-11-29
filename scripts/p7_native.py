"""P6 parameter/cutoff check, keeping the unweighted P6 scalar and error estimates."""
from flint import arb, ctx
from p6_chen import (a,b,t1,t2,t3,ell,k,v,unit,defect,base,constants,budget,
                     size_checks)

ctx.prec = 176
R = arb


def moment(s,T):
    ans=R(".43")
    prod=R(1)
    for j in range(1,6):
        prod*=s-7/T-(j-1)
        if (s-j)*T>R("8.1"):
            assert prod>0
            ans=ans.min((-R(7)).exp()+R(".43")*(1+2/T)**j/prod)
    return ans


def supports(L,panels):
    T=a*L
    result=R(0)
    for i in range(panels):
        u=a+(b-a)*i/panels
        w=a+(b-a)*(i+1)/panels
        result+=((w/u).log()+2*v)*moment((t2/k-w)/a,T)
    return moment(t1/(k*a),T),result


def native_margin(L,counts,xi):
    original=budget(L)[0]
    gain=R(0)
    for t,old,new,weight in zip((t1,t2),constants()[-2:],counts,(1,R(".5"))):
        h=((t/k-R(".5"))*L+defect/k).exp()
        gain+=weight*(old-new)*h
    original+=gain*R(".182")/unit*L**3
    # Split at xi*Y^(1/6), still above one throughout. Absorb the deleted
    # primes term in the small bound even after scaling by xi^2.
    assert xi>0 and xi<=1 and xi*(b*base/6).exp()>1
    assert (1/R(2).log())/(xi*(b*base*R(2)/3).exp()) < 1
    # Early dyads [R,2R), starting at the new split, as in P6.
    scalar=(1+(1-a-2*b)*L/ell)*L**2*ell.exp()/(3*unit)
    decay=(-b*L/6).exp()
    delta=24*ell*L*(1-xi**2)+(24*ell).sqrt()*R("2.2")*(1-1/xi)
    return original+scalar*decay*delta


def main():
    size_checks()
    xi=R(".2")
    print("old 256-panel K(827.47)",budget(R("827.47"))[0].str(13))
    for endpoint,panels,floor in (("827.4695",256,".000000114"),("827.313",8192,".00000202")):
        lo=R(endpoint)
        counts=supports(lo,panels)
        value=native_margin(lo,counts,xi)
        print("native lower endpoint, panels, medium support, K",endpoint,panels,
              counts[1].str(13),value.str(12))
        assert value>R(floor)
    # Frozen .182 input cannot be obtained by the P6 q_plus comparison here.
    # Its first four positive terms alone are decreasing throughout L>0.
    Z=R("765.90")
    truncated=R(".165")+R("12.683")/Z+R("254.980")/Z**2+R("2607.854")/Z**3
    assert truncated>R(".182")
    print("native progression coefficient floor at 765.90",truncated.str(14))
    # Even granting the disputed side conditions: f(s)<=1 and a>b/5>.06.
    # At L=43 the unavoidable square charge exceeds the positive sieve term.
    gap=R(50)/3-2*43**2*(-R(43)/8).exp()/unit
    assert gap < -6
    print("native formal K(43) upper bound",gap.str(12))
    # AM-GM for the small and inverse-conductor terms, then minimization in ell.
    factor=R(5)/24/unit*(R(24**2)*R("2.2")**2/4*3*R(1).exp())**(R(1)/3)
    for x in (43,320):
        L=R(x)
        charge=factor*L**(R(10)/3)*(-L/18).exp()
        assert charge>R(50)/3
        print("unavoidable native switch budget at",x,charge.str(12))


if __name__=="__main__":
    main()
