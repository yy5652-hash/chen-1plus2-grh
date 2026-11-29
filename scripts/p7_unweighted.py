"""The P6 sharp-prime inequality with improved support counts, without smoothing."""
import sys
from p6_chen import q_plus
from p7_cover import (R,G,PI,V,DEF,Row,auxiliary,k,unit,masses,support_budget)

# Replace only the support count and calibrate the ordinary GRH coefficient.
def check(endpoint,row,panels=512):
    L=R(endpoint)
    a,b,t1,t2,t3,ell,rho=row.values()
    assert R(row.slope)==0 and R(row.rise)==0
    # Same local-product, level and prime-mass checks. The quadratic estimates
    # are unnecessary here; a reference coarse block tests the common inputs.
    auxiliary(L,Row(row.a,row.b,row.t1,row.t2,row.t3,"1.4",".226"))
    B=b*L
    c0=1-2*b
    assert q_plus(B)<R(".64") and 1-a-b < 3*b
    assert 1/b+3/(b*b*L)+L*B**2*(-B/2).exp()/(8*PI)<R("3.45")
    assert (1+R("3.45")/L)/b < 4
    assert 1/(b-ell/L)+L**2*(-B/2).exp()/(4*PI*ell)+2*L*(-B).exp()/ell<4
    assert 4*((c0/a).log()+2*V)<6 and 1/(b*(b-ell/L))<12
    assert ell*((a+b)*L).exp()>1 and B/6>5
    for t in (t1,t2,t3):
        assert (R(".5")-t/k)*L>5
    q=q_plus(L)+(1/R(2).log()+1/L)*(-L/2).exp()
    O,c=masses(row)
    d1,bands=support_budget(L,row,panels,fold=False)
    d2=sum(mass for _,mass in bands)
    def h(t):
        return ((t/k-R(".5"))*L).exp()
    A=q*L**3/unit*(d1*h(t1)+d2*h(t2)/2)
    M=G/t3*(1+V)*ell.exp()*(1+R("2.45")/L)*(c+3*V+((c0/a).log()+2*V)*(4*V+6*ell/L))
    boxes=1+(1-a-2*b)*L/ell
    e1=(-B/6).exp()
    sw=boxes*L**2*ell.exp()/(3*unit)*(24*ell*L*e1+(24*ell).sqrt()/L*(
        14*h(t3)*(DEF/k).exp()+16*L**2*(-B/2).exp()+R("2.2")*L*e1)+4*L**2*(-a*L).exp())
    end=L**2/unit*(2*(-a*L).exp()+(-(1-b)*L).exp()+(-L).exp())
    return O,M,A,sw,end,O-M-A-sw-end


if __name__=="__main__":
    if len(sys.argv)>1:
        start,*nums=sys.argv[1:]
    else:
        start,nums="625",(".091257",".311557",".479213",".478607",".462377",".001813")
    result=check(start,Row(*nums,".1666667"))
    print("unweighted base",start,"O main AP switch elementary K",*(v.str(12) for v in result))
    if len(sys.argv)==1:
        assert result[-1]>R(".00229")
