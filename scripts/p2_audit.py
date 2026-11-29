"""Run the independent half-upper certificate. NumPy selects witnesses only."""
from argparse import ArgumentParser
from bisect import bisect_right
from collections import defaultdict, Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from math import log
import hashlib
import os
import numpy as np
from flint import arb
from p2_inputs import A,S,ceiling,cells,ex,exp_floor,PrimeTable
from p2_sieve import Rosser,Folded

SLOPE = Q('0.254602')
OFFSET = Q('-0.29718')
POLE = Q(7,12)
OUT = 10**18


def constants():
    alphas = (A(3)/2,A(17).sqrt()/2,A(5)/2)
    weights = (Q(1,4),Q(1,2),Q(1,4))
    slope,intercept,pole = A(0),A(0),A(0)
    q = A(59)
    for alpha,w in zip(alphas,weights):
        s = alpha+A(1)/2
        twist = q**(-s)*(q.log()*(1+1/(s-1))+1/(s-1)**2) + q.log()/((q-1)*(q**s-1))
        slope += A(w)/(2*alpha)
        intercept += A(w)/alpha*((s.digamma()-(2*arb.pi()).log())/2+twist)
        pole += A(w)/alpha*(1/s+1/(s-1))
    assert slope < A(SLOPE) and intercept < A(OFFSET) and pole.contains(A(POLE))
    # Printed scalar coefficients at the unshifted test point, PDF (16), (30).
    alpha=A(193)/100
    s=alpha+A(1)/2
    harmonic=sum(A(i).log()/A(i)**s for i in range(2,7))
    harmonic+=A(6)**(1-s)*(A(6).log()/(s-1)+1/(s-1)**2)
    denominator=sum(A(i)**(-s) for i in range(1,7))+A(7)**(1-s)/(s-1)
    arch=((s+1)/A("6.28")).log()/2-1/(2*(s+1))
    assert harmonic/denominator<A(".324") and arch<A("-.448")
    assert (A(".324")-A(".448"))/alpha<-A(1)/16
    assert (s/(2*arb.pi())).log()/2-1/(4*s)<-A(23)/40
    assert (1/s+1/(s-1))/alpha<A(3)/5
    assert A(".5375")*A(5).log()+A("5.3879")<A("6.254")
    a=A("42.83")
    assert 800*(3*a*a+30*a+50)<a*(a/2).exp()
    assert arb.pi()*8>25 and exp_floor(Q(65,16))==58
    assert 1+17000*ex(-Q("42.83"))+15000*ex(-2*Q("42.83"))+2*ex(-3*Q("42.83"))<2
    assert A(3)/A(2).log()/4<2
    assert A(SLOPE)*A(Q(65,16))+A(OFFSET)>0
    assert A(".5375")*A(Q(65,16))-A("1.0355")>0
    print('twist kernel slope, intercept, pole:',slope.str(15),intercept.str(15),pole.str(15),flush=True)


@dataclass
class Row:
    main: arb
    mass: arb
    moment: arb
    primes: int
    head: int
    loglevel: arb


def finite_rows(primes):
    """Exact head; 0th or 2nd Bonferroni polynomial on a selectable following block."""
    rows = []
    head_volume,log_head = A(1),A(0)
    for k in range(min(len(primes),15)+1):
        gsum,pairs,rsum,rsq,rg = (A(0) for _ in range(5))
        log_r,log_rg,log_rr = (A(0) for _ in range(3))
        for m in range(k,len(primes)+1):
            if m>k:
                p=primes[m-1]
                g=A(1)/(p-1)
                r=1-g
                pairs += g*gsum
                gsum += g
                rsum += r
                rsq += r*r
                rg += r*g
                lr = r*A(p).log()
                log_r += lr
                log_rg += lr*g
                log_rr += lr*r
            if not gsum < 1:
                break
            # A sparse menu is sufficient for larger cutoffs. Every row is a valid witness.
            if m > 60 and m%max(2,m//15):
                continue
            principal = 1-gsum+pairs
            outer_mass = principal+(1-gsum)*rsum+rg+(rsum*rsum-rsq)/2
            outer_log = (1-gsum+rsum)*log_r+log_rg-log_rr
            scale = (1<<k)*head_volume
            level = log_head+(2*A(primes[m-1]).log() if m>k else 0)
            rows.append(Row(head_volume*principal,scale*outer_mass,
                            scale*(outer_log+outer_mass*log_head/2),m,k,level))
        if k<len(primes):
            p=primes[k]
            head_volume *= A(p-2)/(p-1)
            log_head += A(p).log()
    return rows


def as_double(balls):
    return np.array([float(x) for x in balls])


class Witnesses:
    def __init__(self,table,h,z,sieve,beta,fold):
        self.h,self.z,self.table=h,z,table
        self.v=A(sieve.volume)/S
        self.gap=sieve.gaps[0].copy()
        self.support=sieve.count[0].copy()
        self.gf=np.array(self.gap,dtype=float)/float(S)
        self.lc=np.array([log(i) for i in self.support])
        self.k=np.arange(len(self.gap))
        self.qbin=cache(self.qbin)
        self.fold=fold
        if fold is not None:
            self.wc=fold.count[0].copy()
            self.wd=fold.degree[0].copy()
            self.fc_log=np.array([log(i)-log(fold.den) for i in self.wc])
            self.avg=np.array([j/i for i,j in zip(self.wc,self.wd)])*float(h)
        self.rows=[]
        if beta:
            end=bisect_right(table.small,exp_floor(z*h)) if z*h<10 else len(table.small)
            self.rows=finite_rows(table.small[:min(end,600)])
            self.fm=as_double([r.main/self.v for r in self.rows])
            self.fc=as_double([r.mass for r in self.rows])
            self.fd=as_double([r.moment for r in self.rows])
            self.fp=np.array([r.primes for r in self.rows])
            self.fl=as_double([r.loglevel for r in self.rows])

    def qbin(self,j):
        v=j*self.h
        n,m=self.table.bin(v-self.h,v)
        low=ex(v-self.h)
        return n,A(m)/S,1/(low-1)

    def certify(self,c):
        # Float comparisons only nominate choices; all accepted choices are checked below.
        h=self.h
        js=[j for j in range(c.z+1,c.y+1) if self.qbin(j)[0]]
        data=[self.qbin(j) for j in js]
        jv=np.array(js)[:,None]
        ell=jv*float(h)
        ng=np.array([log(n) for n,_,_ in data])[:,None]
        mg=as_double([m for _,m,_ in data])[:,None]
        pq=as_double([p for _,_,p in data])[:,None]
        a,b,vol=float(c.a),float(c.b),float(self.v)
        if c.beta:
            u=A(6)*ex(-c.a/2)/self.v
            extra=(2*A(c.b)**2+4)*ex(-c.a/2)
            slope,off,pole=A(SLOPE),A(OFFSET),A(POLE)
            e0=float(extra)
            base=float(SLOPE)*ell+float(OFFSET)+float(POLE)*pq+e0
            coef=base+float(SLOPE)*self.k*float(h)
        else:
            u=A(2)*ex(-c.a/2)/self.v
            slope=A('0.5375')
            off=A(c.b)/800-A('1.0355')
            pole=A('5.3879')
            base=float(slope)*ell+float(off)+float(pole)*pq
            coef=base+float(slope)*self.k*float(h)
        assert coef.min()>0
        logunit=log(6 if c.beta else 2)-a/2-log(vol)
        err=np.exp(np.clip(logunit+ng+self.lc,-740,680))*coef
        score=mg*(1+self.gf)+err
        cap=3*c.a//(5*h)
        mask=(jv+self.k)>cap
        score[mask]=np.inf
        selected=score.argmin(axis=1)
        best=score[np.arange(len(js)),selected]
        wf=np.zeros(len(js),dtype=bool)
        if self.fold is not None:
            grouped_err=np.exp(np.clip(logunit+ng+self.fc_log,-740,680))*(base+float(slope)*self.avg)
            chain=(1/4 if c.beta else 1)*len(self.fold.head)*b*np.exp(np.clip(logunit+ng-a/2,-740,680))
            grouped=mg*(1+self.gf)+grouped_err+chain
            grouped[mask]=np.inf
            fk=grouped.argmin(axis=1)
            fs=grouped[np.arange(len(js)),fk]
            wf=fs<best
            best=np.minimum(best,fs)
        if self.rows:
            nu=np.exp(np.clip(logunit+ng,-740,680))
            chains=float(ex(-c.a/2))*b/4
            alt=mg*self.fm+nu*(base*self.fc+float(SLOPE)*self.fd+
                               chains*self.fp*(self.fc+1))
            alt[ell+self.fl>2*a]=np.inf
            idx=alt.argmin(axis=1)
            use=alt[np.arange(len(js)),idx]<best
        else:
            use=np.zeros(len(js),dtype=bool)
        cost=A(0)
        uses=Counter()
        for i,(j,(n,m,p)) in enumerate(zip(js,data)):
            t=A(j*h)
            fixed=slope*t+off+pole*p
            if c.beta:
                fixed+=extra
            if use[i]:
                row=self.rows[int(idx[i])]
                assert t+row.loglevel < 2*A(c.a)
                chain=A(c.b)*row.primes*ex(-c.a/2)/4
                bound=m*row.main/self.v+u*n*((fixed+chain)*row.mass+slope*row.moment+chain)
                uses['head+Bonferroni']+=1
            elif wf[i]:
                k=int(fk[i])
                assert (j+k)*h<=3*c.a/5 and len(self.fold.head)<=16
                # Secondary character errors for the beta branch also pay removed head chains.
                chain=A(c.b)*len(self.fold.head)*ex(-c.a/2)*(A(1)/4 if c.beta else 1)
                char_fee=fixed+(chain if c.beta else 0)
                grouped=(char_fee*self.wc[k]+slope*A(h)*self.wd[k])/self.fold.den
                bound=m*(1+A(self.gap[k])/S)+u*n*(grouped+chain)
                uses['folded Rosser']+=1
            else:
                k=int(selected[i])
                assert 0<=k and (j+k)*h<=3*c.a/5
                bound=m*(1+A(self.gap[k])/S)+u*n*self.support[k]*(fixed+slope*A(k*h))
                uses['Rosser']+=1
            cost+=bound
        return Q(ceiling(cost*OUT/2),OUT),uses


def summary(label,data):
    if not data:
        return
    def show(metric):
        v,c=min(
            ((getattr(c,metric)-x,c) for c,x in data),key=lambda t:t[0])
        return f'{v} ({float(v):.15g}) [{c.a},{c.b}] run={c.run}'
    fails=[(c,x) for c,x in data if x>c.printed]
    print(label,'cells',len(data),'column failures',len(fails),'net failures',sum(x>=c.balance for c,x in data))
    print('  minimum printed minus rebuilt',show('printed'))
    print('  minimum conditional net',show('balance'))
    if fails:
        print('  first failures',[(str(c.a),str(c.b),float(c.printed-x)) for c,x in fails[:4]])


def main():
    ap=ArgumentParser()
    ap.add_argument('--runs',nargs='*',type=int)
    ap.add_argument('--sample',action='store_true',help='first cell of each selected run')
    ap.add_argument('--cells',action='store_true',help='print each rational certified upper bound on stdout')
    args=ap.parse_args()
    if not __debug__:
        raise SystemExit("Assertions must be enabled.")
    print("process nice value",os.getpriority(os.PRIO_PROCESS,0),flush=True)
    constants()
    cc=cells()
    if args.runs is not None:
        cc=[c for c in cc if c.run in args.runs]
    if args.sample:
        cc=[c for i,c in enumerate(cc) if i==0 or cc[i-1].run!=c.run]
    groups=defaultdict(list)
    for c in cc:
        groups[c.h].append(c)
    table=PrimeTable()
    results=[]
    uses=Counter()
    for h,group in groups.items():
        cap=max(3*c.a//(5*h)-c.z for c in group)
        sieve=Rosser(table,h,cap)
        ranges={beta:max((3*c.a//(5*h)-c.z for c in group if c.beta==beta and c.a<132),default=0)
                for beta in (True,False)}
        # For selected grids use the full local capacity, keeping array indices identical.
        folded={beta:Folded(table,h,cap,beta) for beta in ranges if ranges[beta]}
        prev=None
        for c in sorted(group,key=lambda c:(c.z,c.beta,c.a)):
            if prev!=(c.z,c.beta):
                sieve.advance(c.z)
                fold=folded.get(c.beta) if c.a<132 else None
                if fold is not None:
                    fold.advance(c.z)
                wit=Witnesses(table,h,c.z,sieve,c.beta,fold)
                prev=c.z,c.beta
            cost,hits=wit.certify(c)
            results.append((c,cost))
            uses.update(hits)
            if args.cells:
                print('CELL',c.run,c.a,c.b,cost,c.printed-cost,c.balance-cost,flush=True)
        print('finished grid',h,'cells',len(group),flush=True)
    results.sort(key=lambda t:t[0].a)
    for label,subset in [('ALL',results),('bridge',results[:1] if results and results[0][0].run==0 else []),
                         ('quadratic middle',[(c,x) for c,x in results if c.beta and c.run]),
                         ('linear',[(c,x) for c,x in results if not c.beta])]:
        summary(label,subset)
    print('selected bin bounds',dict(uses))
    serial=''.join(f'{c.a} {c.b} {x.numerator}/{x.denominator}\n' for c,x in results)
    print('SHA256 of sorted cell bounds',hashlib.sha256(serial.encode()).hexdigest())
    if any(x>c.printed or x>=c.balance for c,x in results):
        raise SystemExit(1)


if __name__=='__main__':
    main()
