"""Switched principal certificate. Only pinned parameters and logs are read as text."""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import lru_cache
from pathlib import Path
import argparse
import hashlib
import os
import re
import subprocess

from flint import arb
from p3_primes import A, Z, S, PrimeMeasure, Capacities, rosser_table, up, down

ROOT = Path(__file__).resolve().parent / 'public_src'
PIN = 'd5de7d8279fa276736c7413eae9557bd59670378'
DELTA = Q(1,1000)
RAMP = Q(1,100)
GRID = 10**14


def read_opts(command):
    opts = {}
    for segment in command.split('--')[1:]:
        key,*values = segment.split()
        opts[key] = tuple(map(Q,values))
    return opts


def get(opts,key,default):
    return opts.get(key,(Q(default),))[0]


@dataclass(frozen=True)
class Row:
    levels: tuple
    caps: tuple
    main: Q
    remainder: Q
    endpoint: Q
    name: str


@dataclass
class Cell:
    run: int
    a: Q
    b: Q
    opts: dict
    budget: Q
    rows: list

    def __post_init__(self):
        self.h = get(self.opts,'grid-step',Q(1,16) if self.a<60 else Q(1,8))
        self.z = (self.opts['z'][0]*self.a//self.h)*self.h
        self.y = (self.opts['y'][0]*self.a//self.h)*self.h
        self.beta = 'beta-weight' in self.opts
        self.ext = 0 if self.beta else DELTA
        self.J = int(get(self.opts,'prime-log-steps',0))
        self.mid = get(self.opts,'middle-ramp',RAMP)
        self.long = get(self.opts,'long-ramp',RAMP)
        self.top = self.b+self.ext
        end = min(self.y,self.top-2*self.y)
        assert self.z<end and self.z+3*self.y>self.b
        fine = self.h/get(self.opts,'mass-refine',1)
        self.separate = 'separate-levels' in self.opts
        pts = [self.z+f*(end-self.z) for f in self.opts.get('split',())]
        if self.separate:
            pts = [(x//fine)*fine for x in pts]
        pts = sorted({self.z,end,*[x for x in pts if self.z<x<end]})
        self.groups = [(l,r,False) for l,r in zip(pts,pts[1:])]
        if self.top>3*self.y:
            self.groups += [(self.y,(self.top-self.y)/2,True)]
        self.compl = get(self.opts,'complementary-ramp',0)
        assert self.z>=4 and self.y>14 and self.J in (0,4)
        assert self.compl>=0
        self.max_active = max(self.long,self.mid)
        for l,r,zero in self.groups:
            mid = (self.top-l)/2
            high = self.top-l-self.y
            width = min(self.compl,(mid-self.y)/2)
            assert self.y<mid<high and 0<=width<high-mid

    def state(self,level):
        k = level*self.a//self.h
        ratio = get(self.opts,'switch-ratio',3)
        assert ratio>=3
        j = min((k-1)//3,k//ratio)
        assert self.z<=j*self.h<self.y-self.max_active
        return int(j),int(k)


def number(line,field):
    return Q(re.search(re.escape(field)+r'(-?[\d.]+)',line)[1])


def cells():
    assert subprocess.check_output(['git','-C',str(ROOT),'rev-parse','HEAD'],text=True).strip()==PIN
    def pinned_text(path):
        return subprocess.check_output(['git','-C',str(ROOT),'cat-file','blob',
                                        PIN+':'+path],text=True)
    bridge_command = pinned_text('review/first_cell_command.txt').strip()
    commands = [bridge_command,*pinned_text('section-4/commands.txt').splitlines()]
    result = []
    start = Q('42.83')
    for run, cmd in enumerate(commands):
        path = f'section-4/runs/{run:03d}.log' if run else 'review/replay/000.log'
        lines = pinned_text(path).splitlines()
        assert lines[0] == '> '+cmd
        opts = read_opts(cmd)
        a,end = opts['cover']
        assert a==start and opts['width'][0]>0
        for line in lines[1:]:
            if line.startswith('['):
                b = min(a+opts['width'][0],end)
                assert a<b and a==start
                ab = re.match(r'\[([\d.]+),([\d.]+)\]',line)
                assert (Q(ab[1]),Q(ab[2]))==(round(a,3),round(b,3))
                cell = Cell(run,a,b,opts,number(line,'switch budget='),[])
                assert cell.z==number(line,'logz=') and cell.y==number(line,'logy=')
                result.append(cell)
                start=a=b
            elif line.startswith('  theta='):
                items = dict(re.findall(r'([\w]+)(?:<=|=)([^ ]+)',line))
                name = items['theta']
                levels = tuple(map(Q,items.get('levels',name).split(',')))
                caplogs = tuple(map(Q,items['cutoff'].split(',')))
                assert len(caplogs)==len(levels)
                states = tuple(cell.state(v) for v in levels)
                assert all(v in opts['theta'] for v in levels)
                assert tuple(round(j*cell.h,4) for j,k in states)==caplogs
                if name=='mixed':
                    assert cell.separate and len(levels)==len(cell.groups)
                else:
                    assert len(levels)==1
                cell.rows.append(Row(levels,states,Q(items['main']),Q(items['remainder']),
                                     Q(items['endpoint']),name))
        assert a==end
    assert start==4600 and len(result)==2020 and all(c.rows for c in result)
    return result


def profiles(c):
    # (scale factor for the sum, additive log cutoff, polynomial in exp(-w)).
    if c.beta:
        coeff = {2:Q(1),3:Q(-1)}
        for j in range(1,c.J+1):
            term=1/(c.b*j)
            coeff[j+2] = coeff.get(j+2,0)-term
            coeff[j+3] = coeff.get(j+3,0)+term
        assert sum(1/Q(j) for j in range(1,c.J+1))<c.b
        return [(arb(1),Z,tuple((k,A(v)) for k,v in sorted(coeff.items())))]
    tick = A(Q(down(arb(2).log(),10**28),10**28)/c.b)
    assert 1-c.J*tick>0
    out=[]
    for i in range(c.J+1):
        scale = Q(1)-Q(1,2**i) if i else Q(1)
        coeff = tick if i else 1-c.J*tick
        out.append((coeff*A(scale*scale)*(2*A(DELTA)).exp(),
                    A(DELTA)+A(scale).log(),((2,arb(1)),)))
    return out


def pair_mass(V,T,error,coeff,beta):
    """Positive kernel against two harmonic measures, including all diagonals."""
    D = V-2*T
    if D <= 0:
        return Z
    # If the Arb ball straddles zero, moving V right is a proved relaxation.
    if not D>0:
        V = V.upper()+A(Q(1,10**30))
        D = V-2*T
    assert D>0 and V < 7*T/2
    ratio = (V-T)/T
    logterm = ratio.log()
    H = 2*logterm/V
    deriv = 2*(V/(V-T)-logterm)/(V*V)
    assert deriv>0
    # Exact exponential moments of F on [0,D]. Integrate the tangent
    # to the concave H at V, over 0<=w<=D only.
    e = (-D).exp()
    power = e**(coeff[0][0]-1)
    area = first = Z
    for n,(k,alpha) in enumerate(coeff,coeff[0][0]):
        assert k==n
        power *= e
        area += alpha*(1-power)/k
        first += alpha*((1-power)/(k*k)-D*power/k)
    peak = A(Q(4,27)).min(D) if beta else arb(1)
    return (H*area-deriv*first + peak*error*(2*logterm+error)).max(Z)


class Charges:
    def __init__(self,cell,measure,gaps):
        self.c,self.m,self.gaps = cell,measure,gaps
        self.terms=profiles(cell)
        self.charge_cache = {}
        self.group_cache = {}
        self.norm = (6 if cell.beta else 2)*A(cell.b)

    def bulk(self, group):
        c, m = self.c, self.m
        l,r,zero = group
        T0 = c.y
        low = T0 if zero else l
        high = c.top/3 if zero else r
        if high<=low:
            return Z,{}
        cuts = {j*c.h for row in c.rows for j,_ in row.caps}
        # Fixed grid in the first log, independent of both authors' mass grids.
        step = max(Q(1,40), c.b/2000)
        nodes={low,high,*[t for t in cuts|{Q(19)} if low<t<high]}
        nodes.update(i*step for i in range(int(low//step)+1,int(high//step)+1) if i*step<high)
        nodes=sorted(nodes)
        total=Z
        running=Z
        at_cut={t:Z for t in cuts if t<=low}
        def level_mass(x,t):
            err=m.uniform_error(t,max(t,c.top-x-t))
            ans=Z
            for coeff,shift,poly in self.terms:
                v=A(c.b-x)+shift
                ans+=coeff*pair_mass(v,A(t),err,poly,c.beta)
            return ans
        # Round each pointwise majorant up, then take suffix maxima on the
        # analytic leg. Abel summation now needs just one prefix-discrepancy fee,
        # even if two neighbouring numerical majorants happen to cross.
        segments=[]
        monotone=0
        for x,y in reversed(list(zip(nodes,nodes[1:]))):
            t=max(T0,x) if zero else T0
            mass=m.mass(x,y)[1] if x<19 else (A(y)/A(x)).log()
            cost=0
            if mass>0:
                cost=up(level_mass(x,t))
                if x>=19:
                    monotone=max(monotone,cost)
                    cost=monotone
                    if x==low or x==19:
                        mass+=m.uniform_error(x,high)
            segments.append((x,y,mass,cost))
        for x,y,mass,cost in reversed(segments):
            if cost:
                amount=A(Q(cost,S))*mass
                total+=amount
                if not zero:
                    inv=(-A(x)).exp()
                    running+=amount*inv/(1-2*inv)
            if y in cuts:
                at_cut[y]=running
        at_cut.update({t:running for t in cuts if t>=high})
        assert all(t in at_cut for t in cuts)
        return total,at_cut

    def extra(self,group,double):
        """Upper all optional smoothings, including both lower strips at Y."""
        c,m=self.c,self.m
        l,r,zero=group
        T=(c.top-l)/2
        U=c.top-l-c.y
        trans=min(c.compl,(T-c.y)/2)
        # A zero-medium tapered first prime extends through T+trans.
        qhi=r+trans if zero else r
        qmass=m.mass(l,qhi)[1]
        short=Q(1,6) if zero else Q(1,4)
        expansion=(2*A(c.ext)).exp()
        def strip(v,width,left,other_lo,other_hi):
            # Bound the weighted strip times the other (prime) variable.
            # On its i-th layer the indicator covers a nested interval.
            a,b=(v-width,v) if left else (v,v+width)
            dmax=c.top-l-a-other_lo
            if dmax<=0:
                return Z
            dmin=max(Q(0),c.a+c.ext-qhi-b-other_hi)
            if dmin>=dmax:
                return Z
            count=12
            harmonic=sum(m.mass(v-width*i/count,v)[1] if left else
                         m.mass(v,v+width*i/count)[1] for i in range(1,count+1))/count
            # Use undiscounted kernels on the extra strips, and both
            # product endpoints to restrict their attainable argument.
            dl,dr=A(dmin),A(dmax)
            moment=( (-2*dl).exp()-(-2*dr).exp() )/2
            peak=arb(1)
            if c.beta:
                moment-=( (-3*dl).exp()-(-3*dr).exp() )/3
                peak=A(Q(4,27)).min(dr)
            peak=peak.min((-2*dl).exp())
            disc=m.uniform_error(other_lo,max(other_lo,c.top-l-a))
            return harmonic*(moment/A(other_lo)+peak*disc)
        # First remove middle extras, keeping the full last support. With
        # the middle now sharp at Y, the last ramp past U is empty.
        common=strip(c.y,c.long,True,c.y,T+trans)*A(short)
        if double:
            common+=A(short)*strip(c.y,c.mid,True,c.y-c.long,T+(trans or c.long))
            common+=A(Q(1,2))*strip(c.y,c.mid,True,T if trans else T-c.long,U+c.long)
        if not trans:
            common+=A(short)*strip(T,c.long,False,c.y,T)
            common+=A(Q(1,2))*strip(T,c.long,True,c.y,T)
            if double:
                common+=A(short)*strip(T,c.mid,False,c.y-c.long,T+c.long)
                common+=A(Q(1,2))*strip(T,c.mid,False,T-c.long,U+c.long)
        return self.norm*expansion*qmass*common

    def principal(self,row):
        c=self.c
        double=('double-smooth' in c.opts or 'hybrid-spacings' in c.opts)
        total=Z
        for i,g in enumerate(c.groups):
            st=row.caps[i] if len(row.caps)>1 else row.caps[0]
            key=(g,st,double)
            if key not in self.charge_cache:
                mode=(g,double)
                if mode not in self.group_cache:
                    base,local=self.bulk(g)
                    self.group_cache[mode]=base,local,self.extra(g,double)
                base,local,extra=self.group_cache[mode]
                j,k=st
                cut=j*c.h
                weight=Q(1,2) if g[2] else Q(1,4)
                local_term=Z if g[2] else local[cut]
                inv=(-A(c.z)).exp()
                extra_factor=1+inv/(1-2*inv) if cut>c.z and not g[2] else arb(1)
                raw=self.norm*A(weight)*(base+local_term)+extra*extra_factor
                self.charge_cache[key]=raw*self.m.ratio(c.z,cut,c.b)*self.gaps[st]
            total+=self.charge_cache[key]
        return up(total,GRID)


def audit(selected,show):
    measure=PrimeMeasure()
    print('finite harmonic spread upper',up(measure.finite_spread,10**12),'/10^12',flush=True)
    needed={}
    for c in selected:
        d=needed.setdefault(c.h,Capacities())
        for row in c.rows:
            for j,k in row.caps:
                d.setdefault(j,set()).add(k)
    gaps={h:rosser_table(measure,h,d) for h,d in needed.items()}
    results=[]
    for index,c in enumerate(selected):
        evaluator=Charges(c,measure,gaps[c.h])
        for row in c.rows:
            value=Q(evaluator.principal(row),GRID)
            margin=c.budget-row.remainder-row.endpoint-value
            results.append((c.a,c.b,row.name,value,row.main-value,margin))
        if show or (len(results)>len(c.rows) and index%200==0):
            a,b,name,v,slack,margin=max(results[-len(c.rows):], key=lambda x:x[-1])
            print('cell',a,b,name,'main upper',v,'printed minus upper',slack,'net lower',margin,flush=True)
    return results


def report(records, dump=False):
    from itertools import groupby
    minima=[]
    for key,rows in groupby(records,lambda v:v[:2]):
        vals=list(rows)
        minima.append(max(vals,key=lambda r:r[-1]))
    def decimal(q):
        scaled=q*GRID
        assert scaled.denominator==1
        return f'{scaled.numerator // GRID}.{scaled.numerator % GRID:014d}' 
    for tag,vals in [('bridge',[r for r in minima if r[0]<43]),
                     ('quadratic',[r for r in minima if 43<=r[0]<106]),
                     ('linear',[r for r in minima if 106<=r[0]]),('all',minima)]:
        if vals:
            row=min(vals,key=lambda r:r[-1])
            print(tag,'cells',len(vals),'failures',sum(v[-1]<=0 for v in vals),
                  'min margin',row,'decimal',decimal(row[-1]))
    digest=hashlib.sha256()
    for record in records:
        line=' '.join(map(str,record))
        digest.update((line+'\n').encode('ascii'))
        if dump:
            print('row',line)
    print('transcript sha256',digest.hexdigest())
    weakest=min(records,key=lambda r:r[-2])
    print('rows',len(records),'exceeding printed main',sum(v[-2]<0 for v in records),
          'weakest comparison',weakest)
    if any(v[-1]<=0 for v in minima):
        print('nonpositive cells',[(str(v[0]),str(v[1])) for v in minima if v[-1]<=0])
    if weakest[-2]<0 or any(v[-1]<=0 for v in minima):
        raise SystemExit('Certificate comparison failed')
    return minima


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--runs',type=int,nargs='+')
    p.add_argument('--first',action='store_true')
    p.add_argument('--show',action='store_true')
    p.add_argument('--rows',action='store_true',help='print every exact certificate row')
    args=p.parse_args()
    all_cells=cells()
    active=[c for c in all_cells if args.runs is None or c.run in args.runs]
    if args.first:
        active=[c for c in active if not any(x.run==c.run for x in active[:active.index(c)])]
    print('cells',len(active),'niceness',os.getpriority(os.PRIO_PROCESS,0),flush=True)
    rows=audit(active,args.show)
    if not args.runs and not args.first:
        assert len(rows)==10680
    report(rows,args.rows)
