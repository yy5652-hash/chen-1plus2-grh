"""Ordinary lower Rosser certificate. Read certificate parameters and comparison rows as text."""
from array import array
from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from hashlib import sha256
from itertools import compress
from math import comb, isqrt, prod
from pathlib import Path
import re
import sys

from flint import arb, ctx, fmpq

ctx.prec = 224
BASE = Path(__file__).resolve().parent / 'public_src'
ONE = arb(1)
ZERO = arb(0)
SCALE = 1 << 120
DISPLAY = 10**18


def ball(x):
    if isinstance(x, Q):
        return arb(fmpq(x.numerator, x.denominator))
    return arb(x)


def floor_exact(x):
    n = x.floor().unique_fmpz()
    assert n is not None
    return int(n)


def down(x):
    return floor_exact((x * DISPLAY).lower())


def decimal(n):
    return ('-' if n < 0 else '') + f'{abs(n) // DISPLAY}.{abs(n) % DISPLAY:018}'


@dataclass(frozen=True)
class Cell:
    a: Q
    b: Q
    h: Q
    z: int
    k: int
    capacity: int
    beta: bool
    fold: int
    printed: Q
    others: Q
    run: int


def read_cells():
    inputs = sha256()
    def read(path):
        data = (BASE / path).read_bytes()
        inputs.update(path.encode()+b'\0'+sha256(data).digest())
        return data.decode().splitlines()
    commands = read('section-4/commands.txt')
    assert len(commands) == 104
    here = Q('42.83')
    result = []
    for index in range(105):
        lines = read('review/replay/000.log' if index == 0 else f'section-4/runs/{index:03}.log')
        cmd = lines[0].removeprefix('> ')
        if index:
            assert cmd == commands[index - 1]
        tokens = cmd.split()
        def value(name, default=None):
            return tokens[tokens.index(name) + 1] if name in tokens else default
        left, stop = map(Q, tokens[tokens.index('--cover')+1:tokens.index('--cover')+3])
        width, rate = Q(value('--width')), Q(value('--z'))
        rows = [i for i, s in enumerate(lines) if s.startswith('[')]
        assert left == here and len(rows) == -((left - stop) // width)
        if index == 0:
            assert (left, stop, width, rate, value('--ordinary-fold')) == (
                Q('42.83'), 43, Q('.17'), Q('.096'), '47')
        def field(s, key):
            return Q(re.search(re.escape(key) + r'\s*(-?[0-9.]+)', s)[1])
        for i, start in enumerate(rows):
            a, b = left + i*width, min(stop, left + (i+1)*width)
            h = Q(value('--grid-step', Q(1, 16) if a < 60 else Q(1, 8)))
            z, cap = rate*a // h, Q(value('--ordinary-level', '.54'))*a // h
            k = int(field(lines[start], 'K_-='))
            assert a == here and a < b and z*h == field(lines[start], 'logz=')
            assert 0 < z <= k <= cap and cap*h <= 3*a/5
            assert int(value('--exact-log','18')) == 18 or z*h <= 18
            beta = '--beta-weight' in tokens
            fold = int(value('--ordinary-fold', '0')) if beta else 0
            lower = field(lines[start], 'lower=')
            ordinary_cost = sum(field(lines[start], key) for key in ('half-upper=', 'squares=', 'end='))
            nextrow = rows[i+1] if i+1 < len(rows) else len(lines)
            switch = min(sum(field(s, key) for key in ('main<=', 'remainder<=', 'endpoint<='))
                         for s in lines[start+1:nextrow] if s.startswith('  theta='))
            result.append(Cell(a, b, h, z, k, cap, beta, fold, lower, ordinary_cost+switch, index))
            here = b
    assert len(result) == 2020 and here == 4600
    assert inputs.hexdigest() == '3c371af5d5775bfac2ff70741b4c0db44a651c72173bee3bbd427002c74b7a62'
    return result


class PrimeData:
    """Exact odd primes to exp(18); 1/16 log mesh for exact reciprocal sums beyond 8192."""
    def __init__(self):
        self.edges = [floor_exact((arb(j)/16).exp()) for j in range(18*16+1)]
        maxp = self.edges[-1]
        size = (maxp+1)//2
        flags = bytearray(b'\x01')*size
        flags[0] = 0
        for p in range(3, isqrt(maxp)+1, 2):
            if flags[p//2]:
                first = p*p//2
                flags[first::p] = bytes(1+(size-1-first)//p)
        self.primes = array('I', compress(range(1, 2*size, 2), flags))
        self.cuts = [bisect_right(self.primes, n) for n in self.edges]
        self.small = bisect_right(self.primes, 8192)
        self.sums = [0]
        for lo, hi in zip(self.cuts, self.cuts[1:]):
            s = sum((SCALE + p-2)//(p-1) for p in self.primes[max(lo,self.small):hi])
            self.sums.append(self.sums[-1]+s)

    def packets(self, h, j, paper):
        start, stop = (j-1)*h, j*h
        if start < 18:
            l, r = 16*start, 16*min(stop,18)
            assert l.denominator == r.denominator == 1
            l, r = int(l), int(r)
            lo, hi = self.cuts[l], self.cuts[r]
            small = self.primes[lo:min(self.small,hi)]
            if small:
                yield ('exact', small)
            lo = max(self.small, lo)
            if hi > lo:
                yield ('bound', (hi-lo, arb(self.sums[r]-self.sums[l])/SCALE, 1/arb(self.primes[lo]-1)))
        if stop > 18:
            u, v = ball(max(start,18)), ball(stop)
            eu, ev = (-u/2).exp(), (-v/2).exp()
            # Lee--Nosal, theorem 1.2(3) / corollary 1.3(5); 1/(8 pi) < 1/25.
            denom = arb(25) if paper else 8*arb.pi()
            harmonic_error = min((3*(u*eu+v*ev)).upper(),
                                 (u*eu+v*ev+(v-u)*(u+1)*eu).upper())/denom
            correction = 1/(u.exp()-1)
            mass = (v/u).log() + harmonic_error + correction
            theta_diff = v.exp()-u.exp() + (v*v/ev+u*u/eu)/denom
            count = floor_exact((theta_diff/u).upper())
            yield ('bound', (count, mass, correction))


def bin_data(item, depth, paper):
    mode, data = item
    if mode == 'exact':
        count = len(data)
        m = min(count, depth)
        elem = [ONE] + [ZERO]*m
        rejected = [ONE] + [ZERO]*m
        vol = ONE
        for i,p in enumerate(data,1):
            w = 1/arb(p-1)
            rejected[0] = vol
            for r in range(min(i,m),0,-1):
                elem[r] += w*elem[r-1]
                rejected[r] += w*rejected[r-1]
            vol *= 1-w
        return count, elem, elem if paper else rejected, vol.lower()
    count, mass, maxg = data
    m = min(count,depth)
    elem = [ONE]
    for r in range(1,m+1):
        elem.append(elem[-1]*mass/r)
    # -log(1-x) <= x + x^2/(2(1-x)), by its series.
    exponent = mass/(1-maxg) if paper else mass*(1+maxg/(2*(1-maxg)))
    vol = (-exponent).exp().lower()
    return count, elem, elem, vol


def prime_bins(primes,h,j,cap,paper):
    depth = cap//j+1
    items = [bin_data(item,depth,paper) for item in primes.packets(h,j,paper)]
    if not paper or len(items) <= 1:
        yield from items
        return
    # A bin straddling 8192 has a finite polynomial times a moment upper polynomial.
    assert len(items) == 2
    (n,p,_,s),(m,q,_,t) = items
    poly = [sum(p[i]*q[r-i] for i in range(max(0,r-len(q)+1),min(r+1,len(p))))
            for r in range(min(depth,n+m)+1)]
    yield n+m,poly,poly,(s*t).lower()


def rules(side, j, depth):
    """Simulate the alternating tests; give first rejection interval and admission threshold."""
    needed = 0
    for r in range(1,depth+1):
        used = (r-1)*j
        check = ((side+r-1) % 2 == 0)  # upper checks its first prime
        before = needed
        needed = max(before, used + (3*j+1 if check else j))
        yield r, needed, (before, needed) if check else (0,0)


def gap_and_count(gap, supp, capacity, j, data):
    count, elem, reject, vol = data
    new_gap = [r.copy() for r in gap]
    new_supp = [r.copy() for r in supp]
    for side in (0,1):
        for r, needed, (begin,end) in rules(side,j,len(elem)-1):
            for k in range(begin,min(end,capacity+1)):
                new_gap[side][k] += reject[r]
            if needed > capacity:
                continue
            choose = comb(count,r)
            g, c = gap[(side+r)%2], supp[(side+r)%2]
            for k in range(needed,capacity+1):
                old = k-r*j
                new_gap[side][k] += elem[r]*g[old]
                new_supp[side][k] += choose*c[old]
        new_gap[side] = [(v/vol).upper() for v in new_gap[side]]
    return new_gap, new_supp, vol, count


def block_seed(block, capacity):
    """Event sweep of exact signed subset sums. All masses share the integer denominator H."""
    den = prod(p-1 for p,_ in block)
    size = 1 << len(block)
    phi, degree, sign = [1]*size, [0]*size, [1]*size
    req = [[0]*size for _ in range(2)]
    events = [[[] for _ in range(capacity+1)] for _ in range(2)]
    for mask in range(size):
        if mask:
            top = mask.bit_length()-1
            p,j = block[top]
            tail = mask^(1<<top)
            phi[mask] = (p-1)*phi[tail]
            degree[mask] = j+degree[tail]
            sign[mask] = -sign[tail]
            req[0][mask] = max(3*j+1, j+req[1][tail])
            req[1][mask] = j+req[0][tail]
        for side in (0,1):
            k = req[side][mask]
            if k <= capacity:
                events[side][k].append(mask)
    masses, moments = [], []
    for side in (0,1):
        coeff = [0]*size
        mass = moment = 0
        ms, ds = [], []
        for batch in events[side]:
            for mask in batch:
                increment = sign[mask]*(den//phi[mask])
                u = mask
                while True:
                    prev = coeff[u]
                    coeff[u] += increment
                    delta = (abs(coeff[u])-abs(prev))*phi[u]
                    mass += delta
                    moment += delta*degree[u]
                    if not u:
                        break
                    u = (u-1)&mask
            ms.append(mass)
            ds.append(moment)
        masses.append(ms)
        moments.append(ds)
    return den, masses, moments


def extend_block(state,j,count,cap):
    den, mass, moment = state
    ms, ds = [s.copy() for s in mass], [s.copy() for s in moment]
    for side in (0,1):
        for r,need,_ in rules(side,j,min(count,cap//j)):
            if need > cap:
                break
            w = comb(count,r)
            side0 = (side+r)%2
            for k in range(need,cap+1):
                i = k-r*j
                m = mass[side0][i]
                ms[side][k] += w*m
                ds[side][k] += w*(moment[side0][i]+r*j*m)
    return den,ms,ds


def check_finite_rules():
    """Enumerate all divisors and all available-prime patterns on a tied-cost example."""
    block = [(3,2),(5,2),(7,3),(11,4),(13,4)]
    cap = 27
    v = prod(Q(p-2,p-1) for p,_ in block)
    gap = [[ZERO]*(cap+1) for _ in range(2)]
    supp = [[1]*(cap+1) for _ in range(2)]
    for j in sorted({j for _,j in block}):
        data = bin_data(('exact',[p for p,t in block if t==j]),cap//j+1,False)
        gap,supp,_,_ = gap_and_count(gap,supp,cap,j,data)
    den,ms,ds = block_seed(block,cap)
    masks = range(1<<len(block))
    phi = [prod(p-1 for i,(p,_) in enumerate(block) if m>>i&1) for m in masks]
    deg = [sum(j for i,(_,j) in enumerate(block) if m>>i&1) for m in masks]
    for side in (0,1):
        for k in range(4 if side else 0,cap+1):
            signed = {}
            for mask in masks:
                left, phase = k, side
                for i in reversed(range(len(block))):
                    if not mask>>i&1:
                        continue
                    j = block[i][1]
                    if left<j or (phase==0 and left<=3*j):
                        break
                    left -= j
                    phase = 1-phase
                else:
                    signed[mask] = (-1)**mask.bit_count()
            assert len(signed) == supp[side][k]
            for available in masks:
                val = sum(s for mask,s in signed.items() if mask&available == mask)
                assert (-1)**side*(val-int(available==0)) >= 0
            coeff = [sum(Q(s,phi[m]) for m,s in signed.items() if m&u==u) for u in masks]
            exact_gap = (-1)**side*(coeff[0]/v-1)
            assert 0 <= exact_gap and gap[side][k] >= ball(exact_gap).lower()
            assert abs(gap[side][k]-ball(exact_gap)) < arb(2)**-175
            assert ms[side][k] == den*sum(abs(x)*f for x,f in zip(coeff,phi))
            assert ds[side][k] == den*sum(abs(x)*f*d for x,f,d in zip(coeff,phi,deg))


def audit_group(primes,cells,paper):
    h,fold = cells[0].h,cells[0].fold
    cap = max(c.capacity for c in cells)
    slope,base = arb(50)/193,arb(3)/5
    levels = [ball(k*h) for k in range(cap+1)]
    beta_b = [max(base.upper(),(slope*x-arb(115)/386+base*(-x/2).exp()).upper()) for x in levels]
    linear_b = [max(ball(Q('6.254')).upper(),(ball(Q('.5375'))*x).upper()) for x in levels]
    by_z = defaultdict(list)
    for c in cells:
        by_z[c.z].append(c)
    gap = [[ZERO]*(cap+1) for _ in range(2)]
    supp = [[1]*(cap+1) for _ in range(2)]
    volume = ONE
    head = 0
    folded = None
    if fold:
        block = []
        while primes.edges[int(16*h*head)] < fold:
            head += 1
            cut = int(16*h*head)
            block.extend((p,head) for p in primes.primes[primes.cuts[cut-int(16*h)]:primes.cuts[cut]])
        assert 0 < len(block) <= 16 and head <= min(by_z)
        folded = block_seed(block,cap)
    for j in range(1,max(by_z)+1):
        for data in prime_bins(primes,h,j,cap,paper):
            gap,supp,vol,count = gap_and_count(gap,supp,cap,j,data)
            volume = (volume*vol).lower()
            if folded is not None and j > head:
                folded = extend_block(folded,j,count,cap)
        for c in by_z[j]:
            e = (-ball(c.a)/2).exp()
            unit = ((6 if c.beta else 2)*e/volume).upper()
            if c.beta:
                extra = ball(3*c.b**2+30*c.b+50)*e
                assert folded is not None
                den,mass,mom = folded
                def fee(k):
                    c0 = beta_b[k]+extra
                    m,d = mass[1][k],mom[1][k]
                    by_level = c0*m/den
                    by_moment = ((base+extra)*m+slope*ball(h)*d)/den
                    return unit*min((c0*supp[1][k]).upper(),by_level.upper(),by_moment.upper())
            else:
                extra = ball(c.b/800)
                def fee(k):
                    return unit*(linear_b[k]+extra)*supp[1][k]
            # A maximizing certificate is sufficient even in the case of a tie.
            # Compare all permissible capacities using lower endpoints on the reporting grid.
            if paper:
                scores = [down(1-gap[1][k]-fee(k)) for k in range(j,c.capacity+1)]
                best = max(scores)
                assert scores[c.k-j] == best,(c.a,c.b,c.k,j+scores.index(best))
            k = c.k
            error = fee(k)
            lower = 1-gap[1][k]-error
            yield (c, down(lower), down(lower-ball(c.printed)), down(lower-ball(c.others)),
                   down(volume), -down(-gap[1][k]), -down(-error))


def run():
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    if set(sys.argv[1:])-{'--paper','--sharper','--rows'} or {'--paper','--sharper'} <= set(sys.argv):
        raise SystemExit('Use [--paper | --sharper] [--rows].')
    check_finite_rules()
    cells = read_cells()
    primes = PrimeData()
    groups = defaultdict(list)
    for c in cells:
        groups[c.h,c.fold].append(c)
    paper = '--sharper' not in sys.argv
    print('published bin estimates' if paper else 'sharper bin estimates')
    results = []
    for key,rows in groups.items():
        values = list(audit_group(primes,rows,paper))
        print('step',key[0],'head',key[1],'cells',len(rows),'finished',flush=True)
        results.extend(values)
    assert len(results) == 2020 and len({c.a for c, *_ in results}) == 2020
    results.sort(key=lambda r:r[0].a)
    if '--rows' in sys.argv:
        for c,l,s,n,v,g,e in results:
            print(f'{c.run:03} [{c.a},{c.b}] K={c.k} lower>={decimal(l)} slack>={decimal(s)} net>={decimal(n)} '
                  f'V>={decimal(v)} gap<={decimal(g)} GRH<={decimal(e)}')
    for name,rows in [('all',results),('bridge',results[:1]),('quadratic middle',results[1:1296]),
                      ('linear middle',results[1296:])]:
        for i,label in ((1,'lower'),(2,'slack vs print'),(3,'conditional net')):
            row = min(rows,key=lambda v:v[i])
            print(name,label,decimal(row[i]),'on',row[0].a,row[0].b)
    bad = [r for r in results if r[2]<0]
    for c,l,s,n,*_ in bad[:20]:
        print('uncertified printed lower',c.a,c.b,decimal(s))
    print('printed lower failures',len(bad),'nonpositive conditional nets',sum(r[3]<=0 for r in results))
    if paper:
        equal = sum(l//10**9 == c.printed*10**9 for c,l,*_ in results)
        print('nine-decimal lower entries reproduced:',equal,'/',len(results))
        assert equal == len(results)
    assert not bad and all(r[3]>0 for r in results)


if __name__ == '__main__':
    run()
