"""Pinned data, exact cell endpoints and upper prime-bin statistics for P2."""
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from itertools import compress
from math import isqrt
from pathlib import Path
from hashlib import sha256
import re
from flint import arb, ctx, fmpq

ctx.prec = 160
ROOT = Path(__file__).resolve().parent / 'public_src'
S = 1 << 84


def A(x):
    if isinstance(x, Q):
        return arb(fmpq(x.numerator, x.denominator))
    return arb(x)


def ceiling(x):
    return int(x.upper().ceil().fmpz())


def down(x):
    return int(x.lower().floor().fmpz())


@cache
def ex(t):
    return A(t).exp()


def exp_floor(t):
    lo = down(ex(t))
    assert ex(t) < lo + 1
    return lo


@dataclass(frozen=True)
class Cell:
    run: int
    a: Q
    b: Q
    h: Q
    z: int
    y: int
    beta: bool
    printed: Q
    # Balance excluding the first-power deduction. All other columns are inputs.
    balance: Q


def cells():
    records = []
    digest = sha256()
    def read_pinned(name):
        payload=(ROOT/name).read_bytes()
        digest.update(name.encode()+b'\0'+len(payload).to_bytes(8,'big')+payload)
        return payload.decode().splitlines()
    bridge=read_pinned('review/replay/000.log')
    commands=read_pinned('section-4/commands.txt')
    assert len(commands) == 104
    for run in range(105):
        lines=read_pinned(f'section-4/runs/{run:03d}.log') if run else bridge
        command = lines[0].removeprefix('> ')
        if run:
            assert command == commands[run - 1]
        tokens = command.split()
        def option(name):
            return Q(tokens[tokens.index(name) + 1])
        start = option('--cover')
        stop = Q(tokens[tokens.index('--cover') + 2])
        if run == 0:
            assert (start, stop, option('--width'), option('--z'), option('--y')) == (
                Q('42.83'), 43, Q('.17'), Q('.096'), Q('.355'))
        bounds = [i for i,line in enumerate(lines) if line.startswith('[')] + [len(lines)]
        for i, end in zip(bounds, bounds[1:]):
            row = lines[i]
            def field(name):
                return Q(re.search(r'\b'+name+r'=([0-9.]+)',row)[1])
            a, b = start, min(start + option('--width'), stop)
            h = option('--grid-step') if '--grid-step' in tokens else Q(1,16 if a < 60 else 8)
            z, y = option('--z')*a//h, option('--y')*a//h
            assert z*h == field('logz') and y*h == field('logy') and (z+3*y)*h > b
            assert a < b and 0 < z < y and y*h < 3*a/5
            assert tuple(map(Q,re.match(r'\[([0-9.]+),([0-9.]+)\]',row).groups())) == (round(a,3),round(b,3))
            costs = [sum(map(Q,m.groups())) for l in lines[i+1:end]
                     if (m:=re.search(r'main<=([0-9.]+) remainder<=([0-9.]+) endpoint<=([0-9.]+)',l))]
            assert costs
            balance = field('lower') - field('squares') - field('end') - min(costs)
            records.append(Cell(run,a,b,h,z,y,'--beta-weight' in tokens,field('half-upper'),balance))
            start = b
        assert start == stop
    assert len(records) == 2020 and records[0].a == Q('42.83') and records[-1].b == 4600
    assert all(x.b == y.a for x,y in zip(records,records[1:]))
    assert digest.hexdigest() == '87039f784ae2706203b94a66cb74af7f5ec9b70d1d9c40869952bade52c2a47f'
    assert all(c.z*c.h >= Q(65,16) and c.beta == (c.a < 106) for c in records)
    return records


class PrimeTable:
    """Prime counts and upward dyadic reciprocal masses on a 1/16 log grid."""
    def __init__(self):
        limit = exp_floor(19)
        size = (limit + 1)//2
        flags = bytearray(b'\1')*size
        flags[0] = 0
        for p in range(3,isqrt(limit)+1,2):
            if flags[p//2]:
                start = p*p//2
                flags[start::p] = bytes(1+(size-1-start)//p)
        self.small = tuple(compress(range(1,8192,2),flags[:4096]))
        self.prefix = [(0,0)]
        left = 0
        for j in range(1,305):
            right = (exp_floor(Q(j,16))+1)//2
            segment = flags[left:right]
            mass = sum((S+p-2)//(p-1) for p in compress(range(2*left+1,2*right+1,2),segment))
            n,g = self.prefix[-1]
            self.prefix.append((n+segment.count(1),g+mass))
            left = right

    @cache
    def bin(self,u,v):
        assert 0 <= u < v and (16*u).denominator == (16*v).denominator == 1
        n = m = 0
        if u < 19:
            end = min(v,19)
            n0,m0 = self.prefix[int(16*u)]
            n1,m1 = self.prefix[int(16*end)]
            n,m = n1-n0,m1-m0
        if v > 19:
            l = max(u,19)
            x,y = A(l),A(v)
            el,er = ex(-l/2),ex(-v/2)
            err = (x*el+y*er+(y-x)*(x+1)*el)/25
            err2 = 3*(x*el+y*er)/25
            harmonic = (y/x).log() + min(err.upper(),err2.upper())
            m += ceiling(S*harmonic/(1-ex(-l)))
            # theta(y)-theta(x), divided by the least prime logarithm.
            count = (ex(v)-ex(l)+(y*y*ex(v/2)+x*x*ex(l/2))/25)/x
            n += int(count.upper().floor().fmpz())
        assert (n == 0) == (m == 0)
        return n,m
