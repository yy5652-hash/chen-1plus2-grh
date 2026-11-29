"""Directed mass and support tables for P8's actual modulus-cap polynomials."""
from bisect import bisect_right
from fractions import Fraction as Q
from functools import cache, lru_cache
from itertools import accumulate
from math import comb, exp, log, prod

from flint import arb, ctx
from p8_weights import odd_primes

ctx.prec = 160
GRID = 16
S = 10**24
HEADS = (0, 2, 4, 6, 8, 10)
SMALL = tuple(odd_primes(65))
LIMIT = 18
MAX_K = 102*GRID


def A(x):
    return x if isinstance(x,arb) else _ball(x)


@cache
def _ball(x):
    if isinstance(x, Q):
        return arb(x.numerator)/x.denominator
    return arb(x)


def up(x):
    return int((x*S).upper().ceil().unique_fmpz())


def down(x):
    return int((x*S).lower().floor().unique_fmpz())


def ceildiv(n, d):
    return -(-n//d)


@cache
def expfloor(t):
    return int(A(t).exp().floor().unique_fmpz())


@cache
def finite():
    # Cumulative prime count and directed harmonic sum at exact grid cuts.
    limits = [expfloor(Q(i, GRID)) for i in range(LIMIT*GRID+1)]
    rows = []
    n = score = 0
    i = 0
    for p in odd_primes(limits[-1]+1):
        while limits[i] < p:
            rows.append((n, score))
            i += 1
        n += 1
        score += S//p
    rows.extend([(n, score)]*(len(limits)-i))
    assert len(rows) == len(limits)
    return rows


@cache
def error(t):
    return 3*A(t)*(-A(t)/2).exp()/(8*arb.pi())


@lru_cache(maxsize=60000)
def mass(x, y):
    """Directed bounds for the reciprocal sum over exp(x)<p<=exp(y)."""
    assert x <= y and Q(x*GRID).denominator == Q(y*GRID).denominator == 1
    a = min(x, LIMIT)
    b = min(y, LIMIT)
    n0,t0 = finite()[int(a*GRID)]
    n1,t1 = finite()[int(b*GRID)]
    lo,hi = A(t1-t0)/S, A(t1-t0+n1-n0)/S
    if y > LIMIT:
        l = max(x,LIMIT)
        mid = (A(y)/A(l)).log()
        disc = error(l)+error(y)
        lo += (mid-disc).max(0)
        hi += mid+disc
    return lo,hi


@cache
def prime_groups(cut):
    """(upper/lower log tick, multiplicity bound, upper 1/V-1, singleton)."""
    rows = []
    for p in SMALL:
        j = int((GRID*A(p).log()).floor().unique_fmpz())
        if j+1 <= cut:
            rows.append((j+1,j,1,up(1/A(p-2)),p))
    for j in range(int((GRID*A(SMALL[-1]).log()).floor().unique_fmpz()),cut):
        x,y = Q(j,GRID),Q(j+1,GRID)
        # The partial bin beginning before 61 has no prime greater than 61.
        if expfloor(x) < SMALL[-1]:
            assert expfloor(y) < 67
            continue
        _, m = mass(x,y)
        if y <= LIMIT:
            n = finite()[j+1][0]-finite()[j][0]
        else:
            n = int((m*A(y).exp()).upper().ceil().unique_fmpz())
        if n:
            iv = (m/(1-2*(-A(x)).exp())).expm1()
            rows.append((j+1,j,n,up(iv),None))
    return tuple(rows)


@cache
def inv_volume(cut,h=0):
    iv = arb(1)
    for _,_,_,v,_ in prime_groups(cut)[h:]:
        iv *= 1+A(v)/S
    return iv.upper()


@cache
def head_log(h):
    return A(prod(SMALL[:h])).log()


@lru_cache(maxsize=65)
def table(cut,h,max_k):
    assert 0 <= max_k <= MAX_K and cut >= GRID*4 and h in HEADS
    ug = [0]*(max_k+1)
    lg = ug.copy()
    cnt = [1]+[0]*max_k
    for top,bot,n,v,p in prime_groups(cut)[h:]:
        ou,ol = ug,lg
        if p is not None:
            ug = [g+ceildiv((g+S)*v,S) for g in ou[:top]]
            lg = [S]*len(ug)
            for i in range(top,max_k+1):
                ug.append(ou[i]+ceildiv(v*(ou[i]+ol[i-top]),S))
                lg.append(min(S,ol[i]+ceildiv(v*(ol[i]+ou[i-top]),S)))
        else:
            ug = [g+ceildiv((g+S)*v,S) for g in ou[:top]]
            lg = [S]*len(ug)
            for i in range(top,max_k+1):
                ug.append(ou[i]+ceildiv(v*(ou[i]+lg[i-top]),S))
                lg.append(min(S,ol[i]+ceildiv(v*(ol[i]+ug[i-top]),S)))
        # Count all squarefree tail moduli. Rounding log primes DOWN only here.
        old = cnt
        cnt = old.copy()
        for k in range(1,min(n,max_k//bot)+1):
            shift = k*bot
            mult = comb(n,k)
            for i in range(shift,max_k+1):
                cnt[i] += mult*old[i-shift]
    cnt = list(accumulate(cnt))
    return ug,lg,cnt


def lower_hull(rows):
    # Floating selection only. Every retained row has its own directed proof.
    # Cost = gap + positive multiplier * support. Discard clearly dominated rows.
    rows.sort(key=lambda r:(r[1],r[0]))
    best = float('inf')
    out = []
    for row in rows:
        if row[0] < best:
            best = row[0]
            out.append(row)
    return out


@lru_cache(maxsize=64)
def choices(cut,max_k,lower):
    rows = []
    for h in HEADS:
        ug,lg,cnt = table(cut,h,max_k)
        gap = lg if lower else ug
        mult = float((1<<h)*inv_volume(cut,h))
        rows.extend((g/S,n*mult,h,k) for k,(g,n) in enumerate(zip(gap,cnt)))
    return lower_hull(rows)


def select_ordinary(cut,max_k,lower,anchor,outer):
    # Convert back to Arb and recompute all fees after this optional selection.
    scale = 6*exp(float(outer-anchor/2))
    rows = choices(cut,max_k,lower)
    def cost(row):
        g,n,h,k = row
        return g+scale*n*(.5+.26*(float(outer)+k/GRID+float(head_log(h))/2))
    _,_,h,k = min(rows,key=cost)
    ug,lg,cnt = table(cut,h,max_k)
    gap = (lg if lower else ug)[k]
    return A(gap)/S, (1<<h)*inv_volume(cut,h)*cnt[k], Q(k,GRID), head_log(h)


@lru_cache(maxsize=96)
def raw_support(cut,h,max_k,b):
    """Count modulus supports using the zero lower child in P8 at every prefix."""
    rows = prime_groups(cut)[h:]
    prev_rows = []
    u = [1]*(max_k+1)
    l = u.copy()
    def previous():
        budget = 0
        for floor_tick,least in reversed(prev_rows):
            budget += floor_tick*least
            if budget > b*GRID:
                return floor_tick
        return 0
    for top,bot,n,_,p in rows:
        before = previous()
        if p is not None or top <= LIMIT*GRID:
            least = n
        else:
            least = int((mass(Q(bot,GRID),Q(top,GRID))[0]*A(Q(bot,GRID)).exp()).lower().floor().unique_fmpz())
        prev_rows.append((bot,least))
        after = previous()
        nu,nl = u.copy(),l.copy()
        for r in range(1,min(n,max_k//bot)+1):
            shift = r*bot
            ways = comb(n,r)
            # Starting upper, upper inclusions have odd position. Starting
            # lower they have even position. Every upper inclusion pays the
            # preceding eligible prime in its residual lower child.
            for start,dest in ((0,nu),(1,nl)):
                last_upper = r if (r+start)%2 else r-1
                hard = max(shift,last_upper*bot+before) if last_upper else shift
                child = l if (r+start)%2 else u
                for k in range(hard,max_k+1):
                    dest[k] += ways*child[k-shift]
        nl[:min(after,len(nl))] = [0]*min(after,len(nl))
        u,l = nu,nl
    return u,l
