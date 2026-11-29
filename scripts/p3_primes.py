"""Independent prime measures and outward Rosser multipliers (analytic bounds pp. 1-5)."""
from array import array
from bisect import bisect_right
from fractions import Fraction as Q
from functools import lru_cache
from itertools import compress
from math import isqrt

from flint import arb, ctx, fmpq

ctx.prec = 144
S = 1 << 64
Z = arb(0)


@lru_cache(maxsize=100000)
def A(x):
    x = Q(x)
    return arb(fmpq(x.numerator, x.denominator))


def up(x, scale=S):
    return int((x * scale).upper().ceil().unique_fmpz())


def down(x, scale=S):
    return int((x * scale).lower().floor().unique_fmpz())


@lru_cache(maxsize=100000)
def expfloor(t):
    return int(A(t).exp().floor().unique_fmpz())


def ceildiv(a, b):
    return -(-a // b)


LIMIT_LOG = 19


@lru_cache(maxsize=50000)
def discrepancy(lo, hi):
    """Uniform harmonic interval surplus or deficit on any subinterval of [lo,hi]."""
    assert lo >= 8 and hi >= lo
    x = A(lo)
    # Both endpoint errors, plus the integrated theta-error (also at left limits).
    delta = min((hi - lo) * (lo + 1), 2 * (lo + 3))
    return ((2*x + A(delta)) / 25 * (-x/2).exp()).min(6*x/25*(-x/2).exp())


class PrimeMeasure:
    def __init__(self):
        limit = expfloor(LIMIT_LOG)
        flags = bytearray([1]) * ((limit + 1) // 2)
        flags[0] = 0
        for p in range(3, isqrt(limit) + 1, 2):
            if flags[p//2]:
                i = p*p//2
                flags[i::p] = bytes((len(flags)-1-i)//p + 1)
        self.ps = array('I', compress(range(1, limit+1, 2), flags))
        self.prefix = [0]
        total = 0
        for i, p in enumerate(self.ps, 1):
            total += S // p
            if i % 64 == 0:
                self.prefix.append(total)
        self.finite_spread = self.harmonic_spread()

    @lru_cache(maxsize=100000)
    def endpoint(self, t):
        n = bisect_right(self.ps, expfloor(t))
        whole = n // 64
        total = self.prefix[whole] + sum(S//p for p in self.ps[64*whole:n])
        return n, total

    def harmonic_spread(self):
        # By monotonicity these two crossed endpoints cover the full bin,
        # including BOTH one-sided limits. None of the positive rational log
        # endpoints is log(prime), by the Hermite-Lindemann theorem.
        smallest, largest = None, None
        prev, prevlog = self.endpoint(14), A(14).log()
        for i in range(14*4096+1, LIMIT_LOG*4096+1):
            t = Q(i,4096)
            here, logt = self.endpoint(t), A(t).log()
            low = prev[1] - up(logt)
            high = here[1] + here[0] - down(prevlog)
            smallest = low if smallest is None else min(smallest,low)
            largest = high if largest is None else max(largest,high)
            prev, prevlog = here, logt
        return A(Q(largest-smallest,S))

    @lru_cache(maxsize=80000)
    def uniform_error(self, lo, hi):
        base = discrepancy(lo,hi)
        if 14 <= lo < LIMIT_LOG:
            finite = self.finite_spread
            if hi > LIMIT_LOG:
                finite += discrepancy(Q(LIMIT_LOG),hi)
            base = base.min(finite)
        return base

    @lru_cache(maxsize=120000)
    def mass(self, lo, hi):
        """Return lower and upper bounds on harmonic mass in (lo,hi]."""
        assert lo <= hi
        lower = upper = Z
        if lo < LIMIT_LOG:
            end = min(hi,LIMIT_LOG)
            i, a = self.endpoint(lo)
            j, b = self.endpoint(end)
            lower = A(Q(b-a,S))
            upper = A(Q(b-a+j-i,S))
            lo = end
        if hi > lo:
            mid = (A(hi)/A(lo)).log()
            err = self.uniform_error(lo,hi)
            lower += (mid - err).max(Z)
            upper += mid + err
        return lower, upper

    @lru_cache(maxsize=10000)
    def ratio(self, lo, hi, b):
        """Survival ratio with possible omitted divisors of N (p. 5)."""
        if hi == lo:
            return arb(1)
        exact_end = min(hi, Q(10))
        val = arb(1)
        if lo < exact_end:
            i, _ = self.endpoint(lo)
            j, _ = self.endpoint(exact_end)
            for p in self.ps[i:j]:
                val *= arb(p-2)/(p-1)
        rem_start = max(lo,exact_end)
        if rem_start < hi:
            val *= (-self.mass(rem_start,hi)[0]).exp()
        if lo < LIMIT_LOG:
            i, _ = self.endpoint(lo)
            product, corr, idx = 1, arb(1), i
            while idx < len(self.ps):
                p = self.ps[idx]
                if hi <= LIMIT_LOG and p > expfloor(hi):
                    return val*corr
                product *= p
                if arb(product).log() > A(b):
                    return val*corr
                corr *= arb(p-1)/(p-2)
                idx += 1
        # log(1+1/(p-2)) <= 1/(p-2) and omega <= b/lo.
        small = (-A(lo)).exp()
        return val * (A(b/lo)*small/(1-2*small)).exp()


def rosser_table(measure, h, need):
    """Propagate positive normalized gaps once for all requested (cost,capacity)."""
    K = max(k for j,k in need.pairs())
    old = [[0]*(K+1) for side in range(2)]
    answer = {}
    for j in range(1,max(need)+1):
        lo, hi = (j-1)*h, j*h
        max_degree = K//j + 1
        # Treat all primes <= exp(8) individually in the elementary polynomial.
        small = []
        if lo < 8:
            i = measure.endpoint(lo)[0]
            n = measure.endpoint(min(hi,8))[0]
            small = measure.ps[i:n]
        rest = max(lo,Q(8))
        coeff = [S]
        survival = arb(1)
        for p in small:
            survival *= arb(p-2)/(p-1)
            if len(coeff) <= max_degree:
                coeff.append(0)
            for r in range(len(coeff)-1,0,-1):
                coeff[r] += ceildiv(coeff[r-1],p-1)
        if hi > rest:
            H = measure.mass(rest,hi)[1]
            inv = (-A(rest)).exp()
            g = inv/(1-inv)
            mass = H/(1-inv)
            survival *= (-mass/(1-g)).exp()
            # exp(mass t) coefficientwise dominates distinct-prime products.
            nmax = max_degree
            if hi <= LIMIT_LOG:
                nmax = min(nmax,measure.endpoint(hi)[0]-measure.endpoint(rest)[0])
            extras = [S]
            power = arb(1)
            for r in range(1,nmax+1):
                power = power * mass/r
                extras.append(up(power))
            combined = [0]*min(max_degree+1,len(extras)+len(coeff)-1)
            for v,c in enumerate(coeff):
                for t,e in enumerate(extras[:len(combined)-v]):
                    combined[t+v] += ceildiv(c*e,S)
            coeff = combined
        if len(coeff)>1:
            denom = down(survival)
            assert denom>0
            new = [v.copy() for v in old]
            for side,row in enumerate(new):
                admitted = 0
                for r,e in enumerate(coeff[1:],1):
                    checked = (r+side)%2 == 1
                    lower = admitted
                    admitted = max(lower,r*j)
                    if checked:
                        admitted = max(admitted,(r+2)*j+1)
                        for k in range(lower,min(K+1,admitted)):
                            row[k] += e
                    prev = old[(side+r)%2]
                    for k in range(admitted,K+1):
                        row[k] += ceildiv(e*prev[k-r*j],S)
                    if admitted > K:
                        break
                new[side] = [ceildiv(v*S,denom) for v in row]
            old = new
        for k in need.get(j,()):
            answer[j,k] = 1+A(Q(old[0][k],S))
    return answer


class Capacities(dict):
    """Map cutoff bins to capacities; pairs() supplies all requested states."""
    def pairs(self):
        return ((j,k) for j,ks in self.items() for k in ks)
