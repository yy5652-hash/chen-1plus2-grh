"""Independent two-dimensional positive binning of actual signed head coefficients on the archived bridge."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from math import prod
from p4_inputs import A, ZERO, arb, ceiling, ex, floor


@cache
def bands(primes, h, cap, head=19):
    cutoff = (cap - 1) // 3
    j = 0
    while ex(j * h) < head:
        j += 1
    small = primes.ps[: primes.idx(j * h)]
    tail = small[-1]
    den = prod(p - 1 for p in small)
    ps = primes.ps[: primes.idx(cutoff * h)]
    costs = {p: ceiling(arb(p).log() / A(h)) for p in ps}
    weights = defaultdict(int)
    # Divisors of the small part carry their phi, primitive density numerator and C/D.
    data = {1: (1, Q(1))}
    for p in small:
        data.update(
            {
                p * u: (n * (p - 2), t * Q(2 * p - 3, p * (p - 2)))
                for u, (n, t) in list(data.items())
            }
        )

    def visit(end, k, odd, v, units, coef):
        for u in units:
            weights[v, u] += coef
        for i, p in enumerate(ps[:end]):
            t = costs[p]
            if (not odd and k <= 3 * t) or k < t:
                break
            if p <= tail:
                assert coef % (p - 1) == 0
                visit(
                    i,
                    k - t,
                    not odd,
                    v,
                    units + [u * p for u in units],
                    -coef // (p - 1),
                )
            else:
                visit(i, k - t, not odd, v * p, units, -coef)

    visit(len(ps), cap, False, 1, [1], den)
    buckets = defaultdict(int)
    for (v, u), val in weights.items():
        if v == u == 1 or not val:
            continue
        n, t = data[u]
        # Smaller -log(t/v) gives a larger spacing cost. log(vu) goes up.
        i = floor(-16 * A(t / v).log())
        j = ceiling(16 * arb(v * u).log())
        buckets[i, j] += abs(val) * n
    return [(ex(Q(-i, 16)), A(Q(j, 16)), A(Q(w, den))) for (i, j), w in buckets.items()]


if __name__ == "__main__":
    from p4_cells import bridge_charge
    from p4_inputs import read_cells, PrimeData, geometry, levels
    from p4_spectrum import kernel_factor

    p = PrimeData()
    c = read_cells()[0]
    saved = {}
    norm = 6 * A(c.a) * ex(-c.a / 2) * kernel_factor(c) / p.vol_lower(c.z)
    for row in c.rows:
        caps = levels(c, row)
        gg = geometry(c)
        if len(caps) == 1:
            caps *= len(gg)
        v = ZERO
        for k, g in zip(caps, gg):
            for f in g:
                if (k, f) not in saved:
                    saved[k, f] = bridge_charge(p, c, f, k)
                a, b = saved[k, f]
                v += a.max(b)
        val = (v * norm).upper()
        print(
            row["theta"],
            val,
            "printed",
            row["remainder"],
            "fits",
            val <= A(row["remainder"]),
            flush=True,
        )
