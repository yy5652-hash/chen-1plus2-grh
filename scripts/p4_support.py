"""Positive upper moments after exact signed summation inside a Rosser head."""

from functools import cache
from math import comb
from p4_inputs import A, ONE, Q, S, ZERO, arb, ceiling, ex, floor


def updiv(n, d):
    return -(-n // d)


def shape(c):
    return c.h, int(c.opt.get("fold-small", [0])[0]), "primitive-moments" in c.opt


def threshold(j, r, side):
    # Each checked prefix (even zero-based position for the upper rule)
    # needs more than 3j of capacity; each unchecked prime must fit.
    last = (r - 1) if (r - 1 + side) % 2 == 0 else r - 2
    return max(r * j, (last + 3) * j + 1 if last >= 0 else 0)


@cache
def invweight(p, k):
    return ceiling((ONE / p).root(4) ** k * S)


def seeds(primes, h, K, head, primitive, ks):
    j0 = 0
    while head and ex(j0 * h) < head:
        j0 += 1
    ps = primes.ps[: primes.idx(j0 * h)] if j0 else []
    items = []
    for p in ps:
        j = 1
        while ex(j * h) < p:
            j += 1
        items.append((p, j))
    den = 1
    for p, _ in items:
        den *= p - 1
    rows = [
        (1, 1, 0, 0, 0, 1, 1, 1)
    ]  # f, phi, cost, upper & lower entry, sign, numerator D, numerator f*phi*C
    for p, j in items:
        rows.extend(
            [
                (
                    f * p,
                    ph * (p - 1),
                    t + j,
                    max(j + lo, 3 * j + 1),
                    j + up,
                    -sg,
                    n * (p - 2),
                    m * (2 * p - 3),
                )
                for f, ph, t, up, lo, sg, n, m in rows
            ]
        )
    cube = len(rows)
    weights = []
    for f, ph, t, u, l, sg, n, m in rows:
        d = A(Q(n, ph)) if primitive else ONE
        ratio = A(Q(m, f * n)) if primitive else ONE / f
        root = ratio.root(4)
        weights.append([ceiling(d * root**k * ph * S) for k in ks])
    profiles = {}
    for side in (0, 1):
        ev = [[] for _ in range(K + 1)]
        for i, (f, ph, t, upp, low, sg, n, m) in enumerate(rows):
            start = low if side else upp
            if start <= K:
                ev[start].append((i, sg * (den // ph)))
        signed = [0] * cube
        mass = [0] * len(ks)
        degree = [0] * len(ks)
        square = [0] * len(ks)
        tables = [([], [], []) for _ in ks]
        principal = []
        for changes in ev:
            # Combine simultaneous admissions before applying the absolute value.
            delta = {}
            for mask, coeff in changes:
                u = mask
                while True:
                    delta[u] = delta.get(u, 0) + coeff
                    if not u:
                        break
                    u = (u - 1) & mask
            for u, dx in delta.items():
                before = signed[u]
                signed[u] += dx
                dm = abs(signed[u]) - abs(before)
                if not dm:
                    continue
                t = rows[u][2]
                for v, w in enumerate(weights[u]):
                    inc = dm * w
                    mass[v] += inc
                    degree[v] += inc * t
                    square[v] += inc * t * t
            principal.append(
                abs(signed[0]) * S // den
            )  # lower endpoint for subtraction
            for i, (ms, ds, ss) in enumerate(tables):
                ms.append(updiv(mass[i], den))
                ds.append(updiv(degree[i], den))
                ss.append(updiv(square[i], den))
        for k, table in zip(ks, tables):
            profiles[side, k] = table
        if side == 0:
            principal0 = principal
    return j0, profiles, principal0


def elemental(primes, j, h, K, k):
    l, r = (j - 1) * h, j * h
    sig = Q(k, 4)
    if r <= primes.border:
        first = primes.idx(l) if l else 0
        ps = primes.ps[first : primes.idx(r)]
        n = len(ps)
        limit = min(K // j, n)
        if k == 0:
            return [comb(n, i) * S for i in range(1, limit + 1)]
        if not n:
            return []
        weights = [invweight(p, k) for p in ps]
        if n <= 96:
            a = [S] + [0] * limit
            for i, w in enumerate(weights, 1):
                for m in range(min(limit, i), 0, -1):
                    a[m] += updiv(w * a[m - 1], S)
            return a[1:]
        weight = sum(weights)
        largest = weights[0]
    else:
        start = max(l, primes.border)
        known = primes.ps[primes.idx(l) : primes.idx(start)] if l < start else []
        # pp.1-3 theta difference divided by the lower log.
        n = len(known) + floor(
            (
                (
                    ex(r)
                    - ex(start)
                    + (A(r * r) * ex(r / 2) + A(start * start) * ex(start / 2)) / 25
                )
                / A(start)
            ).upper()
        )
        limit = min(K // j, n)
        if k == 0:
            return [comb(n, i) * S for i in range(1, limit + 1)]
        mass = primes.harm(start, r) * ex((1 - sig) * r)
        weight = sum(invweight(p, k) for p in known) + ceiling(S * mass)
        largest = ceiling(S * ex(-sig * l))
    coeffs = []
    v = S
    vmax = S
    for i in range(1, limit + 1):
        v = updiv(v * weight, S * i)
        vmax = updiv(vmax * largest * (n - i + 1), S * i)
        coeffs.append(min(v, vmax))
    return coeffs


def build(primes, key, K, quarters):
    h, head, primitive = key
    powers = (0, 1, 2, 3, 4) if quarters else (0, 2, 4)
    initial, profiles, empty = seeds(primes, h, K, head, primitive, powers)
    # At the root j must satisfy 3j < k; a single table covers every k <= K.
    out = [{} for _ in range(K + 1)]
    for k in powers:
        table = [profiles[s, k] for s in (0, 1)]
        for j in range(initial + 1, (K - 1) // 3 + 1):
            coefficients = elemental(primes, j, h, K, k)
            if not coefficients:
                continue
            new = [[v[:] for v in state] for state in table]
            for r, w in enumerate(coefficients, 1):
                delta = j * r
                for s in (0, 1):
                    dest, start = new[s], threshold(j, r, s)
                    old = table[(s + r) % 2]
                    for t in range(start, K + 1):
                        a, b, c = (v[t - delta] for v in old)
                        dest[0][t] += updiv(w * a, S)
                        dest[1][t] += updiv(w * (b + delta * a), S)
                        dest[2][t] += updiv(w * (c + delta * (2 * b + delta * a)), S)
            table = new
        m, d, sq = table[0]
        for cap in range(K + 1):
            out[cap][k] = (
                arb(m[cap] - empty[cap]) / S,
                arb(d[cap]) / S * A(h),
                arb(sq[cap]) / S * A(h * h),
            )
    return out


if __name__ == "__main__":
    from p4_inputs import PrimeData
    from itertools import combinations
    from math import prod

    p = PrimeData()
    h = Q(1, 8)
    cap = 146
    tab = build(p, (h, 19, True), cap, True)
    # Independent explicit outer subsets and full signed head sums on a small cap.
    for test in (61, 83, 105, 122):
        head = [q for q in p.ps if q <= 21]
        cut = (test - 1) // 3
        outer = [q for q in p.ps if 21 < q and q <= floor(ex(cut * h))]
        costs = {q: ceiling(arb(q).log() / A(h)) for q in [*outer, *head]}
        groups = {}
        ps = head + outer

        def visit(chosen, rem, cap0):
            v = tuple(q for q in chosen if q in outer)
            cs = [q for q in chosen if q in head]
            denom = prod(q - 1 for q in cs)
            for i in range(len(cs) + 1):
                for us in combinations(cs, i):
                    idx = (v, us)
                    groups[idx] = groups.get(idx, Q(0)) + Q((-1) ** len(chosen), denom)
            for i, q in enumerate(rem):
                j = costs[q]
                if cap0 < j or (len(chosen) % 2 == 0 and cap0 <= 3 * j):
                    continue
                visit(chosen + [q], rem[i + 1 :], cap0 - j)

        visit([], sorted(ps, reverse=True), test)
        for k in (0, 1, 2, 3, 4):
            m = ZERO
            for (vs, us), coef in groups.items():
                if not (vs or us):
                    continue
                phi = prod(q - 1 for q in us)
                density = prod((Q(q - 2, q - 1) for q in us), start=Q(1))
                ratio = prod(
                    (Q(2 * q - 3, q * (q - 2)) for q in us), start=Q(1)
                ) / prod(vs)
                m += A(abs(coef) * phi * density) * A(ratio).root(4) ** k
            assert tab[test][k][0].upper() >= m.lower()
            assert (tab[test][k][0] - m).abs_upper() < A("1e-16")
    print(
        "head/outer measures match independent exact-support enumeration, 20 comparisons"
    )
