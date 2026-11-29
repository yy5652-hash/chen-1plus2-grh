"""Independent interval certificate for normalized switched character charges."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from p4_inputs import (
    A,
    ZERO,
    PrimeData,
    ceiling,
    ex,
    floor,
    geometry,
    levels,
    read_cells,
)
from p4_support import build, shape
from p4_spectrum import choose, envelopes, kernel_factor, mellin


@cache
def rms(primes, l, r):
    h, b = primes.spacing(l, r)
    return h.sqrt().upper(), b.sqrt().upper()


@cache
def tapered(primes, l, t, width):
    if not width:
        return rms(primes, l, t)
    top = t + width
    H = primes.harm(l, t)
    # p below t: split 2 (sqrt(E/p)-1) into ordinary spacing and extra ramp.
    _, B = primes.spacing(l, t)
    diff = ex(t / 2) * ((ex(width / 2) - 1) * A(2 / width) - 1)
    points = [t - max(0, min(t - l, Q(i, 4))) for i in range(33)]
    if points[-1] > l:
        points.append(l)
    weighted = sum(
        (primes.harm(a, b) * ex(b / 2) for a, b in zip(points[1:], points) if a < b),
        ZERO,
    )
    B = B + 2 * diff * weighted
    for i in range(16):
        a = t + width * i / 16
        b = t + width * (i + 1) / 16
        h = primes.harm(a, b)
        ht = A((top - a) / width)
        H += h * ht**2
        integral = 2 * (2 * ex(top / 2) - (A(top - a) + 2) * ex(a / 2)) / A(width)
        B += h * ht * ex(b / 2) * integral
    h0, b0 = rms(primes, l, top)
    return H.sqrt().min(h0).upper(), B.sqrt().min(b0).upper()


@cache
def strips(primes, y, t, trans, w):
    ret = [ZERO, ZERO]
    for l, r, up in (
        [(y - w, y, True)] if trans else [(y - w, y, True), (t, t + w, False)]
    ):
        H = ZERO
        for i in range(8):
            a = l + (r - l) * i / 8
            b = l + (r - l) * (i + 1) / 8
            ht = (b - l) / (r - l) if up else (r - a) / (r - l)
            H += primes.harm(a, b) * A(ht * ht)
        ret[0] += H.sqrt()
        ret[1] += (H * (ex(r) - ex(l)) / 2).sqrt()
    return ret


def mono(env, moments):
    m0, m1, _ = moments
    return [(m0 * c + m1 * t, m0 * d) for c, d, t in env]


def pair(env1, env2, moments):
    m0, m1, m2 = moments
    return [
        (
            m0 * c * C + m1 * (c * T + t * C) + m2 * t * T,
            m0 * (c * D + d * C) + m1 * (t * D + d * T),
            m0 * d * D,
        )
        for c, d, t in env1
        for C, D, T in env2
    ]


def integrate(polys, measure):
    return choose(sum((p * m for p, m in zip(poly, measure)), ZERO) for poly in polys)


def window_charges(primes, c, f, k, measure, need_smooth):
    beta = "beta-weight" in c.opt
    moments = mellin(beta)
    mw = c.opt.get("middle-ramp", [Q(".01")])[0]
    lw = c.opt.get("long-ramp", [Q(".01")])[0]
    wide = c.opt.get("long-upper-ramp", [lw])[0]
    trans = f.transition
    a, b = f.s0, f.s1
    low = trans if trans and f.long else lw
    high = trans if trans and not f.long else lw
    top = c.b + (0 if beta else Q(".001"))
    sharp_high = wide if f.long and b == top - f.q0 - f.y else high
    assert f.y - mw > c.h * ((k - 1) // 3) and a - low > c.h * ((k - 1) // 3)
    q0, q1 = (
        tapered(primes, f.q0, f.t, trans) if f.zero_first else rms(primes, f.q0, f.q1)
    )

    def pair_of_bounds(issmooth):
        highwidth = high if issmooth else sharp_high
        long_env = envelopes(primes, c.b, a, b, low, highwidth)
        single = mono(long_env, moments)
        J = {t: integrate(single, v) for t, v in measure.items()}
        if issmooth and not trans:
            r0, r1 = rms(primes, f.y - mw, f.t + mw)
        else:
            r0, r1 = tapered(primes, f.y - (mw if issmooth else 0), f.t, trans)
        sums = [
            q0 * r0 * J[0] + (q0 * r1 + q1 * r0) * J[2] + q1 * r1 * J[4],
            (
                (q0 * q0 * J[0] + q1 * q1 * J[4]) * (r0 * r0 * J[0] + r1 * r1 * J[4])
            ).sqrt(),
        ]
        if not need_smooth:
            return choose(sums)
        # Compare either actual middle sequence with its own L-formula, or the sharp
        # middle sequence with an auxiliary extension and separately bounded strips.
        widths = (mw,) if issmooth else tuple(dict.fromkeys((mw, Q(".1"))))
        for w in widths:
            assert f.y - w > c.h * ((k - 1) // 3)
            middle = envelopes(primes, c.b, f.y, f.t, w, trans or w)
            pol = pair(middle, long_env, moments)
            K = {j: integrate(pol, measure[j]) for j in measure if j != 4}
            e0, e1 = (ZERO, ZERO) if issmooth else strips(primes, f.y, f.t, trans, w)
            sums.append(
                q0 * K[0]
                + q1 * K[2]
                + q0 * e0 * J[0]
                + (q0 * e1 + q1 * e0) * J[2]
                + q1 * e1 * J[4]
            )
            comb = ZERO
            for j, q in ((0, q0), (2, q1)):
                options = [r1 * J[j + 2], K[j]]
                if j + 1 in J:
                    options.append((r1 * J[j + 1] * K[j + 1]).sqrt())
                comb += q * (r0.max(e0) * J[j] + e1 * J[j + 2] + choose(options))
            sums.append(comb)
        return choose(sums)

    sharp = pair_of_bounds(False) * A(f.weight)
    smooth = pair_of_bounds(True) * A(f.weight) if need_smooth else sharp
    return sharp.upper(), smooth.upper()


def bridge_charge(primes, c, f, cap):
    from p4_bridge import bands

    beta = "beta-weight" in c.opt
    assert beta and c.a == Q("42.83")
    mw = c.opt.get("middle-ramp", [Q(".01")])[0]
    lw = c.opt.get("long-ramp", [Q(".01")])[0]
    wide = c.opt.get("long-upper-ramp", [lw])[0]
    w = f.transition
    low = w if w and f.long else lw
    high = w if w and not f.long else lw
    q0, q1 = tapered(primes, f.q0, f.t, w) if f.zero_first else rms(primes, f.q0, f.q1)
    qdiag, qoff = q0 * q0, q1 * q1
    moments = mellin(True)
    groups = bands(primes, c.h, cap)
    assert f.y - max(mw, Q(".1")) > c.h * ((cap - 1) // 3)
    assert f.s0 - low > c.h * ((cap - 1) // 3)
    res = []
    for smooth in (False, True):
        top = wide if not smooth and f.long else high
        z = envelopes(primes, c.b, f.s0, f.s1, low, top)
        jpol = mono(z, moments)
        r0, r1 = tapered(primes, f.y - (mw if smooth else 0), f.t, w)
        rdiag, roff = r0 * r0, r1 * r1
        aux = []
        for ramp in (mw,) if smooth else tuple(dict.fromkeys((mw, Q(".1")))):
            middle = envelopes(primes, c.b, f.y, f.t, ramp, w or ramp)
            e0, e1 = (ZERO, ZERO) if smooth else strips(primes, f.y, f.t, w, ramp)
            aux.append((pair(z, middle, moments), e0, e1))
        total = ZERO
        counts = {}
        for t, x, m in groups:
            # x is a dyadic exact endpoint; use its exact scaled integer as a cache key.
            j = int((x * 16).unique_fmpz())
            if j not in counts:
                J = choose(c0 + c1 * x for c0, c1 in jpol)
                KK = [
                    choose(c0 + x * (c1 + x * c2) for c0, c1, c2 in pol)
                    for pol, _, _ in aux
                ]
                counts[j] = (J, KK)
            J, KK = counts[j]
            options = [(rdiag + roff * t).sqrt() * J]
            for (_, e0, e1), K in zip(aux, KK):
                options.append(K + (e0 + e1 * t.sqrt()) * J)
            total += m * (qdiag + qoff * t).sqrt() * choose(options)
        res.append((total * A(f.weight)).upper())
    return tuple(res)


def charge(primes, c, row, support, known):
    ks = levels(c, row)
    gg = geometry(c)
    if len(ks) == 1:
        ks = ks * len(gg)
    assert len(ks) == len(gg)
    largest_ramp = max(
        c.opt.get("middle-ramp", [Q(".01")])[0], c.opt.get("long-ramp", [Q(".01")])[0]
    )
    assert all((k - 1) // 3 * c.h < c.y - largest_ramp for k in ks)
    n = int(row.get("double", "0"))
    assert 0 <= n <= 2 * len(gg)
    smooth_allowed = "double-smooth" in c.opt or "hybrid-spacings" in c.opt
    assert not n or smooth_allowed
    values = []
    for k, g in zip(ks, gg):
        for f in g:
            key = (f, k)
            if key not in known:
                if c.a == Q("42.83"):
                    known[key] = bridge_charge(primes, c, f, k)
                else:
                    known[key] = window_charges(
                        primes, c, f, k, support[k], smooth_allowed
                    )
            values.append(known[key])
    # Cover every sharp/smoothed choice on the allowed windows, independently of
    # the reported number and identities of the double-smoothed families.
    total = sum((v.max(s) for v, s in values), ZERO)
    norm = (
        (6 if "beta-weight" in c.opt else 2)
        * A(c.a)
        * ex(-c.a / 2)
        * kernel_factor(c)
        / primes.vol_lower(c.z)
    )
    return (total * norm).upper()


def display(x, scale=10**12):
    return f"{ceiling(x * scale)}/{scale}"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--test", action="store_true")
    parser.add_argument(
        "--all-rows",
        action="store_true",
        help="also compare every non-selected candidate against its printed remainder",
    )
    parser.add_argument("--lo", type=Q, default=Q("42.83"))
    parser.add_argument("--hi", type=Q, default=Q(4600))
    parser.add_argument("--details", action="store_true")
    args = parser.parse_args()
    p = PrimeData()
    allcells = read_cells()
    bytype = defaultdict(list)
    chosen = {
        Q("42.83"),
        Q(43),
        Q("59.3125"),
        Q(78),
        Q(93),
        Q(106),
        Q(130),
        Q(189),
        Q(310),
        Q(430),
        Q(900),
        Q(3600),
    }
    for c in allcells:
        if args.lo <= c.a < args.hi and (not args.test or c.a in chosen):
            bytype[shape(c)].append(c)
    ncell = nfit = nmargin = 0
    failures = []
    margin_min = None
    ratio_max = None
    splits = defaultdict(lambda: [0, 0, 0])
    compared = 0
    unfitted = []
    row_max = None
    for key, cs in bytype.items():
        candidates = {}
        if key[1]:
            j = 0
            while ex(j * key[0]) < key[1]:
                j += 1
            assert all(j * key[0] <= c.z for c in cs)
        for c in cs:
            ranked = sorted(
                c.rows,
                key=lambda r: (
                    c.budget - Q(r["main"]) - Q(r["remainder"]) - Q(r["endpoint"])
                ),
                reverse=True,
            )
            candidates[c.a] = [
                r
                for r in ranked
                if c.budget > sum(Q(r[z]) for z in ("main", "remainder", "endpoint"))
            ]
            assert candidates[c.a]
            if args.all_rows:
                candidates[c.a] = ranked
        cap = max(k for c in cs for r in candidates[c.a] for k in levels(c, r))
        quarter = any("hybrid-spacings" in c.opt for c in cs)
        support = (
            {} if all(c.a == Q("42.83") for c in cs) else build(p, key, cap, quarter)
        )
        print("checking", key, "cells", len(cs), "max capacity", cap, flush=True)
        for c in cs:
            best = None
            known = {}
            for row in candidates[c.a]:
                value = charge(p, c, row, support, known)
                claimed = A(Q(row["remainder"]))
                avail = c.budget - Q(row["main"]) - Q(row["endpoint"])
                margin = (A(avail) - value).lower()
                ratio = (value / claimed).upper()
                fit = value <= claimed
                if (
                    best is None
                    or (fit and not best[0])
                    or (fit == best[0] and margin > best[1])
                ):
                    best = fit, margin, ratio, row, value
                if args.details and args.all_rows:
                    print(
                        "ROW",
                        c.a,
                        c.b,
                        row["theta"],
                        row.get("levels", "-"),
                        display(value),
                        row["remainder"],
                        bool(fit),
                    )
                compared += 1
                if not fit:
                    unfitted.append(
                        (
                            c.a,
                            c.b,
                            row["theta"],
                            row.get("levels", ""),
                            value,
                            row["remainder"],
                        )
                    )
                if row_max is None or ratio > row_max[0]:
                    row_max = (ratio, c.a, c.b, row["theta"], row.get("levels", ""))
                if fit and not args.all_rows:
                    break
            fit, margin, ratio, row, value = best
            positive = margin > ZERO
            ncell += 1
            nfit += int(fit)
            nmargin += int(positive)
            split = "bridge" if c.a < 43 else ("quadratic" if c.a < 106 else "linear")
            for i, x in enumerate((1, fit, positive)):
                splits[split][i] += int(x)
            if margin_min is None or margin < margin_min[0]:
                margin_min = (margin, c.a, c.b)
            if ratio_max is None or ratio > ratio_max[0]:
                ratio_max = (ratio, c.a, c.b)
            if not fit:
                failures.append((c.a, c.b, ratio, margin))
            if args.details or args.test or c.a in (Q("42.83"), Q("59.3125")):
                print(
                    "CELL",
                    c.a,
                    c.b,
                    "theta",
                    row["theta"],
                    "remainder<=",
                    display(value),
                    "printed",
                    row["remainder"],
                    "fits",
                    bool(fit),
                    "margin_floor_1e12",
                    floor(margin * 10**12),
                    flush=True,
                )
    print("cells/fit/margin", ncell, nfit, nmargin, dict(splits))
    print("worst certified ratio", ratio_max, "least conditional margin", margin_min)
    print(
        "rows compared",
        compared,
        "row fits",
        compared - len(unfitted),
        "largest row ratio",
        row_max,
    )
    for a, b, theta, lev, value, printed in unfitted:
        print("ROW-UNRESOLVED", a, b, theta, lev, display(value), printed)
    if failures:
        print("UNRESOLVED cells", len(failures))
        for a, b, r, m in failures[:12]:
            print("unresolved", a, b, r, m)
    if not args.test and args.lo == Q("42.83") and args.hi == 4600:
        assert ncell == 2020
        if args.all_rows:
            assert compared == 10680 and not unfitted
        if nfit != ncell or nmargin != ncell:
            raise SystemExit(2)


if __name__ == "__main__":
    main()
