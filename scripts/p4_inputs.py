"""Exact rational cell geometry and certified prime-window data. No external imports from the claim."""

from bisect import bisect_right
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from math import isqrt
from pathlib import Path
import re
from flint import arb, ctx

if not __debug__:
    raise SystemExit("The certificate requires enabled Python assertions.")

ctx.prec = 176
ROOT = Path(__file__).resolve().parent / "public_src"
S = 1 << 100
ZERO = arb(0)
ONE = arb(1)


@cache
def A(x):
    x = Q(x)
    return arb(x.numerator) / x.denominator


def ceiling(x):
    return int(x.upper().ceil().unique_fmpz())


def floor(x):
    return int(x.lower().floor().unique_fmpz())


@cache
def ex(x):
    return A(x).exp()


def fields(line):
    return dict(re.findall(r"([a-zA-Z-]+)[<>]?=\s*([^ ]+)", line))


@dataclass
class Cell:
    a: Q
    b: Q
    h: Q
    z: Q
    y: Q
    opt: dict
    rows: list
    budget: Q


def read_cells():
    middle = ROOT / "section-4"
    manifest = (middle / "commands.txt").read_text().splitlines()
    first = (ROOT / "review/first_cell_command.txt").read_text().strip()
    assert len(manifest) == 104
    runs = [(ROOT / "review/replay/000.log", first)]
    runs += [(middle / "runs" / f"{i:03}.log", s) for i, s in enumerate(manifest, 1)]
    digest = sha256()
    for path in [
        ROOT / "review/first_cell_command.txt",
        middle / "commands.txt",
        *(p for p, _ in runs),
    ]:
        digest.update(
            str(path.relative_to(ROOT)).encode() + b"\0" + path.read_bytes() + b"\0"
        )
    assert (
        digest.hexdigest()
        == "45b97b098c0787475bc18aebbb9886e39f91a97a10434348bc17652591150949"
    )
    cells, expected = [], Q("42.83")
    for path, command in runs:
        data = path.read_text().splitlines()
        assert data[0] == "> " + command
        opts = {}
        for token in command.split()[3:]:
            if token.startswith("--"):
                key = token[2:]
                opts[key] = []
            else:
                opts[key].append(Q(token))
        a, stop = opts["cover"]
        (width,) = opts["width"]
        assert a == expected and width > 0
        i = 1
        while a < stop:
            b = min(a + width, stop)
            label = re.match(r"\[([\d.]+),([\d.]+)\]", data[i])
            assert label and tuple(map(Q, label.groups())) == (round(a, 3), round(b, 3))
            header = fields(data[i])
            h = opts.get("grid-step", [Q(1, 16) if a < 60 else Q(1, 8)])[0]
            z, y = [(opts[k][0] * a // h) * h for k in ("z", "y")]
            assert (z, y) == tuple(Q(header[k]) for k in ("logz", "logy"))
            budget = Q(header["budget"])
            i += 1
            rows = []
            while i < len(data) and data[i].strip().startswith("theta="):
                row = fields(data[i])
                rows.append(row)
                i += 1
            assert rows
            cells.append(Cell(a, b, h, z, y, opts, rows, budget))
            a = b
        assert any(line.startswith("PASS ") for line in data[i:])
        expected = stop
    assert len(cells) == 2020 and cells[0].b == 43 and expected == 4600
    assert sum(43 <= c.a < 106 for c in cells) == 1295
    assert all(l.b == r.a for l, r in zip(cells, cells[1:]))
    return cells


def levels(c, row):
    val = row["levels"].split(",") if row["theta"] == "mixed" else [row["theta"]]
    options = [[t for t in c.opt["theta"] if round(t, 4) == Q(s)] for s in val]
    assert all(len(t) == 1 for t in options)
    thetas = [t[0] for t in options]
    ks = [int(t * c.a / c.h) for t in thetas]
    assert "switch-ratio" not in c.opt
    cuts = [c.h * ((k - 1) // 3) for k in ks]
    assert list(map(Q, row["cutoff"].split(","))) == cuts
    assert all(c.z <= v for v in cuts)
    return ks


@dataclass(frozen=True)
class Window:
    weight: Q
    q0: Q
    q1: Q
    y: Q
    t: Q
    s0: Q
    s1: Q
    transition: Q
    long: bool
    zero_first: bool


def geometry(c):
    beta = "beta-weight" in c.opt
    top = c.b + (0 if beta else Q(1, 1000))
    end = min(c.y, top - 2 * c.y)
    assert c.z < end
    middle = [c.z + x * (end - c.z) for x in c.opt["split"]]
    if "separate-levels" in c.opt:
        unit = c.h / c.opt["mass-refine"][0]
        middle = sorted(
            {int(x // unit) * unit for x in middle if c.z < (x // unit) * unit < end}
        )
    br = [c.z, *middle, end]
    groups = []

    def group(l, r, zero):
        t = (top - l) / 2
        w = min(c.opt.get("complementary-ramp", [0])[0], (t - c.y) / 2)
        if zero:
            r = t + w
        return (
            Window(Q(1, 6) if zero else Q(1, 4), l, r, c.y, t, c.y, t, w, False, zero),
            Window(Q(1, 2), l, r, c.y, t, t + w, top - l - c.y, w, True, zero),
        )

    for l, r in zip(br, br[1:]):
        groups.append(group(l, r, False))
    if top > 3 * c.y:
        groups.append(group(c.y, None, True))
    return groups


class PrimeData:
    def __init__(self, limit=(1 << 19)):
        self.limit = limit
        flags = bytearray(b"\x01") * (limit + 1)
        for p in range(2, isqrt(limit) + 1):
            if flags[p]:
                flags[p * p :: p] = b"\0" * ((limit - p * p) // p + 1)
        self.ps = [p for p in range(3, limit + 1, 2) if flags[p]]
        self.s1 = [0]
        self.s2 = [0]
        self.vol = [S]
        for p in self.ps:
            self.s1.append(self.s1[-1] + (S + p - 1) // p)
            self.s2.append(self.s2[-1] + isqrt(S * S // p) + 1)
            self.vol.append(self.vol[-1] * (p - 2) // (p - 1))
        self.border = 13  # exp(13) is inside the exact table.
        assert ex(self.border) < limit

    @cache
    def idx(self, x):
        v = ex(x)
        assert v < self.limit and floor(v) == floor(v.upper())
        return bisect_right(self.ps, floor(v))

    @cache
    def vol_lower(self, z):
        k = self.idx(min(z, self.border))
        out = arb(self.vol[k]) / S
        if z > self.border:
            # -log(1-1/(p-1)) <= 1/(p-2) <= (1/p)/(1-2/e^13).
            out *= (-self.harm(self.border, z) / (1 - 2 / ex(self.border))).exp()
        return out.lower()

    @cache
    def harm(self, l, r):
        assert l >= Q("3.2") and r >= l
        if r <= self.border:
            # rational logs are nonzero, hence their exponentials are not integral
            return arb(self.s1[self.idx(r)] - self.s1[self.idx(l)]) / S
        if l < self.border:
            return self.harm(l, Q(self.border)) + self.harm(Q(self.border), r)
        base = (A(r) / A(l)).log()
        left, right = ex(-l / 2), ex(-r / 2)
        error = (3 * (A(l) * left + A(r) * right) / 25).min(
            (A(l) * left + A(r) * right + A((r - l) * (l + 1)) * left) / 25
        )
        return (base + error).upper()

    @cache
    def spacing(self, l, r):
        """Off-diagonal coefficient for odd progressions, both orientations."""
        h = self.harm(l, r)
        if r <= self.border:
            i, j = self.idx(l), self.idx(r)
            direct = 2 * (ex(r / 2) * (self.s2[j] - self.s2[i]) / S - (j - i))
            return h, direct.max(ZERO).min(h * (ex(r) - ex(l)) / 2)
        # Break only the top of a wide window; sqrt(U p)-p peaks at p=U/4.
        cuts = [r]
        for j in range(1, 65):
            point = r - Q(j, 8)
            if point <= l:
                break
            cuts.append(point)
        cuts.append(l)
        off = ZERO
        log4 = arb(4).log()
        for u, v in zip(cuts[1:], cuts):
            # maximum in closed interval by projecting U/4, in logs
            m = (A(r) - log4).min(A(v)).max(A(u))
            mx = ((A(r) + m) / 2).exp() - m.exp()
            off += 2 * self.harm(u, v) * mx
        return h, off.min(h * (ex(r) - ex(l)) / 2).upper()


if __name__ == "__main__":
    cells = read_cells()
    x = arb(4 * 10**18).log()
    assert A("42.83") < x < A(43)
    print("closed cells", len(cells), "joins", len(cells) - 1, "log(4e18)", x)
    threshold = ex(Q("42.83"))
    first_even = 2 * ceiling(threshold / 2)
    assert first_even - 2 < threshold < first_even
    overlap = (4 * 10**18 - first_even) // 2 + 1
    assert overlap == 5644091069572089
    print("first even integer in analytic range", first_even, "even integers in overlap", overlap)
    for c in cells:
        gg = geometry(c)
        for row in c.rows:
            kk = levels(c, row)
            assert len(kk) == 1 or len(kk) == len(gg)
    print("all logged capacities and nominal cutoffs checked")
