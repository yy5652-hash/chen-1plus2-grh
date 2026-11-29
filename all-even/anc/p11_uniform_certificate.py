"""Guarded driver for the rows covering 42.83 <= log N <= 200.

Every row has one parameter set (a, b, ramp, d) and one final sign test. The
certified inequality is conditional on GRH, like every statement about L.
"""
import argparse
import sys
from fractions import Fraction
from importlib.metadata import version

if not __debug__:
    raise SystemExit("Assertions are part of the certificate: do not use -O.")

from flint import arb, ctx

from p11_uniform_checks import check_inputs
from p11_uniform_profile import certify

SCALE = 10**12
START, STOP = Fraction("42.83"), Fraction(200)

# (G, J, step) for the ordinary sweep, then for the switched sweep.
LOW = (4200, 800, "1.004"), (3300, 680, "1.006")
HIGH = (3300, 700, "1.020"), (2600, 600, "1.030")

# ---- ROW TABLE -------------------------------------------------------------
# lo, hi, a, b, ramp, d, grids, target (units of 10^-12).
# Endpoints and parameters are decimal strings, hence exact rationals.
ROWS = (
    ("42.83", "45",  ".102", ".349", ".012", ".180", LOW,   8_138_695_000),
    ("45",    "48",  ".096", ".349", ".012", ".175", LOW,  11_127_164_000),
    ("48",    "53",  ".100", ".349", ".012", ".175", LOW,  16_814_690_000),
    ("53",    "60",  ".100", ".341", ".012", ".180", LOW,  24_040_969_000),
    ("60",    "80",  ".096", ".341", ".012", ".170", HIGH, 15_206_845_000),
    ("80",    "120", ".096", ".341", ".012", ".170", HIGH, 18_184_738_000),
    ("120",   "200", ".098", ".337", ".012", ".175", HIGH, 19_467_140_000),
)
# ----------------------------------------------------------------------------


def check_rows():
    """The closed rows join at identical rationals and cover [42.83, 200]."""
    position = START
    for lo, hi, a, b, ramp, d, grids, target in ROWS:
        assert all(type(v) is str for v in (lo, hi, a, b, ramp, d))
        assert Fraction(lo) == position < Fraction(hi)
        assert len(grids) == 2 and type(target) is int and target > 0
        position = Fraction(hi)
    assert position == STOP
    # Below 4*10^18 the published Goldbach verification applies; the rows start earlier.
    bridge = arb(4*10**18).log()
    assert bridge*100 > 4283
    print("log(4*10^18) =", bridge.str(12), "> 42.83", flush=True)


def certify_row(row):
    lo, hi, a, b, ramp, d, (ordinary_grid, switched_grid), target = row
    base = tuple(map(Fraction, (lo, hi, a, b, ramp, d)))
    ordinary, ordinary_boxes = certify(*base, *ordinary_grid, "ordinary")
    switched, switched_boxes = certify(*base, *switched_grid, "switch")
    margin = SCALE - ordinary - switched
    print(f"ROW [{lo}, {hi}] a={a} b={b} ramp={ramp} d={d}: "
          f"ordinary<={ordinary} switched<={switched} margin>={margin} "
          f"(units 10^-12) boxes={ordinary_boxes}+{switched_boxes} "
          f"target={target}", flush=True)
    assert margin >= target, (lo, hi, margin, target)
    print(f"CERTIFIED (GRH => positivity) on [{lo}, {hi}]", flush=True)
    return margin


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("rows", nargs="*", type=int,
                        help="row numbers from 1; default: all rows")
    chosen = parser.parse_args().rows or list(range(1, len(ROWS)+1))
    print("python", sys.version.split()[0], "python-flint",
          version("python-flint"), "Arb bits", ctx.prec, flush=True)
    check_rows()
    check_inputs()
    assert all(1 <= k <= len(ROWS) for k in chosen)
    margins = [certify_row(ROWS[k-1]) for k in chosen]
    if chosen == list(range(1, len(ROWS)+1)):
        print(f"ALL {len(ROWS)} ROWS CERTIFIED: they cover [{START}, {STOP}]; "
              f"smallest margin {min(margins)}/10^12", flush=True)


if __name__ == "__main__":
    main()
