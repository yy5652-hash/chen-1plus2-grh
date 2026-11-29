"""Check pinned public *data* in memory. No repository Python is loaded or run.

The ordinary terminal error and switched small-prime endpoint are rebuilt.
Lower sieve, half-upper subtraction, finite squares, switched main and switched
character remainder are inputs, printed with directed rounding by the authors.
"""

from bisect import bisect_right
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as F
from functools import cache
from math import isqrt
import re
from urllib.request import urlopen

from flint import arb, ctx, fmpq

BASE = ('https://raw.githubusercontent.com/Our-Proof/'
        'The-global-1-plus-2-Goldbach-conjecture/'
        'd5de7d8279fa276736c7413eae9557bd59670378/')
LIMIT = 10**6
SCALE = 10**68
OUTPUT_SCALE = 10**55


def ball(q):
    q = F(q)
    return arb(fmpq(q.numerator, q.denominator))


def upper(q):
    n = (q * OUTPUT_SCALE).upper().ceil().unique_fmpz()
    assert n is not None
    return F(int(n), OUTPUT_SCALE)


def fetch(path):
    with urlopen(BASE + path, timeout=30) as response:
        return [line.decode().strip() for line in response
                if line.startswith((b'> ', b'[', b'  theta=', b'python '))]


def read_run(i):
    path = f'section-4/runs/{i:03d}.log' if i else 'review/replay/000.log'
    return fetch(path)


class Primes:
    def __init__(self):
        flags = bytearray([1]) * (LIMIT + 1)
        for p in range(2, isqrt(LIMIT) + 1):
            if flags[p]:
                flags[p*p::p] = bytes(1 + (LIMIT - p*p) // p)
        self.primes = [p for p in range(3, LIMIT, 2) if flags[p]]
        self.volume = [SCALE]
        self.inverse_squares = [0]
        for p in self.primes:
            self.volume.append(self.volume[-1] * (p - 2) // (p - 1))
            self.inverse_squares.append(self.inverse_squares[-1] + (SCALE + p*p - 1) // (p*p))

    @cache
    def estimates(self, log_cut, volume):
        x = ball(log_cut).exp()
        if x > LIMIT:
            if volume:
                # Pair every odd n > LIMIT with the preceding even n-1.
                # The smaller factor (n-3)/(n-2) makes a telescoping product.
                return ball(F(self.volume[-1], SCALE)) * ((LIMIT - 2) / (x - 1)).sqrt()
            return 1 / (x - 1)
        n = x.floor().unique_fmpz()
        assert n is not None and x < LIMIT
        j = bisect_right(self.primes, int(n))
        if volume:
            return ball(F(self.volume[j], SCALE))
        return ball(F(self.inverse_squares[-1] - self.inverse_squares[j], SCALE) + F(1, LIMIT))


def options(line):
    opts = {}
    field = ''
    for token in line.split():
        if token.startswith('--'):
            field = token
            opts[field] = []
        elif field:
            opts[field].append(F(token))
    return opts


def param(opts, key, default):
    return opts.get(key, [F(default)])[0]


def field(line, key):
    match = re.search(r'(?:^| )' + re.escape(key) + r'(-?\d+(?:\.\d+)?)', line)
    assert match, (key, line)
    return F(match[1])


def recompute(primes, a, b, opts, header):
    h = param(opts, '--grid-step', F(1, 16) if a < 60 else F(1, 8))
    z = (param(opts, '--z', 0) * a // h) * h
    y = (param(opts, '--y', 0) * a // h) * h
    capacity = param(opts, '--ordinary-level', '.54') * a // h
    square_cut = (capacity // 2) * h
    assert (field(header, 'logz='), field(header, 'logy=')) == (z, y)
    assert z >= 2 and z < y <= capacity * h <= 3*a/5
    assert square_cut >= z and z + 3*y > b
    beta = '--beta-weight' in opts
    v = primes.estimates(z, True)
    tail = primes.estimates(square_cut, False)
    half_exp = (-ball(a)/2).exp()
    normalization, maximum = (6, F(1, 4)) if beta else (2, F(1))
    terminal = ball(3 * normalization * maximum * a) * half_exp
    end = (ball(b) * tail / 3 + terminal) / v
    all_squares = (ball(b) * primes.estimates(z, False) / 3 + terminal) / v
    # One-medium q bins plus at most one zero-medium family group.
    groups = len(opts['--split']) + 2 if '--separate-levels' in opts else 1
    # Every switched cutoff has log <= theta*a/3. Use the largest tested theta.
    assert param(opts, '--switch-ratio', 3) >= 3
    log_s = max(opts['--theta']) * a / 3
    switched = groups * normalization * ball(b) * (ball(log_s-a) * (2 if beta else 1)).exp() / v
    return upper(end), upper(switched), upper(all_squares)


def check_run(primes, lines, expected_command, start):
    command = lines[0].removeprefix('> ')
    assert command == expected_command
    opts = options(command)
    left, stop = opts['--cover']
    assert left == start and opts['--width'][0] > 0
    i, cells = 1, []
    while left < stop:
        right = min(left + opts['--width'][0], stop)
        header = lines[i]
        labels = re.match(r'\[([\d.]+),([\d.]+)\]', header)
        assert labels and [F(s) for s in labels.groups()] == [round(left, 3), round(right, 3)]
        end, switched, all_squares = recompute(primes, left, right, opts, header)
        assert end <= field(header, 'end='), (left, end, header)
        base = field(header, 'lower=') - field(header, 'half-upper=')
        ordinary = base - field(header, 'squares=') - end
        old_margins, new_margins, simple_margins = [], [], []
        i += 1
        while i < len(lines) and lines[i].startswith('theta='):
            row = lines[i]
            assert switched <= field(row, 'endpoint<='), (left, switched, row)
            main, rem = field(row, 'main<='), field(row, 'remainder<=')
            old_margins.append(field(header, 'switch budget=') - main - rem - field(row, 'endpoint<='))
            new_margins.append(ordinary - main - rem - switched)
            simple_margins.append(base - all_squares - main - rem - switched)
            i += 1
        assert old_margins and min(max(old_margins), max(new_margins)) > 0
        cells.append((left, right, max(old_margins), max(new_margins), max(simple_margins)))
        left = right
    assert i == len(lines)
    return cells


def summary(name, cells):
    a, b, old, _, _ = min(cells, key=lambda row: row[2])
    c, d, _, new, _ = min(cells, key=lambda row: row[3])
    print(f'{name}: {len(cells)} cells; printed min {old} on [{a}, {b}]; '
          f'rebuilt min >= {new * 10**15 // 1}/10^15 on [{c}, {d}]')


def main():
    ctx.prec = 272
    commands = fetch('section-4/commands.txt')
    assert len(commands) == 104
    primes = Primes()
    assert len(primes.primes) == 78497
    end, all_cells = F('42.83'), []
    with ThreadPoolExecutor(max_workers=4) as pool:
        for i, lines in enumerate(pool.map(read_run, range(105))):
            expected_command = commands[i-1] if i else lines[0].removeprefix('> ')
            cells = check_run(primes, lines, expected_command, end)
            all_cells.extend(cells)
            end = cells[-1][1]
    assert end == 4600 and len(all_cells) == 2020 and all_cells[0][1] == 43
    summary('bridge', all_cells[:1])
    summary('quadratic middle', [c for c in all_cells if 43 <= c[0] < 106])
    summary('linear middle', [c for c in all_cells if c[0] >= 106])
    print('All independently rebuilt ordinary terminal and switched endpoint charges fit their printed bounds.')
    positive = [c for c in all_cells if c[4] > 0]
    failures = [c for c in all_cells if c[4] <= 0]
    print('Independent estimate for all squares: positive on', len(positive), 'cells.')
    if failures:
        cutoff = failures[-1][1]
        suffix = [c for c in all_cells if c[0] >= cutoff]
        if suffix:
            minimum = min(suffix, key=lambda c: c[4])
            print(f'Contiguous suffix [{cutoff}, 4600]: {len(suffix)} cells; '
                  f'min >= {minimum[4]*10**15//1}/10^15 on [{minimum[0]}, {minimum[1]}].')


if __name__ == '__main__':
    main()
