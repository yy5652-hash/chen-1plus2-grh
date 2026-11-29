"""Read-only source, author-record and endpoint checks at the P5 snapshot.

This is a text audit, not a Lean elaborator or proof checker. No subprocess,
evaluation, import or build of any public source is used.
"""

from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import re
from shlex import split

SRC = Path(__file__).resolve().parent / "public_src"
LEAN = SRC / "section-2-3-lean"
SNAPSHOT = {
    "Global_1_2.pdf": "9f4c65629f57f742504b2521aec6194ef1c9dc289dab06232aac68fb6ada78a6",
    "section-4/analytic-bounds.pdf": "e97104740052c8fbb1dd9133a6c61bac9d8b5ec18262c36b69687035caa58100",
    "section-4/commands.txt": "5c9a0aad2c6466c602cc1ac8b701b687db42e6deb2a35469601261a66cfcd0ab",
    "section-2-3-lean/verification/sources.sha256": "c8e3260374b34298655ca5cc5c7f8d0014a21285c20a0341912bcea34745e82e",
    "section-2-3-lean/verification/axioms.log": "e15739efab75d68367413ef0486a4ff796bbba238afdf2c72c6075387853fa4d",
    "section-2-3-lean/verification/kernel.log": "1ccdf859b65cfe10f51c4bf47e0c3b7be110419c28bd16e06747a0d0b5715022",
}


def need(condition, message):
    if not condition:
        raise ValueError(message)


def lean_code(source):
    # Blank line comments, nested block comments and ordinary quoted strings.
    # Keep line breaks and ordinary source tokens. This is a lexical search.
    tokens = re.compile(r'/-|-/|--[^\n]*|"(?:\\.|[^"\\])*"|\n', re.DOTALL)
    blocks = re.compile(r'/-|-/|\n')
    pos = depth = 0
    code = []
    while pos < len(source):
        match = (blocks if depth else tokens).search(source, pos)
        stop = match.start() if match else len(source)
        if not depth:
            code.append(source[pos:stop])
        if not match:
            break
        marker = match.group()
        if marker == "/-":
            depth += 1
        elif marker == "-/" and depth:
            depth -= 1
        code.append("\n" * marker.count("\n") + " ")
        pos = match.end()
    need(depth == 0, "unclosed block comment")
    return "".join(code)


def sources():
    for name, digest in SNAPSHOT.items():
        need(sha256((SRC / name).read_bytes()).hexdigest() == digest, f"snapshot {name}")
    manifest = (LEAN / "verification/sources.sha256").read_text().splitlines()
    hashed = set()
    for line in manifest:
        digest, name = line.split(maxsplit=1)
        path = LEAN / name
        need(path.resolve().is_relative_to(LEAN.resolve()), name)
        need(name not in hashed and sha256(path.read_bytes()).hexdigest() == digest, name)
        hashed.add(name)

    modules = {}
    bad = re.compile(r'\b(?:axiom|axioms|sorry|admit|sorryAx|mkSorry|sorry_using|'
                     r'native_decide|ofReduceBool|ofReduceNat|unsafe|implemented_by|extern)\b')
    paths = sorted(LEAN.rglob("*.lean"))
    for path in paths:
        name = path.relative_to(LEAN).with_suffix("")
        code = lean_code(path.read_text())
        # '#print axioms' requests a report from Lean.
        flags = bad.findall(re.sub(r'#print\s+axioms\b', ' ', code))
        need(not flags, f"{name}: review tokens {flags}")
        modules[".".join(name.parts)] = re.findall(r'^\s*(?:public\s+)?import\s+([\w.]+)', code, re.M)

    pending = ["ChenSections.Final"]
    local = set()
    external = set()
    while pending:
        name = pending.pop()
        if name in local:
            continue
        if name not in modules:
            need(not name.startswith("ChenSections."), f"missing local module {name}")
            external.add(name)
            continue
        local.add(name)
        need(name.replace(".", "/") + ".lean" in hashed, f"unhashed main dependency {name}")
        pending.extend(modules[name])
    need("Main" not in external and "ChenSections.CheckedUpstream" not in local, "GRH wrapper")
    need("Main" in modules["ChenSections.CheckedUpstream"], "upstream import")

    axioms = (LEAN / "verification/axioms.log").read_text()
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    records = {}
    for name, deps in re.findall(r'^AUDITED (\S+) \[([^\]]*)\]$', axioms, re.M):
        need(name not in records, name)
        records[name] = {word.strip() for word in deps.split(",") if word.strip()}
        need(records[name] <= allowed, name)
    for section in ("two", "three"):
        for suffix in ("", "_under_grh"):
            name = f"ChenSections.section_{section}{suffix}"
            need(records[name] == allowed, name)
    need(f"AUDIT COUNT {len(records)}" in axioms, "archived axiom total")
    replay = (LEAN / "verification/kernel.log").read_text().splitlines()
    names = {line.removeprefix("replaying ") for line in replay if line.startswith("replaying ")}
    print(f"{len(manifest)} source hashes; {len(paths)} local Lean files lexically scanned")
    print(f"Final import closure: {len(local)} local modules, {len(external)} external boundary imports")
    print("Archived only:", len(records), "allowlisted theorem records,", len(names), "module replays")


def cells():
    section = SRC / "section-4"
    commands = (section / "commands.txt").read_text().splitlines()
    prev = Q(43)
    total = 0
    first = last = None
    for i, cmd in enumerate(commands, 1):
        args = split(cmd)
        j = args.index("--cover")
        left, right = map(Q, args[j+1:j+3])
        width = Q(args[args.index("--width") + 1])
        need(prev == left and left < right and width > 0, f"run {i} cover")
        log = (section / "runs" / f"{i:03d}.log").read_text()
        need(log.splitlines()[0] == "> " + cmd, f"run {i} header")
        rows = re.findall(r'^\[([\d.]+),([\d.]+)\] logz=', log, re.M)
        p = re.search(r'^PASS \[([\d.]+),\s*([\d.]+)\] on (\d+) closed cells\.', log, re.M)
        need(p and (Q(p[1]), Q(p[2]), int(p[3])) == (left, right, len(rows)), f"run {i} record")
        for ltxt, rtxt in rows:
            nxt = min(prev + width, right)
            need(nxt > prev, f"extra row in run {i}")
            # The records display three decimals. They do not determine the rationals.
            need(abs(Q(ltxt)-prev) <= Q(1,2000) and abs(Q(rtxt)-nxt) <= Q(1,2000),
                 f"run {i} interval label")
            pair = (prev, nxt)
            if first is None:
                first = pair
            last = pair
            total += 1
            prev = nxt
        need(prev == right, f"run {i} ended early")
    need(first == (43, Q(345,8)) and last == (4550, 4600), "interface cells")
    need(total == 2019 and prev == 4600, "middle geometry")
    print(f"{len(commands)} command/log pairs, {total} contiguous closed rational cells")
    print("Interface cells [43, 345/8] and [4550, 4600]")


if __name__ == "__main__":
    sources()
    cells()
