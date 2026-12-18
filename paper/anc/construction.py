"""Finite local test, mask program and port tables. Words act right to left."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
AXES = range(1, 6)
ADDRESS = range(1, 4)
TYPES = range(1, 6)
BITS = (0, 1)


def inverse(word):
    return tuple(-s for s in reversed(word))


def instructions(e, gates):
    """Little-endian tape, with a high one beyond the stop bit."""
    bits = [0] * e + [1]
    for a, i, j, k in gates:
        if a not in TYPES or min(i, j, k) < 0:
            raise ValueError("instruction")
        for r in (a, i, j, k):
            bits.extend([1] * r + [0])
    return bits + [0, 1]


def control(s, b):
    # state 0 skips zeros, 1..6 count 0..5, 7..21 are (type,field), 22 is frozen.
    if s == 0:
        return b, "copy", 0
    if s == 22:
        return s, "copy", 0
    if 1 <= s <= 6:
        if b:
            return (s + 1, "copy", 0) if s < 6 else None
        if s == 1:
            return 22, "copy", 0
        return 7 + 3 * (s - 2), "reset", 0
    if 7 <= s <= 21:
        a, j = divmod(s - 7, 3)
        if b:
            return s, "shift" + str(j + 1), 0
        return (s + 1, "copy", 0) if j < 2 else (1, "copy", a + 1)
    return None


def tables():
    # Flat truth tables with binary arguments in lexicographic order.
    def table(n, fn):
        return "".join(str(int(fn(*v))) for v in product(BITS, repeat=n))
    return {
        "same": table(2, lambda a, b: a == b),
        "opposite": table(2, lambda a, b: a != b),
        "one": "01", "zero": "10",
        "spaced": table(2, lambda a, b: not (a and b)),
        "intersection": table(3, lambda a, b, c: c == a * b),
        "diagonal": table(3, lambda a, b, z: not (a or b) or z == (a == b)),
        "expect": table(4, lambda a, b, x, y:
                        (x == y if not a else True) if a == b else (x == b and x != y)),
        "tick": table(4, lambda x, c, y, z: (y, z) == (x ^ c, x & c)),
        "nand": table(3, lambda a, b, c: c == 1 - a * b),
        "set": table(5, lambda m, a, b, c, n: n == (m | a*b*c)),
        "shift": table(3, lambda wall, left, new: new == (left & (1-wall))),
        "false": "0"
    }


def compile_rule():
    """A conjunction of guarded relations. Only fixed-point queries remain."""
    relations = tables()
    colors = {}
    clauses = []
    # generators 1..5 shift, 6..8 apply an addressed permutation.
    def bit(name, *path):
        first = colors.setdefault(name, 9 + 2 * len(colors))
        return inverse(path) + (first,) + path
    def add(rel, *args, guard=()):
        if len(relations[rel]) != 2 ** len(args):
            raise ValueError("arity")
        clauses.append([list(guard), rel, list(args)])
    def same(name, path, guard=()):
        add("same", bit(name), bit(name, *path), guard=guard)
    def wall(a, *path):
        return bit("w%d" % a, *path)
    def dg(i, j):
        return "d%d%d" % (i, j)
    def boolean(a):
        return bit("b%d" % a)
    for i in AXES:
        add("spaced", wall(i), wall(i, i))
        for j in AXES:
            if i != j:
                same("w%d" % i, (j,))
    add("intersection", wall(1), wall(2), bit("w12"))
    for i, j in combinations(AXES, 2):
        move = (i, j)
        add("one", inverse((j, i)) + move)
        diag, expect = dg(i, j), "e%d%d" % (i, j)
        same(diag, move)
        add("diagonal", wall(i), wall(j), bit(diag))
        add("expect", wall(i), wall(j), bit(expect), bit(expect, *move))
        for k in AXES:
            if k not in (i, j):
                same(diag, (k,))
                same(expect, (k,))
    # Each tick stores before and after bit and outgoing carry.
    for track in ("inject", "flush"):
        for name in ("bit", "carry"):
            before = bit(track + name)
            after = bit(track + name + "Out")
            end = track + name + "End"
            if track == "inject":
                add("zero", before, guard=[(wall(5), 1)])
            else:
                add("same", before, bit("inject" + name + "End"), guard=[(wall(5), 1)])
            add("same", after, bit(track + name, 5), guard=[(wall(5, 5), 0)])
            add("same", after, bit(end), guard=[(wall(5, 5), 1)])
            same(end, (5,), [(wall(5, 5), 0)])
        incoming = bit(track + "In")
        add("one" if track == "inject" else "zero", incoming, guard=[(wall(4), 1)])
        add("same", incoming, bit(track + "carry", -4), guard=[(wall(4), 0)])
        add("tick", bit(track + "bit"), incoming, bit(track + "bitOut"),
            bit(track + "carryOut"))

    # Parser at every tape cell. Negative neighbours read the preceding address.
    state = ["q%d" % j for j in range(5)]
    flags = ["a%d" % i for i in ADDRESS]
    mask = ["m%d" % a for a in TYPES]
    for name in state + flags + mask:
        add("zero", bit(name), guard=[(wall(4), 1)])
        add("same", bit(name + "Next"), bit(name, 4), guard=[(wall(4, 4), 0)])
    for s, b in product(range(32), BITS):
        guard = [(bit(name), (s >> i) & 1) for i, name in enumerate(state)]
        guard.append((bit("flushbitEnd"), b))
        transition = control(s, b)
        if transition is None:
            add("false", guard=guard)
            continue
        target, action, fire = transition
        for j, name in enumerate(state):
            add("one" if (target >> j) & 1 else "zero", bit(name+"Next"), guard=guard)
        for i, name in enumerate(flags, 1):
            dst = bit(name+"Next")
            if action == "reset":
                add("same", wall(i), dst, guard=guard)
            elif action == "shift" + str(i):
                add("shift", wall(i), bit(name, -i), dst, guard=guard)
            else:
                add("same", bit(name), dst, guard=guard)
        for a, name in enumerate(mask, 1):
            if a == fire:
                add("set", bit(name), *(bit(f) for f in flags), bit(name+"Next"), guard=guard)
            else:
                add("same", bit(name), bit(name+"Next"), guard=guard)
    for j, name in enumerate(state):
        add("one" if (22 >> j) & 1 else "zero", bit(name+"Next"), guard=[(wall(4, 4), 1)])
    for name in mask:
        add("same", bit(name+"Next"), bit(name+"Final"), guard=[(wall(4, 4), 1)])
        for k in (4, 5):
            same(name+"Final", (k,), [(wall(k, k), 0)])

    for i in ADDRESS:
        g = i + 5
        for j in AXES:
            same("w%d" % j, (g,))
            if i != j:
                add("one", inverse((j, g)) + (g, j))
                same("b%d" % i, (j,), [(wall(j, j), 0)])
        for j, k in combinations(AXES, 2):
            same(dg(j, k), (g,))
    for i, j in combinations(ADDRESS, 2):
        guard = [(bit(dg(i, j)), 1)]
        add("one", (-(5+j), 5+i), guard=guard)
        add("same", boolean(i), boolean(j), guard=guard)
    tests = [("one", (6,)), ("one", (-8, 6, 7)), ("same", boolean(1), (7,)),
             ("nand", boolean(1), boolean(2), boolean(3)), ("one", boolean(1))]
    for a, test in enumerate(tests, 1):
        add(*test, guard=[(bit("m%dFinal" % a), 1)])
    for first in colors.values():
        add("opposite", (first,), (first+1,))
    return dict(generators=8+2*len(colors), fields=colors,
                reports=[wall(1), bit("w12")], relations=relations, clauses=clauses)


def words(rule):
    out = {tuple(w) for w in rule["reports"]}
    for guard, _, args in rule["clauses"]:
        out.update(tuple(w) for w, _ in guard)
        out.update(tuple(w) for w in args)
    return sorted(out)


def accepts(rule, fixed):
    """fixed(tuple) returns 0 or 1 for a word at the point being tested."""
    for guard, rel, args in rule["clauses"]:
        if all(fixed(tuple(w)) == value for w, value in guard):
            i = 0
            for word in args:
                i = 2*i + int(fixed(tuple(word)))
            if rule["relations"][rel][i] != "1":
                return False
    return True


def port_schema(word_list, g):
    """Pair of prefix keys per comparison, in deterministic order, indexed by generator."""
    result = {i: [] for i in range(1, g+1)}
    prefixes = {tuple(w[:j]) for w in word_list for j in range(1, len(w)+1)}
    for p in sorted(prefixes):
        result[abs(p[-1])].append((p, p[:-1]) if p[-1] > 0 else (p[:-1], p))
    return result


def symbol(rule, colors):
    """Return root identifier, reports and tables, or None for a rejected colour assignment."""
    test = lambda w: int(colors[w] == colors[()])
    if not accepts(rule, test):
        return None
    schema = port_schema(words(rule), rule["generators"])
    ports = [(i, tuple(colors[p[side]] for p in rows))
             for i, rows in schema.items() for side in BITS]
    return colors[()][0], tuple(test(tuple(w)) for w in rule["reports"]), ports


def representatives(i, count):
    if not 1 <= i <= count:
        raise ValueError("table index")
    x = F(i, 4 * (count + 1))
    y = x + F(1, 4)
    mass = (y*y - F(1, 16))/(y*y - x*x)
    return [(F(1, 2)+s*r, p/2) for r, p in ((x, mass), (y, 1-mass)) for s in (-1, 1)]


def coins(value, high, growing=False, tau=None, beta=None):
    """Probability of flag one, then inclusion given flag zero and one."""
    if growing:
        include = (tau, tau*(1+beta)) if high else (F(1, 3), F(2, 3))
        return F(1, 2)+value/16, include
    c = F(5, 8) if high else F(1, 4)
    return F(1, 2)+value/4, (c, c+F(1, 8))


if __name__ == "__main__":
    print(json.dumps(compile_rule(), separators=(",", ":"), sort_keys=True))
