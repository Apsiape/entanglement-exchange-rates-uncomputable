"""Exhaust the local factors, compare the clause multiset, and replay the examples."""
import copy
from collections import Counter
from fractions import Fraction as F
import json
from itertools import combinations, product
from math import factorial
from pathlib import Path
import runpy
import subprocess
import sys

HERE = Path(__file__).resolve().parent
api = runpy.run_path(str(HERE / "construction.py"))
bits = (0, 1)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def integer(vals):
    n = 0
    for val in vals:
        n = n*2 + val
    return n


def truth(rule):
    # Independent pointwise meanings of the Boolean relations.
    spec = {
        "same": (2, lambda x, y: x-y == 0),
        "opposite": (2, lambda x, y: x+y == 1),
        "zero": (1, lambda x: x == 0),
        "one": (1, lambda x: x == 1),
        "false": (0, lambda: False),
        "spaced": (2, lambda x, y: x+y <= 1),
        "intersection": (3, lambda x, y, z: z == min(x, y)),
        "diagonal": (3, lambda x, y, z: x+y == 0 or z == x+y-1),
        "expect": (4, lambda x, y, a, b: (x+y, a, b) in
                   [(0, 0, 0), (0, 1, 1)] or x+y == 2 or (x+y == 1 and (a, b) == (y, x))),
        "tick": (4, lambda x, c, y, d: x+c == y+2*d),
        "nand": (3, lambda x, y, z: z == int(sum([x, y]) < 2)),
        "set": (5, lambda m, x, y, z, n: n == max(m, min(x, y, z))),
        "shift": (3, lambda wall, old, new: new == (0 if wall else old)),
    }
    require(set(rule["relations"]) == set(spec), "relation names")
    total = 0
    for name, (arity, accepts) in spec.items():
        table = rule["relations"][name]
        require(len(table) == 2**arity, name + " arity")
        for v in product(bits, repeat=arity):
            require(table[integer(v)] == str(int(accepts(*v))), name + " " + str(v))
            total += 1
    return total


def check_wires(rule):
    """Independently specify every required wire. Equal multisets imply equal conjunctions."""
    names = rule["fields"]
    require(len(names) == 74 and sorted(names.values()) == list(range(9, 157, 2)), "fields")
    require(rule["generators"] == 156, "generator count")
    def at(name, *word):
        return [-i for i in word[::-1]] + [names[name]] + list(word)
    def atom(x):
        return at(x) if isinstance(x, str) else x
    def key(row):
        return json.dumps(row, separators=(",", ":"))
    rows = Counter(map(key, rule["clauses"]))
    def take(relation, *args, when=()):
        row = [[[atom(q), v] for q, v in when], relation, [atom(w) for w in args]]
        k = key(row)
        require(rows[k] > 0, "missing constraint " + k)
        rows[k] -= 1
    def preserve(name, *word, when=()):
        take("same", name, at(name, *word), when=when)
    def end(axis, flag):
        return [(at("w"+str(axis), axis), flag)]
    def setbit(name, value, guards):
        take(["zero", "one"][value], name, when=guards)
    require(rule["reports"] == [at("w1"), at("w12")], "reports")
    take("intersection", "w1", "w2", "w12")
    for n in names.values():
        take("opposite", [n], [n+1])
    for a, b in product(range(1, 6), repeat=2):
        name = "w%d" % a
        if a == b:
            take("spaced", name, at(name, b))
        else:
            preserve(name, b)
        if a < b:
            diag, exp = "d%d%d"%(a,b), "e%d%d"%(a,b)
            take("one", [-a, -b, a, b])
            take("diagonal", name, "w%d"%b, diag)
            take("expect", name, "w%d"%b, exp, at(exp, a, b))
            preserve(diag, a, b)
            for k in set(range(1, 6)) - {a, b}:
                preserve(exp, k)
                preserve(diag, k)
            if b <= 3:
                take("one", [-5-b, 5+a], when=[(diag, 1)])
                take("same", "b%d"%a, "b%d"%b, when=[(diag, 1)])
        if a <= 3:
            g = a+5
            preserve("w%d"%b, g)
            if a != b:
                take("one", [-g, -b, g, b])
                preserve("b%d"%a, b, when=end(b, 0))
            for c in range(b+1, 6):
                preserve("d%d%d"%(b,c), g)
    for a, (rel, args) in enumerate([("one", [[6]]), ("one", [[-8,6,7]]),
                                     ("same", ["b1",[7]]), ("nand", ["b1","b2","b3"]),
                                     ("one", ["b1"])], 1):
        take(rel, *args, when=[("m%dFinal"%a, 1)])
    for name in ["bit", "carry"]:
        take("zero", "inject"+name, when=[("w5", 1)])
        take("same", "flush"+name, "inject"+name+"End", when=[("w5", 1)])
        for phase in ["inject", "flush"]:
            n = phase+name
            take("same", n+"Out", at(n, 5), when=end(5, 0))
            take("same", n+"Out", n+"End", when=end(5, 1))
            preserve(n+"End", 5, when=end(5, 0))
    for phase, incoming in [("inject", 1), ("flush", 0)]:
        setbit(phase+"In", incoming, [("w4", 1)])
        take("same", phase+"In", at(phase+"carry", -4), when=[("w4", 0)])
        take("tick", phase+"bit", phase+"In", phase+"bitOut", phase+"carryOut")

    qs = ["q"+str(i) for i in range(5)]
    markers = ["a1", "a2", "a3"]
    masks = ["m"+str(i) for i in range(1, 6)]
    for n in qs + markers + masks:
        take("zero", n, when=[("w4", 1)])
        take("same", n+"Next", at(n, 4), when=end(4, 0))
    for q, val in zip(qs, [0,1,1,0,1]):
        setbit(q+"Next", val, end(4, 1))
    for m in masks:
        take("same", m+"Next", m+"Final", when=end(4, 1))
        for i in (4, 5):
            preserve(m+"Final", i, when=end(i, 0))
    # Derive successor, marker source and mask destination directly from a unary grammar.
    phases = ["skip"] + list(range(6)) + list(product(masks, markers)) + ["done"]
    for s, digit in product(range(32), bits):
        guard = list(zip(qs, map(int, format(s, "05b")[::-1]))) + [("flushbitEnd", digit)]
        if s >= len(phases) or (phases[s] == 5 and digit):
            take("false", when=guard)
            continue
        phase = phases[s]
        reset, shift, setmask = False, None, None
        if phase == "skip":
            new = 0 if digit else "skip"
        elif phase == "done":
            new = "done"
        elif isinstance(phase, int):
            if digit:
                new = phase + 1
            elif phase:
                reset = True
                new = (masks[phase-1], "a1")
            else:
                new = "done"
        else:
            typ, field = phase
            if digit:
                shift, new = field, phase
            elif field == "a3":
                setmask, new = typ, 0
            else:
                new = (typ, markers[markers.index(field)+1])
        for q, val in zip(qs, map(int, format(phases.index(new), "05b")[::-1])):
            setbit(q+"Next", val, guard)
        for i, a in enumerate(markers, 1):
            if a == shift:
                take("shift", "w"+str(i), at(a, -i), a+"Next", when=guard)
            else:
                take("same", "w"+str(i) if reset else a, a+"Next", when=guard)
        for m in masks:
            if m == setmask:
                take("set", m, *markers, m+"Next", when=guard)
            else:
                take("same", m, m+"Next", when=guard)
    require(not +rows, "unexpected constraints")


def check_ports(rule):
    words = api["words"](rule)
    # Obtain the required words independently of the prefix generator.
    required = {tuple(w) for w in rule["reports"]}
    for guard, _, args in rule["clauses"]:
        for w, _ in guard:
            required.add(tuple(w))
        for w in args:
            required.add(tuple(w))
    require(len(words) == len(required) and set(words) == required, "input word coverage")
    schema = api["port_schema"](words, rule["generators"])
    require(set(schema) == set(range(1, 157)), "generator labels")
    prefixes = set()
    for w in words:
        for k in range(1, len(w)+1):
            prefixes.add(w[:k])
    require(sum(map(len, schema.values())) == len(prefixes), "port count")
    for p in prefixes:
        row = (p, p[:-1]) if p[-1] > 0 else (p[:-1], p)
        require(row in schema[abs(p[-1])], "prefix orientation")
    return len(words), len(prefixes)


def examples():
    # Exhaust a finite set of complete tape programs on named addresses.
    for length in range(2, 130):
        cells = [(0, 0)] * length
        for tick in range(2*length):
            carry = [int(tick < length)] + [v for _, v in cells[:-1]]
            cells = [(x ^ c, x & c) for (x, _), c in zip(cells, carry)]
        require(sum(x * 2**i for i, (x, _) in enumerate(cells)) == length, "length")
        require(not any(c for _, c in cells), "flush")
    for e in range(4):
        gates = [(a, i, j, k) for a in range(1, 6) for i, j, k in product(range(4), repeat=3)
                 if (i+2*j+3*k+a+e) % 3 == 0]
        tape = api["instructions"](e, gates)
        # Sets are the supports of the three shifted indicator functions.
        state, mask, active = 0, set(), [set() for _ in range(3)]
        for digit in tape:
            state, action, fire = api["control"](state, digit)
            if action == "reset":
                active = [{0}, {0}, {0}]
            if action.startswith("shift"):
                i = int(action[-1])-1
                active[i] = {x+1 for x in active[i]}
            if fire:
                mask.update((fire, *address) for address in product(*active))
        require(state == 22 and mask == set(gates), "decoded masks")
    for count in range(1, 17):
        seen = set()
        for i in range(1, count+1):
            law = api["representatives"](i, count)
            require(all(0 < u < 1 and p > 0 for u, p in law), "support")
            require(not seen.intersection(u for u,_ in law), "disjoint supports")
            seen.update(u for u,_ in law)
            require([sum(p*u**k for u,p in law) for k in range(3)] ==
                    [1, F(1,2), F(5,16)], "moments")
            for u,_ in law:
                for high in bits:
                    f, inc = api["coins"](u, high)
                    require(f == (2+u)/4 and inc == tuple(F(2+3*high+j, 8) for j in bits), "coins")
                    f, inc = api["coins"](u, high, True, F(1,32), F(1,8))
                    require(f == (8+u)/16 and inc == ((F(1,32), F(9,256)) if high else
                            (F(1,3), F(2,3))), "growing coins")


def check_evaluation(rule):
    # Exercise the evaluator on isolated clauses, including inactive guards.
    for rel, table in rule["relations"].items():
        arity = len(table).bit_length() - 1
        args = [[i+1] for i in range(arity)]
        guards = [[[arity+1], 0], [[arity+2], 1]]
        probe = dict(relations=rule["relations"], clauses=[[guards, rel, args]])
        for values in product(bits, repeat=arity+2):
            read = lambda word: values[word[0]-1]
            expected = values[-2:] != (0, 1) or table[integer(values[:-2])] == "1"
            require(api["accepts"](probe, read) == expected, "guard or truth index")
    # Both signs of the generator, with a deliberately rejected root report.
    probe = dict(generators=1, reports=[[1], [-1]], relations=rule["relations"],
                 clauses=[[[], "one", [[1]]]])
    x, y = (3, 0), (4, 1)
    colors = {():x, (1,):x, (-1,):y}
    require(api["symbol"](probe, colors) == (3, (1, 0), [(1, (x, x)), (1, (y, x))]),
            "symbol and port order")
    colors[(1,)] = y
    require(api["symbol"](probe, colors) is None, "rejected symbol")


def check(rule):
    total = truth(rule)
    check_wires(rule)
    check_evaluation(rule)
    l, n = check_ports(rule)
    return total, l, n


def families():
    from itertools import permutations
    f = runpy.run_path(str(HERE / "families.py"))
    # All two-bit Boolean challenges and all pairs of permutations on three points.
    words = [(1, -2), (-1, 2, 1)]
    ident = tuple(range(3))
    def compose(x, y):
        return tuple(x[i] for i in y)
    for table in product(bits, repeat=2**len(words)):
        program = f["compile_test"](2, words, lambda v: table[integer(v)])
        for x, y in product(permutations(ident), repeat=2):
            inv = lambda a: tuple(a.index(i) for i in ident)
            images = [compose(x, inv(y)), compose(inv(x), compose(y, x))]
            for i in ident:
                direct = table[integer([int(w[i] == i) for w in images])]
                ps = {0:ident, 1:x, 2:y}
                bs = {}
                for op, a, b, c in program:
                    if op == 1:
                        require(ps[a] == ident, "identity")
                    elif op == 2 and c == 0:
                        ps[b] = inv(ps[a])
                    elif op == 2:
                        ps[c] = compose(ps[a], ps[b])
                    elif op == 3:
                        bs[a] = int(ps[b][i] == i)
                    elif op == 4:
                        bs[c] = int(not (bs[a] and bs[b]))
                    else:
                        require(op == 5 and bs[a] == direct, "word compiler")
    for n in (1, 2, 4, 8):
        operators = set()
        for a, b, sign in product(range(n), range(n), (-1, 1)):
            cols = f["pauli_columns"](n, a, b, sign)
            require(sorted(i for i,_ in cols) == list(range(n)), "translation")
            operators.add(cols)
        require(len(operators) == 2*n*n, "table size")
        for a, b in product(operators, repeat=2):
            comp = tuple((a[j][0], a[j][1]*s) for j, s in b)
            require(comp in operators, "closure")
        for i,j,k,l in product(range(n), repeat=4):
            value = sum(t[j][1] * t[l][1] for t in operators if t[j][0]==i and t[l][0]==k)
            require(n*value == len(operators)*int(i==k and j==l), "entry covariance")
        for a,b in product(range(n), repeat=2):
            require(sum(f["walsh"](a,k)*f["walsh"](b,k) for k in range(n))
                    == n*int(a == b), "Walsh rows")
    for rows in product(range(8), repeat=2):
        for x in range(8):
            require(f["hash_value"](rows, x) == sum(((row & x).bit_count() % 2)*2**i
                    for i,row in enumerate(rows)), "hash")
    for size in range(1, 9):
        for i in range(size):
            for x in range(100*size):
                y = f["fixed_tag"](size, i, x)
                require(0 <= y < 100*size and (x+y) % (100*size) == i, "tag")
    for t, sign in product([F(1,8), F(1,128)], [-1,1]):
        a,b,s = f["signal_projector"](t, sign)
        require(a+b == 1 and a*b*s*s == t-t*t and s == sign, "qubit")
    for length in (2, 3):
        check_design(f["real_design"], 2, length)


def check_design(generate, d, length):
    # B = length * W^* W. A common integer denominator keeps every sum exact.
    n = d * length
    scale = factorial(n) * (n+2) * length * 2**n
    mass = count = 0
    first = [0] * (n*n)
    second = [0] * n**4
    for weight, rows, norm2 in generate(d, length):
        count += 1
        w = weight * scale
        require(w.denominator == 1 and w > 0, "design weight")
        w = w.numerator
        mass += w
        require(norm2 in (1, length) and len(rows) == d, "design shape")
        require(all(len(row) == norm2 for row in rows), "rank")
        require(all(0 <= i < n and a in (-1, 1) for row in rows for i, a in row),
                "signed entries")
        require(len({i for row in rows for i, _ in row}) == d*norm2, "disjoint rows")
        entries = [(n*i+j, (length//norm2)*a*b)
                   for row in rows for (i, a), (j, b) in product(row, repeat=2)]
        for ij, x in entries:
            first[ij] += w*x
            offset = n*n*ij
            wx = w*x
            for kl, y in entries:
                second[offset+kl] += wx*y
    require(count == factorial(n)*(length + 2**n) and mass == scale, "design labels")
    # Compare every entry with the identity and the real second moment (37).
    b1 = F(n*(length-1), (n-1)*(n+2))
    a1 = 1 - 2*b1/n
    for i, j in product(range(n), repeat=2):
        require(first[n*i+j] == scale*int(i == j), "design first moment")
        for k, l in product(range(n), repeat=2):
            value = a1*(i == j and k == l) + b1*((i == k and j == l) + (i == l and j == k))
            require(second[((i*n+j)*n+k)*n+l] == scale*value, "design second moment")


def main():
    rule = json.loads((HERE / "grid.json").read_text(encoding="utf-8"))
    total, l, n = check(rule)
    require(rule == json.loads(json.dumps(api["compile_rule"]())), "compiler and grid differ")
    print("Local rule:", len(rule["clauses"]), "clauses,", total, "Boolean rows, 64 control cases")
    print("Ports:", l, "words,", n, "prefix extensions")
    patch = json.loads((HERE / "broken.json").read_text(encoding="utf-8"))
    altered = copy.deepcopy(rule)
    key, i = patch["relation"], integer(patch["arguments"])
    old = altered["relations"][key]
    altered["relations"][key] = old[:i] + str(patch["replace_with"]) + old[i+1:]
    try:
        check(altered)
    except ValueError as exc:
        require(str(exc).startswith("tick "), "unexpected failure")
        print("Rejected broken transition:", exc)
    else:
        raise RuntimeError("corruption passed")
    examples()
    families()
    print("Counter, mask, word, signal and real-design examples (2x2, 2x3) passed.")
    require(__debug__, "run without optimization")
    transcripts = {}
    for name in ("vectors", "entropies", "enumerate_checks", "formula_checks"):
        data = subprocess.check_output([sys.executable, "-I", "-B", str(HERE / (name+".py"))])
        expected = (HERE / "expected" / (name+".out")).read_bytes()
        transcripts[name] = data.splitlines()
        require(transcripts[name] == expected.splitlines(), name + " transcript")
        print(name, "matched")
    for left, right in (("vectors", "entropies"), ("enumerate_checks", "formula_checks")):
        require(transcripts[left] == transcripts[right], left + " and " + right + " disagree")
    print("Both transcript pairs agree.")
    print("All checks passed.")


if __name__ == "__main__":
    main()
