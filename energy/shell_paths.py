"""Exact path counts for an input catalogue of minimum X orbits.

Python 3.10+ standard library. Run python shell_paths.py path/to/orbits.txt.
Input: 161 lines, one translation representative per line, 24 qubit IDs.
The independent proof in verify_barrier.py does not import this program.
"""
import csv
from collections import Counter
import sys
from pathlib import Path
from verify_barrier import check, checks, extend, idx, support, transpose


def translate(q, a, b):
    side, j = divmod(q, 180)
    x, y = divmod(j, 6)
    return 180 * side + idx(x + a, y + b)


def orbit(qubits):
    return {sum(1 << translate(q, i, j) for q in qubits)
            for i in range(30) for j in range(6)}


def reduce_fully(v, basis):
    for i in sorted(basis, reverse=True):
        if (v >> i) & 1:
            v ^= basis[i]
    return v


def count_orders(cols, cap):
    # Number of paths to each ordered-prefix SET with fixed syndrome.
    # Reverse the last half. Its syndrome agrees with the forward one
    # because the whole support has syndrome zero.
    all_bits = (1 << len(cols)) - 1
    layer = {0: [0, 1]}
    for _ in range(len(cols)//2):
        new = {}
        for a, (s, n) in layer.items():
            for j in support(all_bits ^ a):
                t = s ^ cols[j]
                if t.bit_count() <= cap:
                    b = a | (1 << j)
                    if b in new:
                        new[b][1] += n
                    else:
                        new[b] = [t, n]
        layer = new
        if not layer:
            return 0
    return sum(count * layer[all_bits ^ a][1] for a, (_, count) in layer.items()
               if (all_bits ^ a) in layer)


def main(filename):
    hx, hz = checks()
    cols = transpose(hz, 360)
    other = transpose(hx, 360)
    stabs = extend({}, hx)
    reps = [list(map(int, line.split())) for line in Path(filename).read_text().splitlines()
            if line.strip()]
    check(len(reps) == 161, "expected 161 orbit representatives")
    by_orbit, by_support, by_order = Counter(), Counter(), Counter()
    seen, best, rows = set(), {}, []
    for rep in reps:
        check(len(rep) == len(set(rep)) == 24 and min(rep) >= 0 and max(rep) < 360,
              "bad support")
        subcols = [cols[q] for q in rep]
        syndrome = 0
        for c in subcols:
            syndrome ^= c
        check(not syndrome and len(extend({}, subcols)) == 23, "bad restricted columns")
        check(len(extend({}, [other[q] for q in rep])) == 24,
              "Z normalizer subset on an X support")
        orb = orbit(rep)
        check(seen.isdisjoint(orb), "duplicate orbit")
        seen.update(orb)
        cap = 5
        while not (orders := count_orders(subcols, cap)):
            cap += 1
        by_orbit[cap] += 1
        by_support[cap] += len(orb)
        by_order[cap] += len(orb)*orders
        for v in orb:
            label = reduce_fully(v, stabs)
            check(label, "stabilizer in minimum shell")
            best[label] = min(best.get(label, cap), cap)
        key = min(tuple(support(v)) for v in orb)
        rows.append((" ".join(map(str, key)), len(orb), cap, orders))
    check(len(seen) == 28590 and len(best) == 399, "unexpected shell statistics")
    for title, data in [("orbits", by_orbit), ("supports", by_support),
                        ("ordered_paths_at_each_support_minimum", by_order),
                        ("logical_classes_by_best_minimum_support", Counter(best.values()))]:
        print(title, dict(sorted(data.items())), file=sys.stderr)
    check(by_orbit == {5: 14, 6: 123, 7: 24}, "unexpected orbit counts")
    check(by_support == {5: 2520, 6: 22020, 7: 4050}, "unexpected support counts")
    check(by_order == {5: 25536430080, 6: 141232185584640, 7: 4168255155655680},
          "unexpected path counts")
    check(Counter(best.values()) == {5: 216, 6: 156, 7: 27}, "unexpected class counts")
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["canonical_zero_based_support", "orbit_size", "monotone_barrier", "orders_per_support_at_barrier"])
    out.writerows(sorted(rows))


if __name__ == "__main__":
    main(sys.argv[1])
