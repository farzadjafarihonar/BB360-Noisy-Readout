"""Exact energy-barrier check, Python 3.10+ standard library.

Run with python verify_barrier.py. Only paths.json is required.
A syndrome bit is a violated member of the full 360-check presentation.
X and Z sectors are checked separately without translation reduction.
"""
from collections import Counter, deque
import json
from pathlib import Path


def check(ok, message):
    if not ok:
        raise ValueError(message)


def idx(x, y):
    return 6 * (x % 30) + (y % 6)


def support(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length() - 1
        bits ^= low


def transpose(rows, ncols):
    cols = [0] * ncols
    for i, row in enumerate(rows):
        for j in support(row):
            cols[j] |= 1 << i
    return cols


def checks():
    # Rows of x^a y^b have their 1 at (i+a, j+b) in row (i,j).
    def matrix(terms):
        return [sum(1 << idx(i+a, j+b) for a, b in terms)
                for i in range(30) for j in range(6)]
    A = matrix([(9, 0), (0, 1), (0, 2)])
    B = matrix([(0, 3), (25, 0), (26, 0)])
    hx = [a | (b << 180) for a, b in zip(A, B)]
    hz = [b | (a << 180) for a, b in zip(transpose(A, 180), transpose(B, 180))]
    check(all(r.bit_count() == 6 for r in hx+hz), "unexpected check weight")
    check(all((r & t).bit_count() % 2 == 0 for r in hx for t in hz),
          "CSS checks do not commute")
    return hx, hz


def remainder(v, basis):
    while v:
        i = v.bit_length() - 1
        if i not in basis:
            break
        v ^= basis[i]
    return v


def extend(basis, rows):
    for v in rows:
        v = remainder(v, basis)
        if v:
            basis[v.bit_length()-1] = v
    return basis


def dual(q):
    block, j = divmod(q, 180)
    x, y = divmod(j, 6)
    return 180 * (1-block) + idx(-x, -y)


def exhaust(columns, stabilizers):
    # A spanning tree of the complete reachable component in the cap-4
    # syndrome graph.  A non-tree edge gives the difference of two paths.
    representatives = {0: 0}
    queue = deque([0])
    hist = Counter()
    distance = {0: 0}
    edges = 0
    cycles = {}
    while queue:
        s = queue.popleft()
        hist[s.bit_count()] += 1
        for q, col in enumerate(columns):
            t = s ^ col
            if t.bit_count() > 4:
                continue
            edges += 1
            v = representatives[s] ^ (1 << q)
            if t not in representatives:
                representatives[t] = v
                distance[t] = distance[s] + 1
                queue.append(t)
            else:
                extend(cycles, [v ^ representatives[t]])
                check(remainder(v ^ representatives[t], stabilizers) == 0,
                      "nontrivial logical cycle under cap 4")
    check(edges % 2 == 0, "odd directed edge count")
    check(not cycles, "cap-4 loop with a nonidentity physical endpoint")
    check(len(representatives) == 8821 and edges == 24480, "cap-4 graph size")
    check(hist == {0: 1, 3: 720, 4: 8100}, "unexpected syndrome histogram")
    return {"vertices": len(representatives), "undirected_edges": edges//2,
            "cycle_image_rank": len(cycles),
            "by_weight": dict(sorted(hist.items())),
            "by_distance_from_zero": dict(sorted(Counter(distance.values()).items()))}


def verify_sector(measured, generated, paths):
    columns = transpose(measured, 360)
    check(all(c.bit_count() == 3 for c in columns), "unexpected column weight")
    basis = extend({}, generated)
    rank = len(basis)
    check(rank == len(extend({}, measured)) == 174, "wrong CSS ranks")
    graph = exhaust(columns, basis)
    # Each stabilizer can be built with peak 5 by alternating its two blocks.
    for row in generated:
        qubits = list(support(row))
        syndrome, profile = 0, []
        for pair in zip(qubits[:3], qubits[3:]):
            for q in pair:
                syndrome ^= columns[q]
                profile.append(syndrome.bit_count())
        check(profile == [3, 4, 5, 4, 3, 0], "invalid generator path")
    check(len(paths) == 12, "need 12 paths")
    for path in paths:
        check(len(path) == len(set(path)) == 24, "not a simple length-24 path")
        v = syndrome = peak = 0
        for q in path:
            check(type(q) is int and 0 <= q < 360, "invalid qubit index")
            v ^= 1 << q
            syndrome ^= columns[q]
            peak = max(peak, syndrome.bit_count())
        check(syndrome == 0 and peak == 5, "invalid endpoint or barrier")
        extend(basis, [v])
    check(len(basis) == 186, "logical endpoints fail to span the quotient")
    return {"stabilizer_rank": rank, "cap_4": graph, "cap_5_logical_rank": len(basis)-rank}


def main():
    paths = json.loads(Path(__file__).with_name("paths.json").read_text(encoding="utf-8"))
    hx, hz = checks()
    x = verify_sector(hz, hx, paths)
    z = verify_sector(hx, hz, [[dual(q) for q in p] for p in paths])
    check(x == z, "unexpected sector asymmetry")
    print(json.dumps({"X": x, "Z": z, "nonidentity_Pauli_classes": (1 << 24) - 1,
                      "physical_centralizer_dimension": 372,
                      "barrier_in_violated_checks": 5}, indent=2))


if __name__ == "__main__":
    main()
