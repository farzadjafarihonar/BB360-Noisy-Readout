"""Reproduce the BB360 linear readout coefficient without an orbit catalogue.

Python 3.10 or later, standard library. The logical-loss interpretation uses
the separately established distance d = 24. This program proves the required
small-syndrome facts directly from the two check polynomials.
"""
from itertools import combinations
from math import comb


def check(ok, message):
    if not ok:
        raise ValueError(message)


def points(value):
    while value:
        bit = value & -value
        yield bit.bit_length() - 1
        value ^= bit


def mask(indices):
    return sum(1 << i for i in indices)


def q(block, x, y):
    return block * 180 + 6 * (x % 30) + y % 6


def move(index, offset):
    b, site = divmod(index, 180)
    i, j = divmod(site, 6)
    a, d = divmod(offset, 6)
    return q(b, i+a, j+d)


def shift(bits, offset):
    return mask(move(i, offset) for i in points(bits))


def add_to_span(v, pivots):
    while v:
        i = v & -v
        if i not in pivots:
            pivots[i] = v
            return True
        v ^= pivots[i]
    return False


def span(vectors):
    pivots = {}
    for v in vectors:
        add_to_span(v, pivots)
    return pivots


def contains(pivots, v):
    return not add_to_span(v, pivots.copy())


def build():
    # Construct rows, then transpose only the matrix measuring X errors.
    hx, hz = [], []
    for i in range(30):
        for j in range(6):
            hx.append(mask([q(0,i+9,j), q(0,i,j+1), q(0,i,j+2),
                            q(1,i,j+3), q(1,i+25,j), q(1,i+26,j)]))
            hz.append(mask([q(0,i,j-3), q(0,i-25,j), q(0,i-26,j),
                            q(1,i-9,j), q(1,i,j-1), q(1,i,j-2)]))
    cols = [mask(i for i, row in enumerate(hz) if row >> k & 1)
            for k in range(360)]
    check(all(c.bit_count() == 3 for c in cols), "bad column weight")
    check(all((r & s).bit_count() % 2 == 0 for r in hx for s in hz),
          "checks do not commute")
    check(len(span(hx)) == len(span(hz)) == len(span(cols)) == 174,
          "unexpected ranks")
    for t in (1,6):
        check({shift(v,t) for v in hx} == set(hx), "bad X translation")
        check(all(shift(cols[k],t) == cols[move(k,t)] for k in range(360)),
              "bad syndrome translation")
    return hx, hz, cols


def syndrome(v, cols):
    s = 0
    for k in points(v):
        s ^= cols[k]
    return s


def enumerate_small(target, hz, cols):
    """Find every minimum solution if the minimum weight is at most 12.

    Choose one unmet parity check and branch on the first selected
    as-yet-available qubit in that row. A greedy packing of disjoint rows
    lower-bounds the number of additions. Stop each branch upon attaining
    its target because a strict superset cannot be minimum.
    """
    rows = [tuple(points(row)) for row in hz]
    intersect = [mask(i for i, r in enumerate(hz) if r & row) for row in hz]
    hits = []
    nodes = 0

    def visit(remaining, residual, selected, unavailable):
        nonlocal nodes
        nodes += 1
        if residual == 0:
            hits.append(selected)
            return
        odd, budget = residual, remaining
        while odd:
            if not budget:
                return
            budget -= 1
            c = (odd & -odd).bit_length() - 1
            odd &= ~intersect[c]
        c = (residual & -residual).bit_length() - 1
        for k in rows[c]:
            bit = 1 << k
            if unavailable & bit:
                continue
            unavailable |= bit
            visit(remaining-1, residual ^ cols[k], selected | bit, unavailable)

    visit(12, target, 0, 0)
    check(hits and all(v.bit_count() == 12 and syndrome(v,cols) == target
                       for v in hits), "missing or lighter syndrome preimage")
    check(len(hits) == len(set(hits)), "duplicate preimage")
    return hits, nodes


def main():
    hx, hz, cols = build()
    image = span(cols)
    stabs = span(hx)
    check(not any(contains(image, 1 << i) for i in range(180)),
          "one-check syndrome exists")
    pairs = {mask((i,j)) for i,j in combinations(range(180),2)
             if contains(image,mask((i,j)))}
    print("Syndrome image rank:", len(image))
    print("Full-image weight-two syndromes:", len(pairs))
    orbits = [{shift(1 | (1 << k), t) for t in range(180)} for k in (36,72)]
    check(len(pairs) == 360 and pairs == orbits[0] | orbits[1],
          "unexpected pair orbit")
    print("Pair orbits represented by {0,36} and {0,72}, 180 pairs each")
    for j in (36,72):
        hits, nodes = enumerate_small(1 | (1 << j), hz, cols)
        print("Pair", (0,j), "minimum 12, preimages", len(hits), "nodes", nodes)
        check(len(hits) == j//36, "unexpected preimage count")
        for v in hits:
            print("  ", *points(v))
    # The second orbit has precisely two pieces, in distinct logical classes.
    a,b = hits
    logical = a ^ b
    check(not (a & b) and logical.bit_count() == 24, "not disjoint")
    check(syndrome(logical,cols) == 0 and not contains(stabs,logical),
          "pair difference is not a logical")
    orbit = {shift(logical,t) for t in range(180)}
    peak = max((logical & shift(logical,t)).bit_count() for t in range(1,180))
    check(len(orbit) == 180 and peak == 9, "unexpected orbit overlap")
    print("Weight-24 logical translates:",len(orbit),"maximum overlap:",peak)
    # Check that the retained graph consists of 36 cycles on five vertices.
    cycles = [[move(6*x+y, 6*(12*t % 30)) for t in range(5)]
              for x in range(6) for y in range(6)]
    check(sorted(v for cycle in cycles for v in cycle) == list(range(180)),
          "vertex partition failed")
    check({mask((u,v)) for cycle in cycles
           for u,v in zip(cycle,cycle[1:]+cycle[:1])} == orbits[1],
          "wrong cycle edge set")
    coefficient = 4 * len(orbit) * (comb(24,12)//2 - 1)
    check(coefficient == 973495440, "unexpected slope")
    print("Excess slope per intermediate round:",coefficient)
    print("Cycle count:",len(cycles),"minimum protected bits:",3*len(cycles))


if __name__ == "__main__":
    main()
