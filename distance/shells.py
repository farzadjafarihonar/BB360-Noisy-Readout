"""Recheck BB360 X-translation representatives and count logical classes,
mixed Pauli operators and uncorrectable erasures. Python 3.10+, standard library.
Run after exhaust.cpp using python shells.py orbits_all.txt orbits24.txt.
"""
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, isqrt
from pathlib import Path


def require(condition):
    if not condition:
        raise ValueError("inconsistent certificate")


def bits(it):
    return sum(1 << i for i in it)


def indices(v):
    while v:
        x = v & -v
        yield x.bit_length() - 1
        v ^= x


def shift(q, x, y):
    return q // 180 * 180 + (q // 6 + x) % 30 * 6 + (q + y) % 6


def dual(q):
    return (1 - q // 180) * 180 + (-(q // 6)) % 30 * 6 + (-q) % 6


A, B = ((9, 0), (0, 1), (0, 2)), ((0, 3), (25, 0), (26, 0))
HZ = [bits(shift(q % 180, x, y) for x, y in (A if q >= 180 else B)) for q in range(360)]
HX = [bits(shift(q % 180, -x, -y) for x, y in (B if q >= 180 else A)) for q in range(360)]
GX = [bits(q for q, h in enumerate(HX) if h >> c & 1) for c in range(180)]
GZ = [bits(q for q, h in enumerate(HZ) if h >> c & 1) for c in range(180)]
TRANS = [[shift(q, *divmod(t, 6)) for q in range(360)] for t in range(180)]


def linear(cols, coords):
    v = 0
    for q in coords:
        v ^= cols[q]
    return v


def reduce_pair(v, e, table):
    # Keep a canonical remainder and a preimage on pivot columns.
    r = 0
    while v:
        i = v.bit_length() - 1
        if i in table:
            p, b = table[i]
            v ^= p
            e ^= b
        else:
            v ^= 1 << i
            r |= 1 << i
    return r, e


def eliminate(items):
    table, kernel = {}, []
    for v, e in items:
        r, b = reduce_pair(v, e, table)
        if r:
            table[r.bit_length() - 1] = r, b
        else:
            kernel.append(b)
    return table, kernel


def quotient(generators):
    table, _ = eliminate((g, 0) for g in generators)
    require(len(table) == 174)
    return [reduce_pair(1 << i, 0, table)[0] for i in range(360)]


LX, LZ = quotient(GX), quotient(GZ)
for cols, gen in [(HZ, GX), (HX, GZ)]:
    require(all(v.bit_count() == 3 for v in cols))
    require(len(set(cols)) == 360)
    require(len({u ^ v for i, u in enumerate(cols) for v in cols[:i]}) == comb(360, 2))
    require(all(not linear(cols, indices(g)) for g in gen))
for q in range(360):
    require(dual(dual(q)) == q)
    require(HX[dual(q)] == bits(dual(c) % 180 for c in indices(HZ[q])))
require(set(GZ) == {bits(dual(q) for q in indices(g)) for g in GX})


def compatible_z(s, w):
    # All Z supports with |support(Z) minus s| <= 27-w.
    table, kernel = eliminate((HX[q], 1 << q) for q in s)
    span = [0]
    for b in kernel:
        span += [v ^ b for v in span]
    yield from span
    by_remainder = defaultdict(list)
    history = []
    for q in range(360):
        if q in s:
            continue
        r, e = reduce_pair(HX[q], 1 << q, table)
        if not r:
            for v in span:
                yield e ^ v
        if w == 24:
            for _, b in by_remainder[r]:
                for v in span:
                    yield e ^ b ^ v
            for r0, q1, b in history:
                for q0, c in by_remainder.get(r ^ r0, ()):
                    if q0 < q1:
                        for v in span:
                            yield e ^ b ^ c ^ v
            history.append((r, q, e))
            by_remainder[r].append((q, e))


def read(name):
    rows = [tuple(map(int, line.split())) for line in Path(name).read_text().splitlines()]
    require(len(rows) == len(set(rows)))
    return set(rows)


def duplicate_count(reps, multiplicity):
    # Same-sector double coverage first becomes possible at 27. Account for
    # all ordered pairs reaching that union size, modulo translations.
    mins = [s for s in reps if len(s)==24]
    all_mins = {bits(tr[q] for q in s) for s in mins for tr in TRANS}
    pairs = Counter()
    for s in mins:
        a = bits(s)
        for b in all_mins:
            v = a | b
            if v.bit_count() != 27:
                continue
            u = tuple(indices(v))
            key = min(bits(shift(q, -(t // 6), -t) for q in u) for t in u)
            pairs[key] += multiplicity[s]
    dist = Counter()
    for key, n in pairs.items():
        s = list(indices(key))
        size = len({bits(tr[q] for q in s) for tr in TRANS})
        m = (1 + isqrt(1 + 4*(n//size))) // 2
        require(size*m*(m-1) == n)
        dist[m] += size
    print("X erasures at 27 with multiple supports (multiplicity, count)", sorted(dist.items()))
    return sum((m-1)*n for m, n in dist.items())


def count(reps):
    classes = {24: Counter(), 26: Counter()}
    orbits, pauli, x_supersets = Counter(), Counter(), Counter()
    multiplicity = {}
    for s in reps:
        w = len(s)
        require(w in classes and tuple(sorted(set(s))) == s and s[0] in (0, 180) and s[-1] < 360)
        require(not linear(HZ, s) and linear(LX, s))
        # A nonempty support has a least translate containing block-origin 0 or 180.
        normalized = [tuple(sorted(shift(q, -(t // 6), -t) for q in s))
                      for t in s if t // 180 == s[0] // 180]
        require(min(normalized) == s)
        period = normalized.count(s)
        mult, rem = divmod(180, period)
        require(not rem)
        multiplicity[s] = mult
        orbits[w, mult] += 1
        local = Counter(linear(LX, (tr[q] for q in s)) for tr in TRANS)
        for label, freq in local.items():
            require(label and freq % period == 0)
            classes[w][label] += freq // period
        for k in range(w, 28):
            x_supersets[k] += mult * comb(360 - w, k - w)
        a = bits(s)
        for b in compatible_z(s, w):
            require(not linear(HX, indices(b)))
            both = bool(linear(LZ, indices(b)))
            u = (a | b).bit_count()
            y = (a & b).bit_count()
            x, z = w - y, b.bit_count() - y
            pauli[u, x, y, z, int(both)] += mult
            if not both:
                pauli[u, z, y, x, 0] += mult
    print("X translation orbits by (weight, orbit size)", sorted(orbits.items()))
    c, d = classes[24], classes[26]
    print("X support totals at 24 and 26", sum(c.values()), sum(d.values()))
    print("X classes with minimum 24, 26, >=28", len(c), len(d.keys() - c.keys()), 4095 - len(c.keys() | d.keys()))
    print("X classes present at 26, of which also at 24", len(d), len(c.keys() & d.keys()))
    print("X weight-26 supports by class minimum 24 or 26", sum(d[a] for a in c), sum(v for a, v in d.items() if a not in c))
    print("logical Paulis modulo phase (weight #X #Y #Z both-logical count)")
    for key, n in sorted(pauli.items()):
        print(*key, n)
    require(not any(key[4] for key in pauli))
    x_supersets[27] -= duplicate_count(reps, multiplicity)
    print("weight   logical-Paulis   X-erasures   both-erasures   total-erasures   optimum-loss mass")
    failures = {}
    for k in range(24, 28):
        x, both = x_supersets[k], 0
        failures[k] = (2 * x - both, x - Fraction(both, 4))
        print(k, sum(n for key, n in pauli.items() if key[0] == k), x, both, *failures[k])
    print("coefficients of p^24 through p^27 for iid flagged erasures")
    for j in range(2):
        print(["uncorrectable", "optimal logical loss"][j], *[
            sum(failures[r][j] * (-1)**(k-r) * comb(360-r, k-r) for r in range(24, k+1))
            for k in range(24, 28)])


if __name__ == "__main__":
    reps = read(sys.argv[1])
    if len(sys.argv) > 2:
        require({s for s in reps if len(s) == 24} == read(sys.argv[2]))
    count(reps)
