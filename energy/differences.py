"""Verify the hypotheses of the cap-four lemma. Uses only Python's standard library."""
from itertools import permutations


def add(a, b):
    return ((a[0]+b[0]) % 30, (a[1]+b[1]) % 6)


A = ((9, 0), (0, 1), (0, 2))
B = ((0, 3), (25, 0), (26, 0))
D = {add(a, (-b[0], -b[1])) for T in (A, B) for a, b in permutations(T, 2)}
if len(D) != 12 or (0, 0) in D:
    raise ValueError("Nonunique or zero difference")
print("d    common neighbors of 0,d    common neighbors of 0,2d")
for d in sorted(D):
    twice = add(d, d)
    one = D & {add(d, v) for v in D}
    two = D & {add(twice, v) for v in D}
    if len(one) != 2 or twice in D or two != {d}:
        raise ValueError(("Local hypothesis fails", d))
    print(6*d[0]+d[1], sorted(6*x+y for x, y in one), sorted(6*x+y for x, y in two))
print("All 12 differences pass. The lemma gives a lower bound of 5.")
