"""Reconstruct twelve low-barrier X paths from the checks alone.

This is a discovery routine. Only the resulting paths are used in the proof.
With no arguments it prints a fresh JSON document. With --compare it checks
that the regenerated paths agree with paths.json.
"""
from collections import deque
from pathlib import Path
import json
import sys
from verify_barrier import check, checks, extend, idx, remainder, support, transpose


def offset(q, t):
    side, j = divmod(q, 180)
    x, y = divmod(j, 6)
    u, v = divmod(t, 6)
    return 180 * side + idx(x+u, y+v)


shift = [[offset(q, t) for q in range(360)] for t in range(180)]
inverse = [idx(-(i // 6), -(i % 6)) for i in range(180)]


def moved(items, t):
    row = shift[t]
    return tuple(row[i] for i in items)


def canonical(s):
    # A lexicographically minimal translate contains the origin.
    # Return its sorted key and the first translation producing that key.
    if not s:
        return (), 0
    return min(((tuple(sorted(moved(s, inverse[j]))), inverse[j]) for j in s),
               key=lambda pair: pair[0])


def candidates(s, neighbors):
    need = (len(s) - 1) // 2  # ceil((|s| + 3 - 5) / 2)
    if need <= 0:
        yield from range(360)
    else:
        counts = {}
        for j in s:
            for q in neighbors[j]:
                counts[q] = counts.get(q, 0) + 1
                if counts[q] == need:
                    yield q


def search():
    hx, hz = checks()
    basis = extend({}, hx)
    cols = []
    for q in range(360):
        i = q % 180
        terms = (54, 1, 2) if q >= 180 else (3, 150, 156)
        cols.append(moved(terms, i))
    check([sum(1 << j for j in c) for c in cols] == transpose(hz, 360), "column convention")
    neighbors = [list(support(r)) for r in hz]
    seen = {(): ((), ())}
    queue = deque([()])
    paths = []
    while queue:
        s, path = seen[queue.popleft()]
        for q in candidates(s, neighbors):
            c = cols[q]
            t = tuple(j for j in s if j not in c) + tuple(j for j in c if j not in s)
            key, a = canonical(t)
            p = moved(path + (q,), a)
            if key not in seen:
                seen[key] = moved(t, a), p
                queue.append(key)
            u, prior = seen[key]
            # Both paths reach the same syndrome. Reversing the second
            # closes a cycle. Include translations that fix the syndrome.
            for h in (u or (0,)):
                if any(shift[h][j] not in u for j in u):
                    continue
                loop = p + moved(reversed(prior), h)
                endpoint = 0
                for bit in loop:
                    endpoint ^= 1 << bit
                if len(loop) == 24 and remainder(endpoint, basis):
                    extend(basis, [endpoint])
                    paths.append(list(loop))
                    if len(paths) == 12:
                        return paths
    raise RuntimeError("no spanning witnesses found")


if __name__ == "__main__":
    result = search()
    if sys.argv[1:] == ["--compare"]:
        expected = json.loads(Path(__file__).with_name("paths.json").read_text(encoding="utf-8"))
        check(result == expected, "different witnesses")
        print("Reconstructed all twelve paths from the check matrices.")
    else:
        print("[\n  " + ",\n  ".join(json.dumps(path, separators=(",", ":"))
                                    for path in result) + "\n]")
