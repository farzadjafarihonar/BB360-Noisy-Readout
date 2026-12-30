"""Exact checks for repeated noisy readout. Standard Python 3.10+."""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path

here = Path(__file__).resolve().parent


def require(ok):
    if not ok:
        raise ValueError("certificate mismatch")


def shift(q, t):
    return q//180*180 + 6*((q//6 + t//6) % 30) + (q + t) % 6


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length()-1
        x ^= b


def mask(s):
    return sum(1 << x for x in s)


def column(q):
    shifts = (3, 150, 156) if q < 180 else (54, 1, 2)
    return mask(shift(q % 180, t) for t in shifts)


cols = [column(q) for q in range(360)]


def syn(v):
    r = 0
    for q in bits(v):
        r ^= cols[q]
    return r


def translated(v, t):
    return mask(shift(i, t) for i in bits(v))


def reduce(x, basis):
    v = 0
    while x:
        pivot = x.bit_length()-1
        if pivot not in basis:
            break
        a, b = basis[pivot]
        x ^= a
        v ^= b
    return x, v


def eliminate(L, ignore=0):
    basis = {}
    for q in bits(L):
        r, v = reduce(cols[q] & ~ignore, basis)
        if r:
            basis[r.bit_length()-1] = r, v ^ (1 << q)
    return basis


def read_shell():
    reps = {}
    shell = set()
    for line in (here.parent/'distance'/'orbits24.txt').read_text().splitlines():
        L = mask(map(int, line.split()))
        require(L.bit_count() == 24 and not syn(L))
        orbit = {translated(L, t) for t in range(180)}
        require(not shell.intersection(orbit))
        shell.update(orbit)
        reps[L] = len(orbit)
    require(len(reps) == 161 and len(shell) == 28590)
    return reps, shell

def baseline(reps, shell):
    # First use the two-class formula everywhere. Then account for every
    # exceptional edge whose two endpoints have a common neighbor.
    hist = dict(tuple(map(int, line.split())) for line in
                (here/'degrees.txt').read_text().splitlines())
    require(sum(hist.values()) == comb(24,12)//2 * len(shell))
    estimate = sum(Fraction(m, d) for d,m in hist.items())
    delta, extras = Fraction(), Counter()
    for L, multiplicity in reps.items():
        neighbors = [v for v in shell if (v&L).bit_count() >= 12]
        candidates = {min(v&L, L^(v&L)) for v in neighbors if (v&L).bit_count()==12}
        for e in candidates:
            f = L ^ e
            ne = {e ^ v for v in neighbors if (e & v) == e}
            nf = {f ^ v for v in neighbors if (f & v) == f}
            if not ne.intersection(nf):
                continue
            group = ne | nf
            todo = group.copy()
            sizes = []
            while todo:
                a = next(iter(todo))
                part = {b for b in todo if (a ^ b) not in shell}
                todo -= part
                sizes.append(len(part))
            m = sum(a*b for a,b in combinations(sizes, 2))
            exact = Fraction(len(group)-max(sizes), m)
            delta += multiplicity*(exact - Fraction(1, max(len(ne), len(nf))))
            extras[tuple(sorted(sizes))] += multiplicity
    require(estimate + delta == 26528785860)
    print("Bipartite estimate, correction, exact C:", estimate, delta, estimate+delta)
    print("Edges in multipartite exceptions by class sizes:", dict(sorted(extras.items())))


def low_syndromes(reps):
    small, degrees = [], Counter()
    for L, mult in reps.items():
        basis = eliminate(L)
        require(len(basis) == 23)
        touched = 0
        for q in bits(L):
            touched |= cols[q]
        degrees[touched.bit_count()] += mult
        for d in (1,2):
            for subset in combinations(bits(touched),d):
                rem, D = reduce(mask(subset), basis)
                if rem == 0:
                    require(syn(D)==mask(subset))
                    small.append((L, D, subset))
    require(len(small)==1)
    L,D,pair = small[0]
    require(D.bit_count()==12 and len(pair)==2)
    require(reps[L]==180 and (pair[1]-pair[0])%180 in (72,108))
    edges = {tuple(sorted(shift(i,t) for i in pair)) for t in range(180)}
    require(edges=={tuple(sorted([i,shift(i,72)])) for i in range(180)})
    peak = max((L & translated(L,t)).bit_count() for t in range(1,180))
    require(peak < 12)
    require(min(degrees)==34)
    print("Touched-check counts:", dict(sorted(degrees.items())))
    print("Unique weight-two cut, one representative:", pair)
    print("D =", *bits(D))
    print("L minus D =", *bits(L^D))
    print("Largest nonidentity self-overlap:", peak)
    print("Linear coefficient per interim readout:", 4*len(edges)*(comb(24,12)//2-1))

def protection(shell):
    # A minority class witness. It can be translated to contain any one qubit.
    F = mask([233,60,239,89,54,306,66,93,253,146,104,87])
    E = mask([26,72,79,110,114,152,179,180,185,208,242,243])
    G = mask([152,179,27,72,110,114,355,181,185,180,242,243])
    require(all(v.bit_count()==12 for v in (F,E,G)))
    require((E^F) in shell and (G^F) in shell and E != G)
    require(sum((L&E)==E for L in shell)==1)
    require(syn(F)==syn(E)==syn(G) and (E^G).bit_count()<24)
    require({q//180 for q in bits(F)}=={0,1})
    unguarded = mask(6*x+y for x in range(30) for y in range(6)
                     if x%5+5*((x+y)%3)+15*(y%2) in (0,1,5,27))
    require(unguarded.bit_count()==24)
    require(all(len(eliminate(L,unguarded))==23 for L in shell))
    print("Full-rank mask for every translated support. Unprotected checks:", *bits(unguarded))


if __name__ == '__main__':
    reps, shell = read_shell()
    baseline(reps, shell)
    low_syndromes(reps)
    protection(shell)
