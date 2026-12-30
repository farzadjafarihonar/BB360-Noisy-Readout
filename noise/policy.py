"""Choose extra noisy checks on the first nonzero vector of original reports.

All CLI row numbers are zero-based. Call choose once, at the first nonzero
round, then use no further extras for the rest of the finite experiment.
"""
from functools import lru_cache
from pathlib import Path
import argparse
import json
import runpy

A = runpy.run_path(str(Path(__file__).with_name("adaptive_products.py")))
bits, mask, shift, img = (A[k] for k in ("ids","mask","shift","img"))
edges, halves, cols = A["EDGES"],A["HALVES"],A["HZ"]
check = A["check"]


def inverse(i):
    return 6*((-(i//6))%30)+(-i)%6


def basis(ids):
    piv = {}
    for q in ids:
        v,x = cols[q],1<<q
        while v:
            a = v&-v
            if a not in piv:
                piv[a] = (v,x)
                break
            u,b = piv[a]
            v,x = v^u,x^b
        check(v,"dependent half")
    return piv


def represent(v,piv):
    x = 0
    while v:
        a = v&-v
        if a not in piv:
            return None
        u,b = piv[a]
        v,x = v^u,x^b
    return x


@lru_cache(maxsize=1)
def bases():
    return [(e,basis(shift(q,e) for q in h)) for e in range(180) for h in halves]


@lru_cache(maxsize=1)
def queries():
    # Build short products directly. Every weight <=14 stabilizer in
    # one sector has a representation by at most three rows (AUXILIARY).
    from itertools import combinations
    sig = [mask((i,A["pos"](i,-12,0))) for i in range(180)]
    result = []
    for k in range(1,4):
        for block in combinations(range(180),k):
            op = img(mask(block),A["Z"])
            if op.bit_count()<=14:
                result.append((op.bit_count(),block,img(mask(block),sig)))
    return result


def cover(graph,cap,limit):
    opts = {}
    for w,block,sig in queries():
        z = graph & sig
        if w<=cap and z:
            opts.setdefault(z,block)
    states = {0:()}
    for _ in range(limit):
        fresh = dict(states)
        for g,plan in states.items():
            for z,block in opts.items():
                fresh.setdefault(g|z,plan+(block,))
        states = fresh
        if graph in states:
            break
    best = max(states,key=lambda x:(x.bit_count(),-len(states[x])))
    return states[best]


def route(y,cap,limit):
    if not y or limit==0:
        return ()
    active,common = 0,None
    for e,piv in bases():
        x = represent(y,piv)
        if x is not None and 2<=x.bit_count()<12:
            active |= 1<<e
        for c in bits(edges[e]):
            x = represent(y^(1<<c),piv)
            if x is not None and 0<x.bit_count()<12:
                common = edges[e] if common is None else common & edges[e]
    if common is not None:
        check(common and not active,"invalid-word ambiguity")
        return ((next(bits(common)),),)
    return cover(active,cap,limit) if active else ()


def choose(z_rows=(),x_rows=(),cap=12,limit=None):
    """z_rows lists negative Z-check outcomes, x_rows negative X checks."""
    z,x = set(z_rows),set(x_rows)
    if any(i<0 or i>=180 for i in z|x) or cap<6 or cap>14:
        raise ValueError("use row indices 0..179 and a weight cap 6..14")
    if limit is None:
        limit = 9 if cap<10 else (5 if cap<12 else 3)
    if limit<0:
        raise ValueError("negative report budget")
    if bool(x)==bool(z):
        return []
    y = mask(z if z else map(inverse,x))
    plan = route(y,cap,limit)
    answer = []
    for block in plan:
        support = img(mask(block),A["Z"])
        physical = list(bits(support))
        if x:
            block = tuple(inverse(i) for i in block)
            physical = sorted(180*(1-i//180)+inverse(i%180) for i in physical)
        answer.append(dict(basis="X" if x else "Z",rows=list(block),qubits=physical))
    return answer


def tests():
    pair = cols[18]^cols[78]
    graph = (0,33,54,60,93,114,120,153,174)
    for cap,count in ((6,9),(10,5),(12,3),(14,3)):
        plan = choose(bits(pair),cap=cap)
        check(len(plan)==count and all(len(q["qubits"])<=cap for q in plan),"plan size")
        check(all(any((mask(q["rows"])&edges[t]).bit_count()%2 for q in plan)
                  for t in graph),"plan missed edge")
        check(len(choose((),map(inverse,bits(pair)),cap))==count,"dual")
        print("Cap",cap,"reports on the nine-edge witness",[q["rows"] for q in plan])
    for i in (0,72):
        r = choose(bits(cols[18]^(1<<i)))
        check(len(r)==1 and r[0]["rows"][0] in (0,72),"one-bit branch")
    check(not choose([0]) and not choose(bits(cols[18])) and not choose([1],[1]),"quiet case")
    print("Witness negative Z rows",*bits(pair))
    print("PASS")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--z",type=int,nargs="*",default=[])
    p.add_argument("--x",type=int,nargs="*",default=[])
    p.add_argument("--cap",type=int,default=12)
    p.add_argument("--limit",type=int)
    p.add_argument("--test",action="store_true")
    args = p.parse_args()
    if args.test:
        tests()
    else:
        print(json.dumps(choose(args.z,args.x,args.cap,args.limit),indent=2))
