"""Verify the explicit rank-minimal BB360 measurement basis. Standard library only."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import runpy

here = Path(__file__).resolve().parent
T = runpy.run_path(str(here/"two_check.py"))
points, mask, check = T["points"], T["mask"], T["check"]
hx,hz,original = T["build"]()


def dual(i):
    x,y = divmod(i,6)
    return 6*((-x)%30)+(-y)%6


def xor(rows,ids):
    v = 0
    for i in ids:
        v ^= rows[i]
    return v


def rank_and_inverse(measured, old):
    """Express every original check as a parity of new rows."""
    basis = {}
    for i,row in enumerate(measured):
        v,r = row,1<<i
        while v:
            k = v.bit_length()-1
            if k not in basis:
                basis[k] = (v,r)
                break
            u,s = basis[k]
            v ^= u
            r ^= s
        check(v,"dependent basis row")
    inv = []
    for row in old:
        v,r = row,0
        while v:
            u,s = basis[v.bit_length()-1]
            v ^= u
            r ^= s
        check(xor(measured,points(r))==row,"inverse mismatch")
        inv.append(r)
    return inv


def columns(rows):
    return [mask(i for i,row in enumerate(rows) if row>>q&1) for q in range(360)]


def shell():
    answer = set()
    for line in (here.parent/"distance/orbits24.txt").read_text().splitlines():
        x = mask(map(int,line.split()))
        check(x.bit_count()==24 and xor(original,points(x))==0,"bad shell")
        answer.update(T["shift"](x,t) for t in range(180))
    check(len(answer)==28590,"shell size")
    return sorted(answer)


def inspect(L, cols):
    # Quotient the 174-bit report space by the span of columns on L.
    # A nonzero image of weight 1 or 2 exists exactly if some reduced
    # unit is zero or two reduced units coincide. Untouched units are free.
    touched = 0
    piv = {}
    for q in L:
        v = cols[q]
        touched |= v
        while v:
            j = v.bit_length()-1
            if j in piv:
                v ^= piv[j]
            else:
                piv[j] = v
                break
    check(len(piv)==23,"wrong restricted rank")
    # Process pivots from low to high. Replace a pivot unit by the
    # XOR of the earlier reduced units in its equation.
    normal = {}
    for i in points(touched):
        if i not in piv:
            normal[i] = 1<<i
        else:
            normal[i] = xor(normal, points(piv[i]^(1<<i)))
    residues = set(normal.values())
    check(0 not in residues and len(residues)==len(normal),"short image on "+str(L))


def verify(name, expected):
    blocks = [tuple(map(int,t.split())) for t in (here/name).read_text().splitlines()]
    check(len(blocks)==174 and all(1<=len(b)<=2 and all(0<=i<180 for i in b)
                                for b in blocks),"bad blocks")
    Z = [xor(hz,b) for b in blocks]
    X = [xor(hx,map(dual,b)) for b in blocks]
    for rows,old in [(Z,hz),(X,hx)]:
        inv = rank_and_inverse(rows,old)
        check(len(T["span"](old))==174,"base rank")
        print("Rank 174. Reconstructed all",len(inv),"original checks.")
    hist = Counter(v.bit_count() for v in Z)
    check(hist==expected,"weight cap exceeded")
    print("Physical weights",sorted(hist.items()),"incidences",sum(v.bit_count() for v in Z))
    cols,opp = columns(Z),columns(X)
    for i in range(360):
        check(cols[i]==opp[180*(1-i//180)+dual(i%180)],"duality")
        check(cols[i].bit_count()>=3,"weak single site")
    print("Singleton report weights", sorted(Counter(v.bit_count() for v in cols).items()))
    cat = shell()
    witness = False
    for L in cat:
        locs = tuple(points(L))
        inspect(locs,cols)
        if not witness:
            for k in (2,3,4):
                for sub in combinations(locs,k):
                    r = xor(cols,sub)
                    if r.bit_count()==3:
                        print("Weight-three cut. L",*locs)
                        print("Subset",*sub,"reports",*points(r))
                        witness = True
                        break
                if witness:
                    break
    check(witness,"expected matching upper-bound witness")
    print("Every minimum X support has restricted rank 23 and image distance at least three.")
    print("Supports per sector:",len(cat),"opposite sector verified by explicit duality.")
    print("PASS")


if __name__=="__main__":
    verify("basis.txt",{6:6,10:168})
    verify("basis12.txt",{6:60,10:69,12:45})
