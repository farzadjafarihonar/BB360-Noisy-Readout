"""Light stabilizers and tight readout budgets, stdlib Python 3.10+."""
from collections import Counter
from itertools import combinations
from math import comb

def require(test, name):
    if not test:
        raise ValueError(name)

def idx(x, y):
    return 6*(x%30) + (y%6)

def pos(q, x, y):
    return (q//180)*180 + idx((q%180)//6+x, q%6+y)

def bits(v):
    while v:
        t = v & -v
        yield t.bit_length()-1
        v -= t

def mask(it):
    return sum(1<<q for q in it)

A = ((9,0),(0,1),(0,2))
B = ((0,3),(25,0),(26,0))
rows = [mask(pos(q,-x,-y) for x,y in B) | (mask(pos(q,-x,-y) for x,y in A)<<180)
        for q in range(180)]
# HX times a Z error
columns = [mask(pos(q%180,-x,-y) for x,y in (A if q<180 else B)) for q in range(360)]
neighbors = [mask(q for q,v in enumerate(columns) if v>>j&1) for j in range(180)]

def image(e):
    v=0
    for q in bits(e):
        v ^= columns[q]
    return v

def enumerate_small(cap):
    # At a nonzero syndrome, each extension must add a qubit at the
    # chosen violated check. Use its first such qubit to split siblings.
    hits = set()
    def visit(selected, forbidden, s, left):
        if not s:
            hits.add(selected)
            return
        if not left or s.bit_count()>3*left:
            return
        # A packing of disjoint rows gives an additional lower bound.
        block = 0
        need = 0
        choices = None
        for j in bits(s):
            options = neighbors[j] & ~forbidden
            if not options:
                return
            if not options & block:
                block |= options
                need += 1
                if need>left:
                    return
            if choices is None or options.bit_count()<choices.bit_count():
                choices = options
        for q in bits(choices):
            forbidden |= 1<<q
            visit(selected | (1<<q),forbidden,s^columns[q],left-1)
    for q in (0,180):
        visit(1<<q,1<<q,columns[q],cap-1)
    return {mask(pos(q,x,y) for q in bits(v)) for v in hits
            for x in range(30) for y in range(6)}

def small_checks():
    require(all(image(r)==0 and r.bit_count()==6 for r in rows),"bad generators")
    require(len(set(rows))==180,"duplicate generators")
    # Stopping at a zero residual retains all indecomposable words.
    # A missing word of weight <=14 must be a disjoint sum of two
    # weight-6 words (minimum 6, no weight 8). Restore all such pairs.
    words = enumerate_small(14)
    require({v for v in words if v.bit_count()<=9} == set(rows),"small words")
    two = {a^b for a,b in combinations(rows,2)}
    words.update(two)
    require({v for v in words if v.bit_count()<=11} <= set(rows)|two,"pair bound")
    bound = set(rows)|two
    for v in words-bound:
        require(any((v^r) in two for r in rows),"triple bound")
    hist = Counter(e.bit_count() for e in words)
    require(hist=={6:180,10:1080,12:15390,14:9720},"unexpected spectrum")
    print("Nonidentity Z stabilizers through weight 14",sorted(hist.items()))

    # Mixed Pauli: take each Z support and one representative of each
    # translated X orbit. Duality is inversion and exchange of blocks.
    def cost(v):
        return 1 if v.bit_count()==6 else (2 if v in two else 3)
    seen=set()
    counts=Counter()
    for v in words:
        if v in seen:
            continue
        orbit={mask(pos(q,x,y) for q in bits(v)) for x in range(30) for y in range(6)}
        require(orbit<=words,"translation closure")
        seen.update(orbit)
        xv=mask(180*(1-q//180)+idx(-((q%180)//6),-q%6) for q in bits(v))
        for z in words:
            d=(xv|z).bit_count()
            if d<=14:
                k=cost(v)+cost(z)
                counts[d,k]+=len(orbit)
                require(k <= (2 if d<12 else 3) and d>=10,"mixed support")
    require(counts=={(10,2):1620,(12,2):30780,(14,3):38880},"mixed totals")
    print("Mixed stabilizers by (weight, number of original rows)",sorted(counts.items()))

def translate(block, steps):
    return tuple(pos(q,12*steps,0) for q in block)

def observable(block):
    v=0
    for c in block:
        v ^= rows[c]
    return v

def units(r):
    # One column representative x=0,...,5 per 5-cycle, plus offsets.
    for x in range(6):
        for y in range(0,6,r):
            if r==1:
                yield (idx(x,y),)
            elif r==2:
                yield (idx(x,y),idx(x,y+1))
            else:
                yield (idx(x,y),idx(x,y+1),idx(x+21,y+2))

def verify():
    small_checks()
    cycles = [[idx(x+12*t,y) for t in range(5)] for x in range(6) for y in range(6)]
    edges = [(c[i],c[(i+1)%5]) for c in cycles for i in range(5)]
    full = [e for c in cycles for e in combinations(c,2)]
    def misses(pairs,code):
        return sum(code[i]==code[j] for i,j in pairs)
    for r in (1,2,3):
        blocks = [translate(u,t) for t in [0,2,3,1,4] for u in units(r)]
        # 0 and 2 independent, {0,2,3} leaves 1 and 4 nonadjacent.
        require(sorted(q for block in blocks for q in block)==list(range(180)),"partition")
        require(all(observable(b).bit_count()==[0,6,10,12][r] for b in blocks),"weight")
        code = [0]*180
        for m in range(len(blocks)+1):
            n = r*m
            lower = max(180-2*n,108-n,0)
            require(misses(edges,code)==lower,"logical tradeoff")
            require(misses(full,code)==0 if n>=144 else misses(full,code)>0,"static threshold")
            if m < len(blocks):
                for q in blocks[m]:
                    code[q] |= 1<<m
        print("r =",r,"all prefixes verified. First-order / static thresholds",108//r,144//r)
    for title,pairs,labels in [('logical',edges,[0,1,0,1,2]), ('static',full,[0,1,2,3,4])]:
        code = [0]*180
        for cycle in cycles:
            for c,label in zip(cycle,labels):
                code[c]=label
        require(misses(pairs,code)==0,"dense construction")
        weights = [observable([c for c in range(180) if (code[c]>>b)&1]).bit_count()
                   for b in range(max(labels).bit_length())]
        print("Unrestricted",title,"check weights",weights)
    print("PASS")

if __name__=="__main__":
    verify()
