"""Causal remeasurement after the current 180 original syndrome bits.

Independent stdlib check for BB360, Python 3.10+. Matrix facts used by
the probability argument are proved separately in TWO_CHECK and JOINT.
This program verifies the finite cover optimization. It enumerates light
Z checks directly, including those not originally listed as generators.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb

HALVES = ((18,24,51,78,84,90,96,111,123,138,144,171),
          (198,200,202,253,254,306,324,325,326,327,328,329))
CAPS = (6,10,12,14)

def check(test, why):
    if not test:
        raise ValueError(why)

def ids(x):
    while x:
        b = x & -x
        yield b.bit_length()-1
        x ^= b

def mask(it):
    return sum(1<<i for i in it)

def pos(i,x,y):
    return i//180*180 + 6*((i%180//6+x)%30) + (i%6+y)%6

def shift(i,t):
    return pos(i,*divmod(t,6))

def img(x, cols):
    s = 0
    for i in ids(x):
        s ^= cols[i]
    return s

A = [(9,0),(0,1),(0,2)]
B = [(0,3),(25,0),(26,0)]
Z = [mask(pos(i,-x,-y) for x,y in B) | mask(pos(i+180,-x,-y) for x,y in A)
     for i in range(180)]
HZ = [mask(i for i,row in enumerate(Z) if row>>j&1) for j in range(360)]
HX = [mask(pos(i%180,-x,-y) for x,y in (B if i>=180 else A))
      for i in range(360)]
EDGES = [mask([i,shift(i,72)]) for i in range(180)]

def light_checks():
    # Enumerate indecomposable zero-X-syndrome sets through weight 14.
    # Anchoring any one qubit in either block costs only translations.
    # At any nonzero residual, complete the first occupied position of
    # a violated row and exclude previous siblings. Stop at zero.
    neighbors = [mask(i for i,v in enumerate(HX) if v>>j&1) for j in range(180)]
    seeds = set()
    def visit(s, used, banned, left):
        if not s:
            seeds.add(used)
            return
        if s.bit_count() > 3*left:
            return
        packing, need, best = 0,0,None
        for j in ids(s):
            avail = neighbors[j] & ~banned
            if not avail:
                return
            if not packing & avail:
                packing |= avail
                need += 1
                if need > left:
                    return
            if best is None or avail.bit_count()<best.bit_count():
                best = avail
        for i in ids(best):
            banned |= 1<<i
            visit(s^HX[i], used|(1<<i), banned, left-1)
    for i in (0,180):
        visit(HX[i],1<<i,1<<i,13)
    words = {mask(shift(i,t) for i in ids(v)) for v in seeds for t in range(180)}
    check({v for v in words if v.bit_count()<=9} == set(Z),"small generators")
    # Through 14 the only decomposable omissions can be disjoint sixes.
    words.update(a^b for a,b in combinations(Z,2))
    hist = Counter(v.bit_count() for v in words)
    check(hist=={6:180,10:1080,12:15390,14:9720},hist)
    # A query separates translated edge t precisely when it meets D_t
    # in odd parity. For a row i this holds on t=i and t=i-72.
    row_sig = [mask((i,pos(i,-12,0))) for i in range(180)]
    signatures = {}
    seen = set()
    for r in (1,2,3):
        for block in combinations(range(180),r):
            v = img(mask(block), Z)
            w = v.bit_count()
            if w > 14:
                continue
            seen.add(v)
            sig = img(mask(block),row_sig)
            check(sig and v in words, "query mismatch")
            if sig not in signatures or w < signatures[sig][0]:
                signatures[sig] = (w,block)
    check(seen == words,"short representations incomplete")
    print("Z checks by physical weight",sorted(hist.items()))
    return signatures

def families():
    # D_t,D'_t solve the same weight-two syndrome on checks t,t+72.
    # A valid current report in a leading 13 versus 11 crossing is
    # the syndrome of a proper subset U with 2..11 sites. The unique
    # minimum-preimage lemma identifies U. Its possible edges are the
    # translations whose half contains U.
    inclusion = [0]*360
    single = set()
    for t in range(180):
        for half in HALVES:
            h = {shift(i,t) for i in half}
            check(img(mask(h),HZ)==EDGES[t],"wrong cut")
            for i in h:
                inclusion[i] |= 1<<t
                for c in ids(EDGES[t]):
                    single.add((i,c))
    check(len(single)==7560,"singleton/report coincidences")
    # Any two disjoint active edges at an invalid original report y
    # force four candidate costs of 6. A connecting edge of the C5
    # then needs six common sites in two adjacent halves, impossible.
    for h in HALVES:
        check(len(set(h) & {shift(i,72) for i in h})==3,"adjacent overlap")
    print("Distinct one-data plus one-report triggers",len(single))
    # Count U by anchoring a containing half at t=0, then divide out
    # the number of containing halves. All objectives are invariant
    # under the simultaneous translation of U, queries and edges.
    families = defaultdict(Counter)
    witnesses = {}
    for h in HALVES:
        for s in range(2,12):
            for U in combinations(h,s):
                allowed = (1<<180)-1
                for i in U:
                    allowed &= inclusion[i]
                k = allowed.bit_count()
                check(allowed & 1 and k<=9,"edge family")
                families[allowed][s] += Fraction(180,k)
                witnesses.setdefault(allowed,U)
    return families,witnesses,len(single)

def cover_curve(allowed,signatures):
    # Dynamic programming over subsets of at most nine edges. Discard
    # dominated masks only at a fixed cap. The state is covered edges.
    cuts = {}
    for sig,(w,block) in signatures.items():
        local = sig & allowed
        if local and (local not in cuts or w<cuts[local][0]):
            cuts[local] = (w,block)
    for cap in CAPS:
        options = [v for v in cuts if cuts[v][0]<=cap]
        options = [v for v in options if not any((v|u)==u and v!=u for u in options)]
        states = {0:()}
        misses = [allowed.bit_count()]
        while allowed not in states:
            nxt = dict(states)
            for old,plan in states.items():
                for v in options:
                    nxt.setdefault(old|v,plan+(cuts[v][1],))
            check(len(nxt)>len(states),"no progress")
            states = nxt
            misses.append(allowed.bit_count()-max(x.bit_count() for x in states))
        plan = states[allowed]
        # Independent check of the actual physical observables.
        verified = 0
        for block in plan:
            v = img(mask(block),Z)
            check(v.bit_count()<=cap,"physical cap")
            verified |= mask(t for t in ids(allowed) if (mask(block)&EDGES[t]).bit_count()%2)
        check(verified==allowed,"uncovered edge")
        yield cap,misses,plan

def integer(x):
    check(x==int(x),"fractional orbit count")
    return int(x)

def invalid_stars():
    # Translate the metacheck class to the five rows 0,72,144,36,108.
    # For each observed original word, intersect endpoint sets of all
    # compatible edges. Nonempty intersection means one repeat suffices.
    centers = {}
    light = set()
    for t in (0,72,144,36,108):
        for half in HALVES:
            cols = [HZ[shift(i,t)] for i in half]
            syndromes = [0]
            for col in cols:
                syndromes.extend([s^col for s in syndromes])
            for z in syndromes[1:-1]:
                for i in ids(EDGES[t]):
                    y = z ^ (1<<i)
                    centers[y] = centers.get(y,EDGES[t]) & EDGES[t]
            light.update(s ^ (1<<i) for s in cols for i in ids(EDGES[t]))
    check(all(centers.values()),"invalid record lacks star center")
    check(len(light)*36==7560,"singleton trigger count")
    # Report triggers are events, not just distinct observed words.
    # If an active y has weight two, two faulty reports alone generate
    # it, even when it also has an explanation with one data fault.
    # Test every such event for this class, including singleton + any
    # faulty bit. A unit outside this class cannot yield a hit.
    noisy_data = [col^(1<<i) for col in HZ for i in range(180)
                  if col^(1<<i) in centers]
    noisy_only = {mask(pair) for pair in combinations(range(180),2)
                  if mask(pair) in centers}
    check(len(noisy_data)==len(light) and set(noisy_data)==light,"single hits")
    check(not any(y.bit_count()<2 for y in centers),"unit trigger")
    check(not any(s in centers for s in HZ),"data-only trigger")
    check(noisy_only=={y for y in centers if y.bit_count()==2},"two-bit hits")
    print("Two-report trigger events per sector",36*len(noisy_only),
          "overlap in words with singleton events",36*len(light & noisy_only))
    print("Invalid records per metacheck class, by common endpoints",
          sorted(Counter(v.bit_count() for v in centers.values()).items()))
    check(len(noisy_only)==20 and len(noisy_only & light)==10,"report event totals")
    check(Counter(v.bit_count() for v in centers.values())=={1:70,2:40800},
          "invalid star totals")
    return 36*len(noisy_only),centers

def event_check(stars):
    # Independently apply the trigger test to all pairs of distinct
    # physical fault locations in one depolarizing interval. Test the
    # invalid table for one metacheck class, and all valid two-site
    # triggers. Larger valid subsets have minimum data cost >2.
    valid = {HZ[shift(i,t)]^HZ[shift(j,t)] for t in range(180)
             for h in HALVES for i,j in combinations(h,2)}
    check(len(valid)==7380 and valid.isdisjoint(stars),"valid trigger set")
    check(len({x^y for x,y in combinations(HZ,2)})==comb(360,2),
          "distinct pair syndromes")
    # Invert coordinates of the second check sector so the X lookup
    # table can also be used for pure Z observations.
    inv = [pos(0,-(i//6),-i%6) for i in range(180)]
    zcols = [mask(inv[i] for i in ids(c))<<180 for c in HX]
    check(set(zcols)=={v<<180 for v in HZ},"sector duality")
    events = []
    for i,(x,z) in enumerate(zip(HZ,zcols)):
        events.extend([(i,"X",x),(i,"Z",z),(i,"Y",x^z)])
    events.extend((360+i,"R",1<<i) for i in range(360))
    low = (1<<180)-1
    def hit(y):
        x,z = y & low,y>>180
        if bool(x)==bool(z):
            return ""
        word = x|z
        if word in valid:
            return "valid"
        return "invalid" if word in stars else ""
    check(not any(hit(y) for _,_,y in events),"single fault triggers")
    tally = Counter()
    for (i,u,a),(j,v,b) in combinations(events,2):
        if i!=j:
            tag = hit(a^b)
            if tag:
                tally[tag,u+v]+=1
    check(tally=={("invalid","RR"):40,("invalid","XR"):210,("invalid","ZR"):210,
                  ("valid","XX"):7380,("valid","ZZ"):7380},tally)
    print("Both sectors, invalid per class and valid globally",sorted(tally.items()))

def main():
    n_two,stars = invalid_stars()
    event_check(stars)
    signatures = light_checks()
    fam,witnesses,n_single = families()
    worst = {w:(0,None,None) for w in CAPS}
    hist = {w:Counter() for w in CAPS}
    # Coefficients of min((ap)^(12+d),(ap)^(12-d)*q^2) on one sector,
    # for every m. Each U on a surviving edge of size s has C(12,s-d)
    # choices of the late set. Require s>d for an unsynchronized E.
    loss = {w:[[0]*10 for _ in range(10)] for w in CAPS}
    for graph,counts in fam.items():
        for w,misses,plan in cover_curve(graph,signatures):
            if len(plan)>worst[w][0] or (len(plan)==worst[w][0] and witnesses[graph]==(18,78)):
                worst[w] = len(plan),graph,plan
            hist[w][len(plan)] += counts[2]
            for m,left in enumerate(misses):
                if left:
                    for s,mult in counts.items():
                        for d in range(1,s):
                            loss[w][m][d-1] += left*mult*comb(12,s-d)
    for w in CAPS:
        k,g,plan = worst[w]
        check(k=={6:9,10:5,12:3,14:3}[w],"unexpected adaptive cost")
        check(witnesses[g]==(18,78) and g.bit_count()==9 and
              mask(set(i for t in ids(g) for i in ids(EDGES[t]))).bit_count()==18,
              "nine disjoint edges")
        print("Cap",w,"maximum",k,"witness",witnesses[g],"edge indices",list(ids(g)))
        print("  one optimal plan",plan)
        h = {m:integer(v) for m,v in sorted(hist[w].items()) if v}
        print("  two-site valid triggers by minimum cost",h)
        active = sum(m*v for m,v in h.items())
        check(sum(h.values())==7380,"number of valid pair triggers")
        check(active=={6:22680,10:15300,12:11340,14:10800}[w],"valid pair costs")
        print("  valid-data cost",active,"X-only leading mean at q=p",n_two+n_single+active)
        print("  depolarizing leading mean at q=p",2*(n_two+Fraction(n_single,3)+Fraction(active,9)))
        c = [[integer(x) for x in line] for line in loss[w]]
        check(c[0]==[360*(comb(24,12-d)-2*comb(12,12-d)) for d in range(1,11)],
              "uncut coefficients")
        for d in range(1,11):
            # Independent orientation check. Pick the early half in
            # two ways, exclude E concentrated in a single interval.
            check(c[0][d-1]==360*sum(comb(12,s)*comb(12,12+d-s)
                                      for s in range(d+1,12)),"orientation")
        expected={6:[1872098640,57508560,25959960,1904760,1064160,550440,36720,24480,12240,0],
                  10:[1872098640,49011120,24442200,36720,12240,0],
                  12:[1872098640,25784280,1039680,0],14:[1872098640,24955920,36720,0]}
        check([row[0]+(973495440 if m==0 else 0) for m,row in enumerate(c[:k+1])]==expected[w],"adaptive coefficient")
        print("  X-only equal-rate coefficients by budget",
              [row[0]+(973495440 if m==0 else 0) for m,row in enumerate(c[:k+1])])
        for m,row in enumerate(c[:k+1]):
            print("  m =",m,"A1..A10 all edges",*row)
    print("PASS")

if __name__=="__main__":
    main()
