"""Verify the fully noisy BB360 final-syndrome designs. Standard Python 3.10+."""
from collections import Counter
import csv
from itertools import combinations
from pathlib import Path
import runpy
import sys

base = Path(__file__).resolve().parent
noise = base.parent / "noise"
T = runpy.run_path(str(noise / "two_check.py"))
aux = runpy.run_path(str(noise / "auxiliary.py"))
check, bits, mask = T["check"], T["points"], T["mask"]
hx,hz,cols = T["build"]()
check(hz == aux["rows"],"matrix convention")
A = ((9,0),(0,1),(0,2))
B = ((0,3),(25,0),(26,0))
R = range(180)


def shift(i,x,y):
    return 6*((i//6+x)%30)+(i%6+y)%6


def color(i):
    return (i//6+i%6)%3


def negative(i):
    return shift(0,-(i//6),-(i%6))


def z_design(cap):
    if cap == 6:
        return [(i,) for i in R for _ in range(6+int(color(i)!=0))]
    if cap == 10:
        return [(i,shift(i,x,y)) for (x,y) in ((0,1),(9,-1),(1,0),(25,-3)) for i in R]
    check(cap==12,"unknown weight cap")
    return [tuple(shift(i,-x,-y) for x,y in shape)
            for shape in (A,B) for i in R for _ in range(1+int(color(i)!=0))]


def mixed_design():
    offsets = [(x+u,y+v) for x,y in A for u,v in B]
    # One row from each sector. X row i and Z row i+offset.
    return [((i,),(shift(i,x,y),)) for k,(x,y) in enumerate(offsets[:7])
            for i in R if k<6 or color(i)!=0]


def xor(rows, block):
    v = 0
    for i in block:
        v ^= rows[i]
    return v


def dependencies():
    pivots = {}
    kernel = [0]
    for i,row in enumerate(hz):
        v,b = row,1<<i
        while v:
            t = v & -v
            if t not in pivots:
                pivots[t]=(v,b)
                break
            u,c = pivots[t]
            v ^= u
            b ^= c
        if not v:
            kernel += [w^b for w in kernel]
    check(len(set(kernel))==64 and all(not xor(hz,bits(w)) for w in kernel),"Z dependencies")
    hist=Counter(w.bit_count() for w in kernel)
    check(hist=={0:1,80:9,90:48,120:6},"dependency spectrum")
    print("Z row dependency weights",sorted(hist.items()))


def data_checks():
    T["main"]()
    aux["small_checks"]()
    dependencies()
    # Inversion of coordinates and exchange of qubit blocks sends Z rows to X.
    inv = [180*(1-j//180)+negative(j%180) for j in range(360)]
    check(all(mask(inv[j] for j in bits(hz[i]))==hx[negative(i)] for i in R),"duality")
    for shape in (A,B):
        check(sorted((x+y)%3 for x,y in shape)==[0,1,2],"colors")


def graph(blocks):
    adj=[set() for _ in R]
    counts=Counter()
    for block in blocks:
        for i,j in combinations(block,2):
            check(i!=j,"repeated vertex")
            adj[i].add(j)
            adj[j].add(i)
            counts[min(i,j),max(i,j)]+=1
    return adj,counts


def check_pure(cap,blocks):
    adj,pairs=graph(blocks)
    degree=Counter(i for b in blocks for i in b)
    if cap==6:
        check(Counter(degree.values())=={6:60,7:120},"repetition counts")
    if cap==10:
        check(max(pairs.values())==1 and all(len(a)==8 for a in adj),"simple degree 8")
        check(all(not (adj[i]&adj[j]) for i,j in pairs),"triangle")
        check(all(shift(i,0,1) in adj[i] and shift(i,1,0) in adj[i] for i in R),"axis cycles")
        for t in range(4,16):
            check(9*t-2*(t*t//4)+(t+2)//3>=24,"induced edge bound")
    if cap==12:
        check(set(degree.values())=={10} and max(pairs.values())==2,"triples")
        for i,j in pairs:
            common=adj[i]&adj[j]
            check(all(not (adj[u]&common) for u in common),"four-clique")
        check(all(shift(i,x,0) not in adj[i] for i in R for x in (6,12)),"two-bit edge")
        check({tuple(sorted(map(negative,b))) for b in blocks}==
              {tuple(bits(c)) for c in cols},"full-copy transpose")


def check_mixed(blocks):
    x=[set() for _ in R]
    z=[set() for _ in R]
    for (i,), (j,) in blocks:
        check(j not in x[i],"parallel edge")
        x[i].add(j)
        z[j].add(i)
    for side in (x,z):
        check(Counter(map(len,side))=={6:60,7:120},"mixed degrees")
        check(max(len(u&v) for u,v in combinations(side,2))<=3,"mixed codegree")
    bounds=[]
    for t in range(4,24):
        emax=0
        for a in range(2,t//2+1):
            b=t-a
            for e in range(a*b+1):
                k,r=divmod(e,b)
                if b*k*(k-1)+2*r*k<=3*a*(a-1):
                    emax=max(emax,e)
        reports=7*t-2*emax
        check(reports+(12 if t==4 else (t+5)//6)>=24,"mixed cut lower bound")
        bounds.append(reports)
    print("Mixed report lower bounds for t=4..23",*bounds)


def verify():
    dest=None
    if len(sys.argv)>1:
        check(len(sys.argv)==3 and sys.argv[1]=="--csv","use --csv output.csv")
        dest=Path(sys.argv[2])
    data_checks()
    plans={}
    for w in (6,10,12):
        blocks=z_design(w)
        check_pure(w,blocks)
        plans["X_only",w]=[((),b) for b in blocks]
        if w==6:
            plans["Pauli",w]=plans["X_only",w]+[(tuple(map(negative,b)),()) for b in blocks]
    plans["Pauli",10]=mixed_design()
    check_mixed(plans["Pauli",10])
    output=[]
    for (model,cap),measurements in plans.items():
        cx,cz,cy=Counter(),Counter(),Counter()
        need=7200//cap if model=="X_only" else 14400//(6 if cap==6 else 12)
        check(len(measurements)==need,"wrong report count")
        for j,(ix,iz) in enumerate(measurements,1):
            u,v=xor(hx,ix),xor(hz,iz)
            check((u|v).bit_count()==cap,"physical weight")
            cx.update(bits(v))
            cz.update(bits(u))
            cy.update(bits(u^v))
            output.append([model,cap,j,*(" ".join(map(str,row)) for row in
                          (ix,iz,bits(u&~v),bits(u&v),bits(v&~u)))])
        check(all(cx[i]==20 for i in range(360)),"X singleton")
        if model=="Pauli":
            check(all(cz[i]==20 and cy[i]>=17 for i in range(360)),"Z/Y singleton")
        print(model,"cap",cap,"extra reports",len(measurements),
              "extra incidences",cap*len(measurements))
    if dest is not None:
        with dest.open("w",encoding="utf-8",newline="") as stream:
            out=csv.writer(stream,lineterminator="\n")
            out.writerow(["model","cap","report_no","X_rows","Z_rows","X_sites","Y_sites","Z_sites"])
            out.writerows(output)
    print("PASS")


if __name__=="__main__":
    verify()
