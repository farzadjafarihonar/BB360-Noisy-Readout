"""Exact terminal correction of all patterns of up to eleven faults."""
from pathlib import Path
from itertools import combinations
from collections import Counter
import csv
import runpy
import sys

here = Path(__file__).resolve().parent
P = runpy.run_path(str(here/"verify_terminal.py"))
R = range(180)
check,bits,xor,hx,hz,cols,neg,color = (P[x] for x in
    ("check","bits","xor","hx","hz","cols","negative","color"))


def plans():
    repeats = [(i,) for i in R for _ in range(6+(color(i)==2))]
    yield "X_only",6,[((),b) for b in repeats]
    yield "Pauli",6,[((),b) for b in repeats]+[(tuple(map(neg,b)),()) for b in repeats]
    seed = [tuple(map(int,s.split())) for s in (here/"edges23.txt").read_text().splitlines()]
    check(len(seed)==114 and all(0<=i<j<180 for i,j in seed),"weight-ten seed")
    ten = [((i+t)%180,(j+t)%180) for i,j in seed for t in range(0,180,30)]
    yield "X_only",10,[((),b) for b in ten]
    extra = []
    for c in range(3):
        part = [i for i in R if color(i)==c]
        for i in range(30):
            for d in (0,1,2,3,5,8,12)[:6+(c==2)]:
                extra.append((part[i],part[30+(i+d)%30]))
    yield "X_only",12,[((),b) for b in extra]
    dual = P["mixed_design"]()
    dual = [(x,z) for n,(x,z) in enumerate(dual) if n>=180 or color(x[0])!=1]
    yield "Pauli",10,dual


def check10(blocks):
    adj,pairs=P["graph"](blocks)
    check(max(pairs.values())==1 and Counter(map(len,adj))=={7:126,9:54},"degree")
    for i,j in combinations(R,2):
        common=adj[i]&adj[j]
        check(len(common)<=(2 if j in adj[i] else 3),"co-degree")
        if j in adj[i]:
            check(not any(adj[u]&common for u in common),"four-clique")
    # Three columns with weight-three sum must pairwise overlap, since
    # every two columns overlap on at most one row. Check all candidates.
    near = [set() for _ in cols]
    for i,j in combinations(range(len(cols)),2):
        z = cols[i]&cols[j]
        check(z.bit_count()<=1,"column overlap")
        if z:
            near[i].add(j)
            near[j].add(i)
    for i,ns in enumerate(near):
        for j,k in combinations(ns,2):
            s = cols[i]^cols[j]^cols[k]
            if s.bit_count()==3:
                check(not any(v in adj[u] for u,v in combinations(bits(s),2)),"triple")
    for t in range(5,18):
        mx=max(e for e in range(t*(t-1)//2+1) if 4*e*e<=3*t*t*(t-1))
        check(8*t-2*mx+(t+2)//3>=23,"induced edge bound")


def check12(blocks):
    adj,pairs=P["graph"](blocks)
    side = [set(),set()]
    for i,j in blocks:
        check(color(i)==color(j),"wrong color")
        side[0].add(i)
        side[1].add(j)
    check(not side[0]&side[1] and max(pairs.values())==1,"bipartite")
    check(all(len(adj[i])==6+(color(i)==2) for i in R),"degree")
    check(all(sorted(map(color,bits(c)))==[0,1,2] for c in cols),"parity")
    for i,j in combinations(cols,2):
        if (i^j).bit_count()==4:
            check(len(set(map(color,bits(i^j))))>1,"monochromatic four-set")
    bipartite(adj,side,False)


def bipartite(adj,side,mixed):
    check(max(len(adj[i]&adj[j]) for b in side for i,j in combinations(b,2))<=3,"co-degree")
    for t in range(4 if mixed else 5,23):
        mx=0
        for a in range(2 if mixed else 1,t//2+1):
            b=t-a
            for e in range(a*b+1):
                k,r=divmod(e,b)
                if b*k*(k-1)+2*r*k<=3*a*(a-1):
                    mx=max(mx,e)
        if mixed:
            need=12 if t==4 else (t+5)//6
        else:
            need=(t+2)//3
        check(7*t-2*mx+need>=23,"bipartite bound")


def verify(dest=None):
    P["data_checks"]()
    output=[]
    for model,w,checks in plans():
        two=model=="Pauli"
        target=(13680 if two else 6840)//(12 if two and w==10 else w)
        check(len(checks)==target,"wrong count")
        if w==10 and two:
            adj,pairs=([set() for _ in range(360)],set())
            for (i,), (j,) in checks:
                check((i,j) not in pairs,"mixed duplicate")
                pairs.add((i,j))
                adj[i].add(j+180)
                adj[j+180].add(i)
            check(min(map(len,adj))>=6,"mixed degree")
            bipartite(adj,[range(180),range(180,360)],True)
        elif w==10:
            check10([r for _,r in checks])
        elif w==12:
            check12([r for _,r in checks])
        else:
            check(all(sorted(map(color,bits(c)))==[0,1,2] for c in cols),"colors")
        cx,cz,cy=Counter(),Counter(),Counter()
        for n,(x,z) in enumerate(checks,1):
            a,b=xor(hx,x),xor(hz,z)
            check((a|b).bit_count()==w,"physical cap")
            cx.update(bits(b))
            cz.update(bits(a))
            cy.update(bits(a^b))
            output.append([model,w,n,*(" ".join(map(str,v)) for v in
                          (x,z,bits(a&~b),bits(a&b),bits(b&~a)))])
        check(all(cx[i]==19 for i in range(360)),"X singleton")
        if two:
            check(all(cz[i]==19 and cy[i]>=16 for i in range(360)),"Z or Y singleton")
        print("Distance 23:",model,"weight",w,"extra final reports",len(checks))
    if dest is not None:
        with dest.open("w",encoding="utf-8",newline="") as out:
            w=csv.writer(out,lineterminator="\n")
            w.writerow(["model","cap","report_no","X_rows","Z_rows","X_sites","Y_sites","Z_sites"])
            w.writerows(output)
    print("PASS")


if __name__=="__main__":
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else None)
