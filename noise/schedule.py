"""Write the optimized schedules to standard output and check all prefixes."""
import csv
from itertools import combinations
from pathlib import Path
import runpy
import sys

base = Path(__file__).resolve().parent
A = runpy.run_path(str(base/"auxiliary.py"))
T = runpy.run_path(str(base/"two_check.py"))
hx,hz,_ = T["build"]()
check = T["check"]
idx = A["idx"]
check(hz == A["rows"],"convention mismatch")

def inverse(i):
    return idx(-(i//6),-(i%6))

def support(sector,block):
    op = 0
    for i in block:
        op ^= (hx if sector=="X" else hz)[i]
    return op

def ids(vector):
    return " ".join(map(str,vector))

def generate():
    writer = csv.writer(sys.stdout,lineterminator="\n")
    writer.writerow(["model","weight_cap","report_no","basis","generator_indices",
                     "physical_qubits","remaining_logical_edges","remaining_static_edges"])
    for model,sectors in (("X_only","Z"),("depolarizing","ZX")):
        cycles = [[180*b+idx(x+12*t,y) for t in range(5)]
                  for b in range(len(sectors)) for x in range(6) for y in range(6)]
        h = len(cycles)
        edges = [(c[i],c[(i+1)%5]) for c in cycles for i in range(5)]
        pairs = [p for c in cycles for p in combinations(c,2)]
        for r,w in ((1,6),(2,10),(3,12)):
            code = [0]*(5*h)
            m = 0
            for t in (0,2,3,1,4):
                for b,basis in enumerate(sectors):
                    for block in A["units"](r):
                        block = A["translate"](block,t)
                        if b:
                            block = tuple(map(inverse,block))
                        physical = support(basis,block)
                        check(physical.bit_count()==w,"physical weight")
                        m += 1
                        for i in block:
                            j = 180*b+i
                            check(code[j]==0,"block collision")
                            code[j] = m
                        left = sum(code[i]==code[j] for i,j in edges)
                        tied = sum(code[i]==code[j] for i,j in pairs)
                        check(left==max(5*h-2*r*m,3*h-r*m,0),"prefix optimality")
                        check((tied==0)==(r*m>=4*h),"static threshold")
                        writer.writerow([model,w,m,basis,ids(block),ids(T["points"](physical)),
                                         left,tied])
            check(all(code) and r*m==5*h,"incomplete partition")

if __name__=="__main__":
    generate()
