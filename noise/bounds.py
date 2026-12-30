"""Integer bounds for unconstrained measurement bases and BB360 repetitions."""
from math import comb
from fractions import Fraction


def volume(n,t):
    return sum(comb(n,j) for j in range(1,min(n,t)+1))


def numerators(n,r,types,d):
    # All bases have 2**r - 1 possible nonzero images of each fixed v.
    full = 2**r - 1
    terminal = sum(comb(n,k)*types**k*volume(r,d-1-k) for k in range(1,d-1))
    print("r",r,"terminal failure bound",float(Fraction(terminal,full)))
    for K in range(d//2, r):
        interior = sum(comb(n,k)*types**k*volume(r,2*K-max(2*k,d))
                       for k in range(1,K))
        if interior+terminal>=full:
            break
        last = K, interior
    K, interior = last
    print("Largest K certified by this count",K,"excess order at least",K+1)
    print("Joint bad bases probability bound",float(Fraction(interior+terminal,full)))
    if not terminal+interior<full:
        raise ValueError("existence bound failed")
    return K+1


def repeat(t):
    # Five-cycle DP, with costs a_i+a_(i+1) >= 2t-1.
    b = 2*t-1
    opt = 5*b
    for first in range(b+1):
        m = {first:first}
        for _ in range(4):
            m = {j:min(v+j for i,v in m.items() if i+j>=b)
                 for j in range(b+1) if any(i+j>=b for i in m)}
        opt = min(opt,min(v for i,v in m.items() if i+first>=b))
    if opt!=5*t-2:
        raise ValueError("five-cycle bound")
    return opt


if __name__=="__main__":
    for r,types in ((174,1),(348,3)):
        if numerators(360,r,types,24)!={174:25,348:46}[r]:
            raise ValueError("unexpected exponent")
    print("Repeated reports per cycle, t=1..12:",*[repeat(t) for t in range(1,13)])
    print("PASS")
