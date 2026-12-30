"""Exact integer checks for JOINT.md. Python 3.10+, standard library only."""
from fractions import Fraction
from itertools import combinations
from math import comb


def need(test, message):
    if not test:
        raise ValueError(message)


def splits(k):
    # Choose one side by how many of its qubits lie in each time half.
    result = []
    for d in range(k):
        size = k-d
        both = sum(comb(k,i)*comb(k,size-i) for i in range(1,size))
        # Two time orders. For d=0 unordered sides divide by two,
        # but the two noisy observations restore that factor.
        result.append(2*both)
        need(both == comb(2*k,size)-2*comb(k,size), "split count")
    return result


def direct(k, u, v, rate, protected):
    """Two data intervals of a length-2k repetition code.

    Compute both exact MAP failure polynomials to order K=k*u+v for
    p=t**u, q=rate*t**v. Read adjacent XORs three times, except the
    central XOR twice. A third central copy removes the exceptional pair.
    No logical or ambiguous supports enter the decoder.
    """
    n = 2*k
    K = k*u+v
    widths = [3 if protected or i != k-1 else 2 for i in range(n-1)]
    m = sum(widths)
    synd = []
    for x in range(1<<n):
        s = 0
        for i,b in enumerate(widths):
            s = (s<<b) | ((((x>>i)^(x>>(i+1)))&1)*((1<<b)-1))
        synd.append(s)
    num, den = rate.numerator, rate.denominator
    scale = den**(K//v)
    def mass(i,j,noisy):
        # Binomial expansion through K inclusive, scaled to integers.
        out = [0]*(K+1)
        for ii in range(i,min(2*n,K//u)+1):
            for jj in range(j,min(m if noisy else 0,(K-u*ii)//v)+1):
                out[u*ii+v*jj] += ((-1)**(ii+jj-i-j) * comb(2*n-i,ii-i)
                    * comb(m-j,jj-j)*num**jj*(scale//den**jj))
        return out
    def add(table, key, cl, vec):
        if key not in table:
            table[key] = [[0]*(K+1),[0]*(K+1)]
        dest = table[key][cl]
        for l,value in enumerate(vec):
            dest[l] += value
    def loss(table):
        total = [0]*(K+1)
        for pair in table.values():
            # Lexicographic order of coefficients is exact as t goes to 0+.
            for l,x in enumerate(min(pair)):
                total[l] += x
        return total
    masks = [[sum(1<<i for i in ids) for ids in combinations(range(m),j)]
             for j in range(K//v+1)]
    noisy, ideal = {}, {}
    for i in range(min(2*n,K//u)+1):
        perf = mass(i,0,False)
        reps = [mass(i,j,True) for j in range((K-i*u)//v+1)]
        for ids in combinations(range(2*n), i):
            evt = sum(1<<b for b in ids)
            x, x2 = evt & ((1<<n)-1), evt>>n
            final = x ^ x2
            # One physical bit and the final adjacent XORs determine the word.
            key = (synd[final]<<m) | synd[x]
            add(ideal,key,final&1,perf)
            for j,vec in enumerate(reps):
                for err in masks[j]:
                    add(noisy,key^err,final&1,vec)
    return [Fraction(x-y,scale) for x,y in zip(loss(noisy),loss(ideal))]


def main():
    counts = splits(12)
    need(counts[:2]==[5408308,4992240] and counts[-1]==0,"BB360 coefficients")
    need(180*sum(counts[:2])==1872098640,"BB360 equal-rate coefficient")
    print("BB360 counts B and A_1 through A_11:", *counts)
    print("BB360 equal-rate, X-only excess per round:",180*sum(counts[:2]))
    cases = [(3,1,1,Fraction(1,2)),(3,1,1,1),(3,1,1,2),
             (3,1,2,1),(3,1,3,1),(3,2,3,1),(4,1,2,1)]
    for k,u,v,rate in cases:
        for covered in (False,True):
            delta = direct(k,u,v,rate,covered)
            terms = splits(k)
            expected = terms[0]*rate
            if v%u==0 and v//u < k:
                expected += terms[v//u]*min(1,rate**2)
            if covered:
                expected = 0
            need(not any(delta[:-1]) and delta[-1]==expected, (k,u,v,rate,delta,expected))
            print("Exact MAP n=%d p=t^%d q=%s*t^%d middle copies=%d excess at t^%d: %s" %
                  (2*k,u,rate,v,2+covered,k*u+v,delta[-1]))
    print("PASS")


if __name__=="__main__":
    main()
