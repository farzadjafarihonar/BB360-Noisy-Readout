# Exact energy barrier and shortest logical paths for the 360-qubit bicycle code

This is a supplementary calculation. The [local obstruction lemma](LOCAL_LEMMA.md) also proves the lower bound from twelve differences and extends it to abelian lifts. Earlier applications of low-energy syndrome components and shortest-path counts include [#614](https://github.com/OpenRSI-Foundation/physics-commons/issues/614) and [#2826](https://github.com/OpenRSI-Foundation/physics-commons/issues/2826) on a different trivariate bicycle code.

## Result and physical convention

For the [[360,12,24]] code with all 180 X checks and all 180 Z checks, assign one unit of energy to each violated check. From the identity, allow one physical X, Y or Z at each step. A qubit may be visited repeatedly. Work modulo global Pauli phase. The barrier of a fixed endpoint is the minimum, over all such paths, of the maximum energy reached.

**Every nonidentity physical Pauli with zero syndrome has barrier exactly 5.** This includes every nonidentity stabilizer and every physical representative of every nontrivial logical Pauli class. The proof uses the check matrices alone. It does not depend on the previously reported distance or the completeness of a list of minimum logical operators.

For shortest logical paths a different picture emerges. Among the 28,590 minimum X supports, only 2,520 admit an ordering that attains the unrestricted barrier of 5 in exactly 24 flips. A further 22,020 need peak 6, and the remaining 4,050 need peak 7 if each qubit in the support must be flipped exactly once. The Z counts agree. Exactly **51,072,860,160** ordered logical paths simultaneously achieve the minimum length and the minimum barrier across both sectors.

These statements refer to the specified check presentation, including its redundant rows. Equivalently, the Hamiltonian is the sum of $(I-S)/2$ over all 360 listed checks $S$. A Hamiltonian with terms $-S$ doubles the energy differences. The calculation does not estimate finite-temperature memory lifetime or circuit-level decoding performance.

## Code and indexing

Over $\mathbb F_2$, label qubits $180b+6i+j$ with block $b=0,1$ and $(i,j)$ on $\mathbb Z_{30}\times\mathbb Z_6$. The row $(i,j)$ of $x^a y^c$ has its single 1 at $(i+a,j+c)$. Set

~~~math
A=x^9+y+y^2,\quad B=y^3+x^{25}+x^{26},\qquad
H_X=[A\ B],\quad H_Z=[B^T\ A^T].
~~~

For a Pauli written $X^u Z^v$ modulo phase, the energy is $|H_Zu|+|H_Xv|$, with Hamming weights over all rows. Both check matrices have rank 174. Their rows commute across sectors. Each sector has a 186-dimensional zero-syndrome space and a 174-dimensional stabilizer subspace. Thus the physical centralizer has dimension 372 and the logical Pauli space has dimension 24. Swapping the two blocks and sending $(i,j)$ to $(-i,-j)$ exchanges the sectors up to a row permutation.

## Why four violations cannot suffice

Consider X errors, with syndrome columns $c_q=H_Z[:,q]$. Build a graph starting at the zero syndrome. From each visited vertex $s$, examine every qubit $q$ and include the edge to $t=s+c_q$ precisely when $|t|\leq4$. Label that edge by the unit physical vector $e_q$. Store a physical vector $r_s$ at each vertex, starting with $r_0=0$ and assigning $r_t=r_s+e_q$ on discovery.

The verifier checks **exact vector equality** $r_t=r_s+e_q$ for every edge, including those to previously visited vertices. Equivalently, it computes the binary rank of all discrepancies $r_t+r_s+e_q$ and checks that this rank is zero before taking any stabilizer quotient. By induction the physical endpoint of any walk from zero must equal the stored vector at its last syndrome. Every walk back to zero therefore ends at the physical identity, however many times it revisits vertices.

The uncompressed search yields the same figures in each sector.

| Reachable vertices | Undirected edges | Weight 0 | Weight 3 | Weight 4 | Rank of discrepancies |
|---:|---:|---:|---:|---:|---:|
| 8,821 | 12,240 | 1 | 720 | 8,100 | 0 |

For a mixed path, project each step onto its X component, deleting idle steps, and separately onto its Z component. A Y contributes a flip in both projections. Neither projected energy can exceed the full energy. A mixed path reaching a nonidentity zero-syndrome endpoint must therefore violate at least five checks at some step.

## Why five violations suffice for every endpoint

For each X generator, sort its three left qubits and three right qubits, then alternate left and right in these orders. The six successive energies are $3,4,5,4,3,0$. The verifier checks this directly for all rows, in both sectors.

The twelve lists in `paths.json` are ordered X flips. Each has 24 distinct entries, zero final syndrome and maximum energy 5. Adjoining their endpoints to the X stabilizers increases the binary rank from 174 to 186. The same statements hold for their block-swapped, inverted Z partners. These checks show that the listed endpoints and generators span their full sector kernels.

Concatenating paths with zero final syndrome preserves the peak bound because starting from a zero-syndrome element leaves every intermediate syndrome unchanged. Taking products of the generators and the twelve paths thus reaches every sector endpoint, and concatenating the two sectors reaches every physical centralizer element. Together with the lower bound this proves the result for all $2^{372}-1$ nonidentity physical endpoints and, in particular, all $2^{24}-1$ nonidentity logical classes.

The witness search in `find_paths.py` grows the syndrome graph under a cap of 5. It identifies translated syndromes and compares paths arriving at the same syndrome after translation. Concatenating one path with the reverse of another gives a closed syndrome walk. The routine retains length-24 walks whose endpoints increase the span. This search stops after finding twelve witnesses. No completeness assumption about that search enters the proof.

## Counting shortest logical paths

This part uses the distance-24 result and a complete list of weight-24 X supports, with one representative per translation orbit. The accompanying distance search can supply that list independently. The independent catalogue also permits a comparison with [Denis Titov’s earlier shell and decoding calculation](https://openrsi.foundation/openrsi-physics/tasks/ctl-bb360-v2/), which reported the 161 orbits, 28,590 X supports and 399 X logical classes.

Any length-24 logical walk must end at physical weight 24, hence must visit 24 different qubits. At least one CSS component of its endpoint is a logical. That component has weight at least 24, so its support is the full endpoint support. For each minimum X support $L$, the verifier checks that $H_X[:,L]$ has full column rank 24. No nonzero Z component on that support can have zero syndrome. Duality handles the other sector. Consequently every shortest logical path is an ordering of a pure X or pure Z minimum support.

For one X support $L$, define $s(U)=\sum_{q\in U}c_q$ for $U\subseteq L$. Given an energy cap $h$, let $f_h(U)$ count the orders of $U$ whose every prefix has energy at most $h$. Then $f_h(\varnothing)=1$. For nonempty sets the last flip gives

~~~math
f_h(U)=\mathbf 1_{|s(U)|\leq h}\sum_{q\in U}f_h(U\setminus\{q\}).
~~~

Since $s(L)=0$, the syndrome of a prefix equals that of its complement. Split an ordering at 12 steps and read the last half backwards. The exact count of admissible full orders is

~~~math
N_h(L)=\sum_{U\subseteq L,\ |U|=12} f_h(U) f_h(L\setminus U).
~~~

Each ordered walk is counted once. Reversals are distinct. The first $h\geq5$ with $N_h(L)>0$ is the support’s minimum peak for monotone paths. Translations preserve the counts. The program expands each orbit, checks disjointness and computes logical classes by full reduction modulo the X stabilizers. The class column below uses the best peak among that class’s weight-24 supports.

| Minimum peak | X orbits | X supports | X classes by best peak | X orders at each support’s own minimum peak |
|---:|---:|---:|---:|---:|
| 5 | 14 | 2,520 | 216 | 25,536,430,080 |
| 6 | 123 | 22,020 | 156 | 141,232,185,584,640 |
| 7 | 24 | 4,050 | 27 | 4,168,255,155,655,680 |

The 183 X classes in the last two rows have length-24 representatives but require more than 24 steps to attain peak 5. In fact they require at least 26 steps. A hypothetical 25-step path projects to a pure X path with at most 25 flips ending in the target X class. Every zero-syndrome X vector has even weight because every column of $H_Z$ has odd weight. The projected flip count is even as well, hence at most 24, contradicting the table. The Z statement follows by symmetry.

## Reproduction

Use Python 3.10 or later with its standard library. Run the following in this directory.

```sh
python verify_barrier.py
python find_paths.py --compare
python shell_paths.py ../distance/orbits24.txt > recomputed.csv
```

The first command needs only `verify_barrier.py` and `paths.json`. The second regenerates the same paths from the matrices. The third accepts any complete catalogue in the stated format, one zero-based, space-separated support per line. Its standard output is a canonical CSV sorted by the displayed support string, independent of the order or translation of its input representatives. Summary counts go to standard error. Compare the rows against `shell_paths.csv`.

The barrier verification is a finite integer computation checked by a standalone Python program. It is separate from the benchmark’s LRAT proof format for distance lower bounds.

## Related work

[Bravyi et al.](https://doi.org/10.1038/s41586-024-07107-7) introduced the code. [OpenPhysics-Bench D8](https://openrsi.foundation/openrsi-physics/discoveries/D8/) reports an exact certificate for distance 24. [Zhao, Doherty and Kim](https://arxiv.org/abs/2407.20526) study barriers of hypergraph products. [Hopkin, Albert and Williamson](https://arxiv.org/abs/2605.19298) discuss bivariate bicycle codes as descendants of parent fracton models and conjecture a relation between barriers. The calculation here concerns this fixed 360-qubit check presentation.
