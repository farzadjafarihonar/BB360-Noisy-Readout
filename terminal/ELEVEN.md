# Correcting every combination of eleven data and report faults

## Result and cost

Use the [fully noisy final model](README.md) with ideal recovery modulo stabilizers, the original final checks retained and any predetermined stabilizer products added. One data fault is a nonidentity Pauli at one site and time. One report fault flips one reported bit. Data remain static within a measurement batch. The table gives **sharp minima for the number of added reports at the final round**, even if earlier records are available.

| Maximum physical check weight | X data errors | Arbitrary Pauli data errors |
|---|---:|---:|
| 6–9 | 1,140 | 2,280 |
| 10–11 | 684 | 1,140 |
| 12–13 | 570 | 1,140 |

These are sufficient and necessary to correct all patterns of at most eleven combined faults, equivalently to achieve joint data–syndrome distance at least 23. This is the largest possible correction radius because a logical of weight 24 remains invisible. Each listed design achieves distance exactly 23. With fixed positive fault rates proportional to $p$, the same minima achieve failure probability $O(p^{12})$ for optimal **exact** recovery. A residual correctable physical error counts as failure. These thresholds do not apply to a recovery rule that can leave such errors for subsequent rounds.

The [distance argument](README.md) gives

~~~math
D=\min_{E\notin S}\big(|E|+|Ms(E)|\big).
~~~

Every X singleton must flip at least 22 reports, of which three are provided. This demands $360\cdot19=6{,}840$ additional Z-component incidences. With all Pauli faults there are at least 13,680 additional X and Z incidences together. The [short-check census](../noise/AUXILIARY.md) gives per-report maxima of 6, 10 and 12 in the X problem, and 6, 12 and 12 in the Pauli problem. The latter counts each Y factor twice. Division gives precisely the displayed lower bounds. The designs below saturate the X singleton constraints.

## Common estimates

For X errors let $k=|E|$ and $t=|H_ZE|$. We have $k\ge\lceil t/3\rceil$ and $k\equiv t\bmod 2$. At $t=0$ use distance 24 for logical errors. The [two-check result](../noise/TWO_CHECK.md) excludes $t=1$ and gives $k\ge12$ at $t=2$. All syndrome sites are indexed by $6x+y$. Give each row color $c=x+y\bmod 3$. Every column hits one row of each color.

A graph edge denotes the product of its two rows as one additional report. With the original reports retained, the total number of nonzero reports on any syndrome vertex set $U$ is

~~~math
\sum_{i\in U}(1+\deg i)-2e(U),
~~~

where $e(U)$ counts internal edges. In a simple bipartite graph with at most three common neighbors per pair on a side, put $a\le b$ for the selected side sizes. If $b>0$ and $e=bj+r$ with $0\le r<b$, counting ordered pairs of neighbors gives

~~~math
bj(j-1)+2rj\le3a(a-1).
~~~

The left side minimizes the sum of the degrees times degrees minus one on the larger side, since balancing those degrees can only decrease this sum. With an empty side there are no internal edges. The [verifier](verify_eleven.py) loops over all integer $a,b,e$ using these necessary bounds.

## X faults

**Cap six.** Use total multiplicities $7,7,8$ for colors $0,1,2$. Every singleton changes 22 reports. A syndrome of weight two gives at least fourteen reports and requires twelve data faults. At weight three a nonsingleton requires at least three data faults and changes at least 21 reports. Larger weights are immediate.

**Cap ten.** Take the [114 seed pairs](edges23.txt) translated by $(5j,0)$ for $0\le j<6$. Each of the 684 edges uses a pair of rows overlapping on exactly one physical qubit. The graph is simple, with 126 vertices of degree seven and 54 of degree nine. Adjacent pairs have at most two common neighbors, other pairs at most three, and there is no four-clique. Every physical singleton gives exactly 22 reports. These facts are checked from the seed.

At $t=2$ there are at least fourteen reports. At $t=3$ there are at least eighteen, sufficient for $k\ge5$. For $k=3$ three distinct columns of weight three must have a weight-three sum. Two columns overlap in at most one row. Reducing the total of nine incidences to three therefore requires every pair to overlap. The verifier takes each first column and all pairs of its neighbors, checking that the resulting three-row syndromes have no internal edges. At $t=4$ the absence of a four-clique gives $e\le5$ and at least 22 reports.

For $5\le t\le17$ let the internal degrees be $d_i$. Common neighbors and Cauchy–Schwarz give

~~~math
4e^2/t-2e\le\sum_i d_i(d_i-1)\le3t(t-1)-2e.
~~~

Using the largest integer $e$ with $4e^2\le3t^2(t-1)$ yields $8t-2e+\lceil t/3\rceil\ge23$ throughout this range. At $t\ge18$ the original bits and data cost suffice. A binary integer search suggested the seed. The proof uses the seed alone and no solver status.

**Cap twelve.** Within each color split the sixty vertices in increasing index order into two lists of thirty. Connect entry $i$ in the first list to $i+d$ in the second, modulo thirty, for $d\in\{0,1,2,3,5,8\}$. Include $d=12$ for color two. These 570 pairs have disjoint physical rows within each pair, since every qubit touches one check of each color. The graph has degrees six or seven and at most three common neighbors on a side. Every singleton changes 22 reports. For $t=2$ there are at least twelve reports. At $t=3$ there is exactly one site per color by parity, giving 22 reports. At $t=4$ the graph is bipartite so $e\le4$. Equality requires a monochromatic four-cycle. A two-qubit data error producing four syndrome bits has two bits in each of two colors, by cancellation of the common row, excluding equality. For $k\ge4$ even the four-cycle gives at least $28-8+4=24$ combined faults. At $5\le t\le22$ the bipartite bound above gives $7t-2e+\lceil t/3\rceil\ge23$ as verified by the short integer loop. Larger $t$ suffice directly.

## Arbitrary Pauli faults

At cap six use the X-error scheme and its dual. A nonstabilizer Pauli has a nonstabilizer component, and the total cost dominates that component's cost.

At cap ten use the [mixed distance-24 construction](README.md) with sixty reports removed. In the first offset family $(9,3)$ omit products starting at color-one X rows. The remaining 1,140 products have weight ten. The bipartite graph has minimum degree six with at most three common neighbors in either part. Singleton X and Z errors produce 22 reports. These properties are tested directly.

If just one sector has a nonzero syndrome, there are at least $7t$ reports. At $t=2$ the affected data component needs at least twelve faults. At $t=3$ it is a singleton, giving the same 22 reports even if the other component is nonzero with zero syndrome, or it needs at least three faults. Higher values suffice. With both sectors nonempty, use the bipartite inequality with $a,b\ge2$ for $4\le t\le22$. At $t=4$ each sector has weight two so $k\ge12$. Else $k\ge\lceil t/6\rceil$ because a Y error can change up to six original bits. The loop gives $7t-2e+k\ge23$ throughout. This completes the proof.

## Reproduction

From the repository root, regenerate the [5,814 added reports](eleven.csv) for the five designs. The arguments in the output lists are zero-based, except the report counter.

~~~sh
python3 -IB terminal/verify_eleven.py rebuilt-eleven.csv
~~~
