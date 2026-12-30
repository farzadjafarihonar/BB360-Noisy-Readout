# Exact low-weight logical operators of the 360-qubit bicycle code

The distance is 24. At weight 26 each pure sector has **547,740 logical supports** in 3,043 translation orbits. Exactly 1,134 nonzero X logical classes first occur at 26. The same holds for Z. The enumeration also gives the first three nonzero terms of the probability of an uncorrectable flagged erasure.

### Prior work

The minimum shell and perfect-syndrome loss were reported by [Titov #1329](https://github.com/OpenRSI-Foundation/physics-commons/issues/1329). [Zhang and Cui #1677](https://github.com/OpenRSI-Foundation/physics-commons/issues/1677) already obtained the pure weight-26 census and the erasure expansion through order 27. The tables here independently regenerate those results. The mixed counts and class table are supporting deductions from this structure. No priority claim is made for this section.

## Reproduction

Run in this directory with a GCC or Clang C++17 compiler and Python 3.10 or later. The integer searches need no downloaded data or libraries. The second argument is a thread count.

```sh
c++ -O3 -march=native -std=c++17 -pthread exhaust.cpp -o exhaust
./exhaust 22 3
./exhaust 24 3 new24.txt
./exhaust 26 3 new_all.txt
python3 -IB shells.py new_all.txt new24.txt
```

For a shorter check, run the last command with the supplied `orbits_all.txt orbits24.txt`. This checks validity, canonical form, agreement on weight 24, and the counting analysis. **Completeness requires the exhaustive searches.** The 22 run alone establishes the lower bound. The 24 run obtains the witness and all minimum supports independently of the 26 run. The latter also reconstructs exactly the same 161 minimum orbits. These are replayable computations. The OpenPhysics SAT milestone requires a separate LRAT proof.

| Cutoff | Recursive nodes from depth four | Logical leaves | Seed orbits | Restored orbits |
|---:|---:|---:|---:|---:|
| 22 | 75,553,529 | 0 | 0 | 0 |
| 24 | 1,368,041,693 | 422 | 161 | 161 |
| 26 | 4,084,197,832 | 510 | 257 | 3,204 |

## Convention and distance

Write a qubit as $180h+6x+y$, with block $h=0,1$ and $(x,y)$ in $G=\mathbb Z_{30}\times\mathbb Z_6$. Write $A=\{(9,0),(0,1),(0,2)\}$ and $B=\{(25,0),(26,0),(0,3)\}$. A left X fault at $q\in G$ flips checks $q+B$, and a right one flips $q+A$. These columns define $H_Z$. An X stabilizer at $g$ acts on $g+A$ on the left and $g+B$ on the right, giving the rows of $H_X$. Their syndromes vanish because the two copies of $A+B$ cancel modulo two. Both ranks are 174 by binary elimination. Negating coordinates and exchanging blocks takes X faults and checks to their Z counterparts. The Python check verifies this permutation explicitly.

An undetectable X support lies in $\ker H_Z$ and is logical when outside $\operatorname{row}H_X$. The quotient has dimension 12. Every pure-sector zero-syndrome support has even weight since all columns have odd weight. A nontrivial logical Pauli has at least one nontrivial sector whose weight does not exceed its own. It therefore suffices to exclude X logicals through 22 and find one of weight 24. The first row of `orbits24.txt` gives one such support, with zero-based indices

```text
0 1 3 4 24 25 27 28 228 229 231 232 282 283 285 286 330 331 333 334 354 355 357 358
```

## Why the search covers every required support

The search uses connected growth, sibling exclusion, disjoint checks and stabilizer reduction as in [QEDist, §3](https://arxiv.org/abs/2611.21709). The pair selection and restoration argument below specify the additional reductions used here.

1. **No early stop on a proper subset.** A minimum logical cannot contain a nonempty proper zero-syndrome subset. Otherwise its disjoint decomposition contains a smaller logical. After establishing distance 24, the same statement holds through weight 26. A decomposition would have a component of weight at least 24 and another nonempty undetectable component of weight at most two. The 360 columns are distinct, ruling this out.
2. **Translation anchors.** Each check contains six qubits, indexed by the three terms of $B$ on the left and the three of $A$ on the right in the displayed order. A nonempty undetectable target contains a pair at a common check. Take the earliest occupied pair type in the fixed list of all 15 unordered pairs in `init()`. Translate its check to zero. Seed the search with those two qubits and forbid simultaneous occupancy of every earlier pair at every check. This leaves a translate of each target. Repeated occurrences of the same type can give duplicate leaves, removed by canonicalization.
3. **Branching.** At an odd check at least one currently available qubit must be added. In each branch choose the first such member of the target in row order and exclude the preceding alternatives. Thus every completion survives some branch. The first two growth steps are partitioned over the six possible row positions each, giving $15\cdot6^2$ jobs. Two or three selected qubits cannot give zero syndrome. At later zero-syndrome nodes, binary elimination tests stabilizer membership and the search stops by item 1.
4. **Disjoint checks.** From the odd checks take a greedy packing of rows with pairwise disjoint sets of available qubits. Each row needs a separate addition. Stop when the packing exceeds the remaining budget or a selected odd row has no available neighbor. The table `common[c][m]` marks all checks incident to any of the qubits still available in row $c$ with mask $m$.
5. **Stabilizer moves.** If the target meets a six-qubit X generator in $r$ sites, toggling that generator changes its weight by $6-2r$ without changing its logical class. At $r\ge4$ this decreases weight. At $r=3$ with at least two selected left sites, the move preserves weight and decreases left weight. Both overlap conditions persist under extension. At cutoff 22 a hypothetical shortest logical with minimum left weight among shortest ones survives both tests. At cutoff 24 only strict weight decreases are used, so every minimum support survives. In the program the loaded value is $4r+\ell$, with $\ell$ the number of selected left sites. Thresholds 14 and 16 implement the two variants.
6. **Restoration through 26.** Repeatedly perform either improving move from item 5. The pair (weight, left weight) decreases lexicographically, so the process terminates at a logical seed surviving both tests. Every intermediate word has weight 24 or 26 by the distance result. Conversely, from each recorded seed, `restore()` toggles every generator that preserves or increases weight while keeping it at most 26, iterating to closure. This includes every reverse path and creates only logicals. Translation commutes with the set of generator moves, so keeping one representative per translation orbit suffices. The least sorted translate contains an origin in the first occupied block, hence testing the translations that send occupied positions to the origin gives the canonical representative.

## Logical classes and mixed Paulis

Translate each representative by all 180 group elements. Divide the class counts contributed by that representative by its translation stabilizer size. Binary remainder modulo the X stabilizer rows labels the quotient exactly. The orbit size distribution at weight 24 is one of size 60, three of size 90 and 157 of size 180. All 3,043 orbits at weight 26 have size 180.

| Minimum in X class | Nonzero classes | Supports at 24 | Supports at 26 |
|---|---:|---:|---:|
| 24 | 399 | 28,590 | 443,700 |
| 26 | 1,134 | 0 | 104,040 |
| At least 28 | 2,562 | 0 | 0 |

For each fixed logical X support $S$, a compatible Z support $T$ giving a Pauli of weight at most 27 uses at most $27-|S|$ sites outside $S$. Reduce the $H_X$ columns outside $S$ modulo the span of those inside $S$. The outside remainder must vanish. With at most three outside sites, the possibilities are the empty set, a zero column, two equal columns, or a triple with one remainder equal to the sum of the other two. Tracking elimination coefficients supplies one completion on $S$. Adding its entire restricted kernel gives all completions exactly once. Remainder modulo the Z stabilizer rows tests whether the Z part is itself logical.

No such completion has both parts logical. Exchanging sectors therefore covers the remaining Paulis without duplication. In particular there are no logical Paulis of weights 25 or 27. At 26 there are $2\cdot547{,}740$ pure operators and 12,600 mixed ones, for **1,108,080** in all modulo global phase. The mixed compositions $(n_X,n_Y,n_Z)$ are $(20,4,2)$ and $(2,4,20)$, with 6,300 of each. The 57,180 weight-24 Paulis are all pure.

## Flagged erasures

An erased set $E$ is uncorrectable exactly when it contains a logical support, by the Knill–Laflamme condition applied to Paulis on $E$. In a CSS code testing pure supports suffices. There is no overlap between X and Z failure events for $|E|\le27$ by the preceding calculation.

Two distinct X logical supports in $E$ differ by a nonzero undetectable word. Its weight is at least six since all 64,620 unordered pair syndromes are distinct and all columns are distinct. If $|E|\le27$, the two supports must therefore both have weight 24 and their union must have size 27. The script forms these unions using a representative for the first support and all translates for the second. It adds the first orbit's size to the ordered-pair count for the union orbit. Dividing by the union orbit size gives $m(m-1)$ for $m$ supports in a given union. Exactly 55,080 sets per sector have $m=2$, with no higher multiplicities. These pairs differ by a stabilizer since their difference has weight six.

| Erased qubits | Uncorrectable sets |
|---:|---:|
| 24 | 57,180 |
| 25 | 19,212,480 |
| 26 | 3,219,185,880 |
| 27 | 358,646,511,360 |

For independent erasure probability $p$, sum the counts times $p^k(1-p)^{360-k}$. Equivalently, each contained support contributes $p^{|S|}$ and each double count subtracts $p^{27}$. This gives

~~~math
P_{\rm uncorr}=57{,}180p^{24}+1{,}095{,}480p^{26}-110{,}160p^{27}+O(p^{28}).
~~~

For a flagged erasure modeled by replacement with the maximally mixed state, the Pauli error on $E$ is uniform. At a fixed syndrome the consistent logical actions are equiprobable. Every bad set through 27 supports exactly one independent nontrivial logical action, including the double counts above. Thus optimal syndrome recovery has conditional logical failure $1/2$ on each such set. The logical failure expansion is half the displayed expression through order 27.

## Context

The code is from [Bravyi et al.](https://arxiv.org/abs/2308.07915). The distance has several prior proofs, including [Jain, Raveendran and Albarghouthi](https://arxiv.org/abs/2611.21236). The minimum-support counts agree with [Titov's contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/1329). The generated search uses the code definition directly and reads no previous supports.
