# Optimal extra measurements when every report is noisy

## The optimization problem

Start with the [[360,12,24]] code and the data model of the [two-check proof](TWO_CHECK.md). In each interim round measure all 180 Z checks. Within that round the data stay fixed. In addition, measure at most $m$ predetermined stabilizers, allowing repetitions. Each of the $180+m$ reports independently flips with probability $q$. There are **no perfectly protected interim bits**. The final syndrome is exact. Each extra stabilizer must act on at most $w$ physical qubits. Its weight is counted after all cancellations in the product. We count reports, with no assertion about gate cost, circuit faults, parallel layers or ancilla scheduling.

For fixed finite $T\ge2$ let the data fault probability $p$ tend to zero first, followed by the readout probability $q$. Optimize the coefficient of $q$ in the leading $p^{12}$ term of optimal logical failure. The objective is local to each interim round. Measurements can differ between rounds. The design is fixed in advance, with no adaptation to earlier outcomes.

## Exact budgets for one sector

Assume X distance 24. For X errors, define $C=26{,}528{,}785{,}860$ and $B=4(\binom{24}{12}/2-1)=5{,}408{,}308$. Set

~~~math
r(w)=
\begin{cases}
0& w<6,\\
1&6\le w\le9,\\
2&10\le w\le11,\\
3&12\le w\le14 .
\end{cases}
~~~

For any number $m\ge0$ of added reports and $w\le14$, the smallest possible first-order excess in **each** interim round is

~~~math
B\, f_{36}(r(w)m),\qquad f_h(n)=\max\{5h-2n,\;3h-n,\;0\}.
~~~

With equal budgets in every round this means the optimum through first order is

~~~math
C_T(q)=TC+(T-1)B f_{36}(r(w)m)\,q+O(q^2).
~~~

For example at $w=12$, 24 extra checks leave 36 edges, hence one fifth of the original slope. Exactly 36 extra checks remove the slope. The results below distinguish this target from correction of **every** single readout error on static data, including errors whose ambiguity can never affect the leading logical term.

| Maximum physical check weight | Added reports to remove linear logical penalty | Added reports for every static single fault |
|---|---:|---:|
| 6 to 9 | 108 | 144 |
| 10 to 11 | 54 | 72 |
| 12 to 14 | 36 | 48 |
| No weight limit | 2 | 3 |

The last column specializes the static single-fault criterion of [Rowshan, Theorem 2 and Eq. (28)](https://arxiv.org/html/2609.39121v2) and extends the optimization from repeated original rows to arbitrary added stabilizers under the stated weight constraints. The noisy logical-loss target is weaker. Erasing its linear term leaves higher powers of $q$ and higher powers of $p$.

## Proof

### Which edges survive a measurement?

An extra Z stabilizer is a product of the original rows indexed by a binary vector $u$. Its exact report on syndrome $s$ is $u\cdot s$ over $\mathbb F_2$. An X component contributes nothing for X data errors. Different representations of the same extra check agree on every valid syndrome. In particular any row dependency pairs to zero with $e_a+e_b$ whenever that two-bit vector lies in the valid-syndrome image.

Give each original check $a$ the binary label consisting of all its $m$ membership bits across the products. The original exact history record is retained, so adding reports cannot create new record pairs at distance one or two. A pair whose original records differ on $\{a,b\}$ in a single round remains at distance two exactly when its labels agree in that round. If any new bit separates the two, the distance is at least three. At first order no observation is one flip away from both such records. When labels agree, the same two overlapping observations persist with coefficient one each. The single-interval baseline is unchanged because every synchronous history at a fixed final syndrome and time has the same exact augmented record.

By the [two-check calculation](TWO_CHECK.md), the linear logical-loss term therefore counts equal-label edges in 36 disjoint five-cycles with multiplier $B$. For exact static correction all edges in 36 complete graphs on five vertices must have distinct endpoint labels. Indeed, the original valid-syndrome image has minimum weight two, and all its two-bit differences are precisely the clique edges. The augmented image has minimum distance at least three exactly when none of those two-bit differences survive.

### Exhaustive short-check bound

Each extra check of weight at most $w\le14$ can be represented using at most $r(w)$ original generators. This is a finite property of this code, verified by [auxiliary.py](auxiliary.py), independently of any supplied logical catalogue.

For one sector enumerate nonempty zero-syndrome supports through 14. Translate a chosen qubit to position 0 or 180 according to its block. Branch on the first available additional qubit of an unsatisfied row. Exclude earlier sibling choices and all already selected qubits. Disjoint available row neighborhoods require distinct further qubits. One qubit corrects at most three unsatisfied checks. Both pruning tests are necessary conditions. Stopping at a zero syndrome finds every support without a nonempty proper zero-syndrome subset. Any remaining support is a disjoint union of such minimal pieces. The search finds only weight six below ten, so the only missing unions through 14 can be two disjoint sixes. Restore all generator pairs.

The exact pure-sector counts at weights $6,10,12,14$ are $180,1080,15390,9720$. All other positive weights through 14 have zero counts. The sixes are the original rows. Every ten is a sum of two rows. Each twelve or fourteen is the sum of at most three, as tested by membership in the set of row pairs or in a one-row translate of that set. All these supports are stabilizers. The enumeration uses only the matrices.

For a general stabilizer both pure components have weight at most its union weight. Exchange blocks and invert coordinates to get the opposite sector. Take one representative of each translation orbit in one sector and try all supports in the other, weighting by the first orbit size. The complete mixed counts, modulo phase, are 1,620 at weight 10, 30,780 at 12 and 38,880 at 14. The first two groups use two original generators each and the last uses three. Hence even a mixed measurement obeys the bound, counting generators from both sectors together.

### Lower bound for every budget

Choose a short representation for each of the $m$ products, and let $U$ be the union of all generator indices used. Thus $|U|\le r m$. Every edge with both endpoints outside $U$ survives. For $h$ five-cycles there are $5h$ edges and each chosen vertex can cover at most two. This leaves at least $5h-2|U|$ edges. Also, adding at most one endpoint per surviving edge would extend $U$ to a vertex cover, which must have size at least $3h$. Thus at least $3h-|U|$ edges survive. Combining these bounds proves the formula as a lower bound. For the static target, each clique can have at most one unused vertex, so $|U|\ge4h$ is necessary.

### Constructions attaining all budgets

Index check rows by $(x,y)$ modulo $(30,6)$. A block denotes one measurement of the product of the rows it lists. The following three constructions use **one extra noisy bit per block**.

| $r$ | Base blocks for $0\le x<6$ | Allowed $y$ | Physical weight |
|---:|---|---|---:|
| 1 | $(x,y)$ | 0 through 5 | 6 |
| 2 | $(x,y),(x,y+1)$ | 0, 2, 4 | 10 |
| 3 | $(x,y),(x,y+1),(x+21,y+2)$ | 0, 3 | 12 |

These weights follow by taking the symmetric difference of the physical supports. In particular the three rows in the last line meet pairwise in three different qubits. Products of three nominal weight-six rows therefore cost 12 sites. For each of the three rows of the table, the following procedure gives the measurement order.

1. Take **all** its base blocks translated by $(12t,0)$, using successive batches $t=0,2,3,1,4$ in that order. Stop after the desired number of extra reports.
2. Within each batch order the blocks arbitrarily. After the target is attained further reports are optional.

There is one base-block entry per five-cycle, and every block has entries in different cycles. Indeed the cycle index is $(x\bmod6,y)$, and for $r=3$ the third entries use exactly the two remaining row coordinates, shifted by a permutation of the column residues. Across the five batches these entries run once around every cycle. Thus any used vertex has a nonzero label distinct from the label of every other vertex in its own clique. The first two positions are nonadjacent and each covers two edges. The third covers the remaining edge, and the fourth separates the last two equal labels for the static objective. Every prefix therefore attains $f_h(rm)$, and $4h/r$ measurements suffice for the static target. With $w<6$ no nonidentity measurement is allowed.

With unbounded weight there is no constraint on the binary labels. For logical loss, zero bits leave five edges per cycle and one bit leaves at least one, attained by alternating along four consecutive edges. Two bits give three colors and resolve the odd cycle. For the complete graph, three bits are necessary and sufficient for five colors. Each label bit is implemented by taking the product over exactly the rows carrying a one there.

## Corollary for depolarizing data errors

Take independent data faults per qubit and interval with probabilities $p/3$ each for X, Y and Z. Report **both** original check sectors, 360 bits, in each interim round, and allow $m$ extra noisy stabilizer measurements in total per round. Keep the final syndrome exact. The optimal leading coefficient through first order becomes

~~~math
P_{\rm fail}(p,q)=\frac{p^{12}}{3^{12}}
\Big(2TC+(T-1)B f_{72}(r(w)m)q+O(q^2)\Big)+O(p^{13}).
~~~

To see this, two errors in different logical classes contributing at leading order have twelve distinct data locations each and disjoint supports. Any repeated or shared qubit would make their product weigh at most 23. Their product is therefore a minimum logical Pauli. The [minimum-shell check](../energy/shell_paths.py) verifies the purity of every such Pauli by testing full column rank of the opposite check matrix on each minimum support. Hence both histories consist entirely of the same Pauli type X or Z. No Y flip can enter a competing pair, and the two types have disjoint nonzero final syndromes. The two sets of five-cycles now give $h=72$. Mixed stabilizer measurements act on each type by the matching part of their product. The combined short-representation bound above still applies. Take each of the five batches across both sectors before starting the next, using the dual construction for the second sector. Explicitly, replace each Z row at $(x,y)$ with the X row at $(-x,-y)$ for the dual copy. This attains the bound. The exact minimum added counts are **216, 108, 72** at weight limits 6, 10, 12 respectively. With no weight limit the same two label bits work on both sectors by multiplying the two corresponding stabilizers.

## Consequences for robustness and cost

These same designs attain the optimum for the [joint limit](JOINT.md), including $q=p$. The leading coefficients are unchanged if each added report independently flips at a rate $O(q)$, even if a heavier check is less reliable. In a surviving ambiguity the differing bits are both original reports. An auxiliary flip can enter neither of the leading crossings.

For a separate cost measure, sum the physical weights of the added checks, counting each qubit in each extra check once. For caps 6–9, 10–11 and 12–14 the minimum total for zero linear penalty is respectively **648, 540, 432** for X errors. Indeed the short-check enumeration bounds the weight below by 6, 5 or 4 times the size of the chosen short representation in the three cases. At least 108 generator occurrences are needed for a vertex cover. The constructions attain these bounds. For depolarizing data the counts double. This is a count of qubit–check incidences. It does not include ancilla preparation or circuitry.

## Replay and context

Run the following from the repository root.

~~~sh
python3 -IB noise/two_check.py
python3 -IB noise/auxiliary.py
python3 -IB noise/schedule.py > rebuilt.csv
~~~

The [schedule table](schedules.csv) lists every extra report for both models, including generator indices and physical qubits. Filter by model and weight cap, then take the first $m$ rows for one round. The third program regenerates the table and tests all 990 nonempty prefixes against the formulas, including the dual-sector construction. All indices are zero-based except the report counter.

The second program enumerates the short checks, verifies the partitions, checks the physical weights and tests every prefix against the lower bound. The single-sector proof uses the known distance of 24. It does not depend on completeness of the minimum catalogue. The depolarizing corollary additionally uses the pure-minimum property from [Titov #1329](https://github.com/OpenRSI-Foundation/physics-commons/issues/1329) and [Zhang and Cui #1677](https://github.com/OpenRSI-Foundation/physics-commons/issues/1677), independently recomputed here.

Redundant stabilizer measurements and bounded-weight syndrome encodings are established techniques. See [Fujiwara](https://arxiv.org/abs/1409.2559), [Cumitini et al.](https://arxiv.org/abs/2310.18138), [Guttentag, Nemec and Brown](https://arxiv.org/abs/2311.16044), and [Guttentag and Gómez-Fonseca](https://arxiv.org/abs/2605.25317). The claim here concerns the exact budget curve for a fixed code and logical objective, with optimality measured in additional reported bits. Independent readout errors are an idealization, especially when comparing checks of different physical weights.
