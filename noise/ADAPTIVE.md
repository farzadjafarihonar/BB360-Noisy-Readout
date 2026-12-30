# Optimal adaptive remeasurement over an entire experiment

## Result

Use the finite memory model in [JOINT.md](JOINT.md), with an exact final syndrome. At each intermediate round observe all original noisy bits before choosing any extra stabilizers. The data stay fixed during this round. Choices can depend on all answers obtained so far, including previous extra answers, but cannot use later data. Each additional answer independently flips at the same rate $q$. A strategy is a fixed finite decision tree. Recovery of the final logical class is optimal given the transcript.

For $q=\lambda p$ with fixed $\lambda>0$, the following are sharp minima for cancelling the order-thirteen difference in failure probability between noisy and perfect reports. The budget counts extra reports **over the entire experiment**, for every fixed $T\ge2$. The same minima hold for a per-round limit. A matching strategy asks extra questions in at most one round.

| Maximum physical weight | Extra reports, worst case, either model | X data, leading mean at $q=p$ | Depolarizing data, leading mean at $q=p$ |
|---|---:|---:|---:|
| 6–9 | 9 | 30,960 | 11,520 |
| 10–11 | 5 | 23,580 | 9,880 |
| 12–13 | 3 | 19,620 | 9,000 |
| 14 | 3 | 19,080 | 8,880 |

Multiply a mean entry by $(T-1)p^2$ and add $O(p^3)$. The means are minima to this order among strategies eliminating the leading excess. Both models permit the same worst-case budget because each relevant observation identifies which sector needs attention. Below six there are no informative stabilizers. The count excludes the original measurements and any hardware or decision latency. These asymptotics apply at fixed $T$.

For X errors at equal rates the optimal increase in failure probability is $(T-1)K_m p^{13}+O(p^{14})$ with at most $m$ extra reports available. The table gives $K_m$ for budgets starting at zero. Once zero is reached it stays zero.

| Cap | $m=0$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 1,872,098,640 | 57,508,560 | 25,959,960 | 1,904,760 | 1,064,160 | 550,440 | 36,720 | 24,480 | 12,240 | 0 |
| 10 | 1,872,098,640 | 49,011,120 | 24,442,200 | 36,720 | 12,240 | 0 | | | | |
| 12 | 1,872,098,640 | 25,784,280 | 1,039,680 | 0 | | | | | | |
| 14 | 1,872,098,640 | 24,955,920 | 36,720 | 0 | | | | | | |

In particular one extra weight-twelve measurement, used only on selected records, removes about 98.62% of the leading readout penalty. This percentage concerns the increase relative to perfect measurement. The leading data-only failure term remains.

## Why causality gives a finite optimization

Write $H=H_Z$ in the X sector. Use inversion and block exchange for the Z sector. By [TWO_CHECK.md](TWO_CHECK.md) every relevant edge $e$ joins checks $t$ and $t+(12,0)$ in torus coordinates. Its two disjoint minimum preimages $D_e,D'_e$ have twelve sites each. By [JOINT.md](JOINT.md) every proper nonempty subset of either is the unique minimum preimage of its syndrome.

For a fixed observed transcript the queries, their order and the stopping decision are fixed. The original exact record determines the true answers to all these queries, because each extra stabilizer is a product of original generators. Thus the grouping by original exact records in the joint proof still applies. Any two distinct such records differ on at least two original bits. A leading crossing between different classes at different records exhausts the two report faults across the pair on **original** bits. Every extra answer on both sides must be correct, and must agree.

All data flips of a crossing are in adjacent intervals $j,j+1$, with the two time halves given by $D_e,D'_e$ in either order. The two exact original records differ only at round $j$. Their earlier records and earlier observed answers are zero, with stabilizer signs referred to the initial eigenstate. Later exact records coincide. Hence an extra measurement can separate this pair only at round $j$, using the current original observation $y$ and earlier zero history. A product indexed by a binary row selector $u$ separates $e$ exactly when the parity of $u$ on its two endpoints is odd. This criterion is independent of the product representation, as the edge syndrome is in the image of $H$.

All active $y$ below are nonzero. A strategy may ignore every round except the **first nonzero original report vector**, take the prescribed extra measurements there, and never query again. If the first nonzero vector is outside the trigger sets, no extra report is used. This loses no leading crossing, independently of the position of $j$. Earlier or later queries cannot improve the lower bounds, since their clean answers are identical for the pair. For depolarizing data a crossing uses only X faults or only Z faults by purity. Only one sector of $y$ is nonzero. A mixed extra measurement acts here through its relevant pure component, of no greater weight. Thus each instance reduces to one sector.

## Invalid current report

A crossing with one faulty bit on each side requires $y$ outside the valid syndrome image. Enumerate the sets $S$ that are proper nonempty subsets of $D_e$ or $D'_e$ and the endpoints $i$ of $e$. Mark edge $e$ at every word $y=HS+e_i$, where $e_i$ denotes a unit vector. The other center is obtained from the complementary subset in the same time half, with the opposite endpoint faulty. Every such split can be completed in the other time half to two nonsynchronous histories of size twelve, so each marked word is necessary.

All marked edges at a given word lie in a single five-cycle. Indeed any two candidate faulty coordinates differ by an image vector of weight two, placing them in the same clique. They have a common endpoint. To see this, each participating center has the unique minimum preimage above. On a marked edge the two endpoint costs sum to twelve. On any two distinct candidate coordinates the sum is at least twelve, by the minimum cost of a weight-two syndrome. Two disjoint marked edges would force all four costs to equal six. Some cross-pair of these four endpoints is adjacent in the five-cycle. Its two preimages must be disjoint and unite to one of the minimum halves of that connecting edge. An adjacent pair of edges would therefore have halves overlapping in at least six sites. The halves in the same block overlap in three sites for adjacent edges, and halves in different blocks are disjoint. This rules out disjoint marked edges. A pairwise intersecting edge family on a five-cycle is a star.

One noisy repeat of any common endpoint separates all these crossings. The program also intersects the endpoints directly. In each of 36 equivalent cliques it finds 40,800 marked words with two common endpoints and 70 with just one. For the iterated slope alone, one extra repeat in the entire run is optimal.

## Valid current report

In the two-fault versus zero-fault case write $E$ for the history with $12-d$ data faults and $F$ for the history with $12+d$, $1\le d\le10$. The observed $y$ equals the current syndrome of $F$. For a positive leading crossing its early subset $U$ is proper and nonempty in one time half. Write $s=|U|$. Its late subset of size $12+d-s$ must also be proper and nonempty for $E$ to be nonsynchronous. Thus

~~~math
d+1\le s\le11.
~~~

The word $y$ uniquely determines $U$ by minimum-preimage uniqueness. For every $U$ with $2\le s\le11$ define

~~~math
G(U)=\{e: U\subset D_e\text{ or }U\subset D'_e\}.
~~~

Every edge in this family can occur for $d=1$, the case relevant to $q=\lambda p$. For a given $d<s$ and edge there are precisely $\binom{12}{12+d-s}=\binom{12}{s-d}$ ways to select the late part of $F$. Its complement specifies $E$. There is no further factor of two. The early half is already determined by the nonempty $U$ and the edge, and the two faulty bits on the $E$ side are fixed. Both orientations are counted when iterating over subsets of both halves. As a check the total before separation is

~~~math
180\cdot 2\sum_{s=d+1}^{11}\binom{12}{s}\binom{12}{12+d-s}
=360\left[\binom{24}{12-d}-2\binom{12}{12-d}\right].
~~~

For any sequence of queries consider the branch on which every answer equals the product evaluated on $y$. This is the clean branch for every candidate $F$. Until a query separates a particular edge, its paired $E$ gives the same answer and the next query must be identical. Conversely a separating query prevents that pair contributing at leading order. Thus even a sequential strategy can eliminate only the union of the separation sets on that single branch. Every edge has the same cost for this $U$. It suffices to maximize the number separated using a prespecified list chosen from $y$.

The program enumerates every light pure stabilizer through weight 14. It grows zero-syndrome supports from an anchored qubit by branching at a violated row and pruning on disjoint rows. This covers all indecomposable words. The only possible omitted disjoint unions through 14 are pairs of sixes, restored explicitly. Every resulting support is verified to be a product of at most three original rows. See also [the short-check argument](AUXILIARY.md). A query covers the edges whose two endpoints have unequal membership bits in its product. For each family, start with the empty coverage set. In one step retain the old sets and add their unions with each permitted query mask. By induction the states after $m$ steps describe all achievable coverage sets up to dominance. Dropping a query mask contained in another cannot reduce the maximum. Let $b_m(U)$ be the minimum number of missed edges.

All families have at most nine edges. It suffices to consider the two reference halves at $t=0$ because translating qubits, checks and products preserves costs. To sum over all distinct $U$, give each occurrence in a reference half weight $180/|G(U)|$. This follows by counting pairs $(U,e)$ and dividing each occurrence by the number of containing edges. The worst-case thresholds in the table are attained already by $U=\{18,78\}$. The start indices of its edges are

~~~math
0,33,54,60,93,114,120,153,174.
~~~

These nine edges have eighteen distinct endpoints. A pure product of weight at most 9, 11 or 14 can be written with at most one, two or three rows respectively. This gives independent lower bounds of nine, five and three. For this example the three weight-twelve queries can use the row blocks $(0,153,174)$, $(6,12,165)$ and $(33,54,60)$. The search verifies an attaining plan for every family.

## Coefficients and expected counts

Set $h=1,a=1$ for X-only faults and $h=2,a=1/3$ for depolarizing data. Put

~~~math
C_{m,d}=\sum_{U:\,d<|U|\le11,\ G(U)\ne\varnothing}
b_m(U)\binom{12}{|U|-d}.
~~~

The sum uses one sector. For arbitrary relative rates $p,q\to0$, the minimum leading excess with budget $m$ equals

~~~math
h(T-1)\left[
\mathbf 1_{m=0}\,973{,}495{,}440(ap)^{12}q+
\sum_{d=1}^{10} C_{m,d}\min\{(ap)^{12+d},(ap)^{12-d}q^2\}\right]
+O(p^{12}q\sqrt{\max(p,q)}).
~~~

This follows by applying the joint truncation proof to each fixed transcript and using the count above. The outcome-independent cancellation for synchronous competitors at an invalid word persists because each center has the same class proportions. At a valid word any same-center competitor used in the cancellation has the very same true answers. Separating a crossing cannot split that center. The finite counts and error bound apply to bounded decision trees, including randomized choices conditioned on their independent random seed. On $q=\lambda p$ the remainder sharpens to $O(p^{14})$ and only $d=1$ contributes in the sum at order thirteen. The same choice maximizing edge coverage at each word minimizes every term simultaneously.

To eliminate the equal-rate penalty, every marked invalid word requires one query. Every marked valid word requires the full cover on its clean branch. No zero- or one-fault observation triggers the proposed strategy. A nonzero data fault before the current interval cannot be hidden behind all-zero original reports with a total of two or fewer faults. A single data fault has at least three nonzero syndrome bits, and two distinct data faults in one interval cannot cancel their syndrome. Consequently only faults in the current interval and its original reports matter for the order-two mean. Future observations cannot be used to cancel a query already required by its prefix.

The complete two-fault count per active sector is as follows.

* One data error and one faulty report trigger 7,560 events at invalid words. Every data site and every faulty coordinate are tested against the invalid table.
* **Two faulty reports and no data errors** trigger another 720 events. The invalid table has twenty words of weight two per clique. Ten of these twenty also admit a singleton data error plus a report error. The histories are distinct, so both probabilities must be included. A valid trigger cannot be reached by two faulty reports alone since a valid weight-two syndrome has minimum data cost twelve.
* Two data faults give a valid trigger exactly on the 7,380 distinct pairs contained in at least one half. Pair syndromes are distinct. Their minimum query counts sum to $V_w=22{,}680,15{,}300,11{,}340,10{,}800$ at caps $6,10,12,14$ respectively. For instance, at cap twelve there are 4,320, 2,160 and 900 pairs needing one, two and three reports. These events follow the same clean branch as the $F$ histories apart from auxiliary noise of probability $O(q)$.

For depolarizing data, a Y fault creates nonzero signals in both sectors. With only one other fault the second sector cannot be removed by one bad report, and signals of two distinct sites in a sector cannot cancel. The only two-data triggers therefore come from two X or two Z errors in a single sector. Two report faults in opposite sectors also fail the one-sector trigger. The program checks all pairs of distinct fault locations including all three single-qubit Pauli types.

For fixed $\lambda>0$, the sharp leading mean for a policy eliminating the order-thirteen excess is thus

~~~math
\mathbb E M_{\rm extra}
=h(T-1)\left[720q^2+7{,}560apq+V_w(ap)^2\right]+O(p^3),
\qquad q=\lambda p.
~~~

The no-fault path of earlier rounds and of the relevant clean extra answers has probability $1-O(p)$ conditional on each listed two-fault event. This proves the matching mean lower bound, even for an adaptive sequence of queries. Counting only the first necessary query instead gives the leading probability of using any extra measurement under the displayed policy, with $V_w$ replaced by 7,380.

## Reproduction and related work

Run the following command from this directory. The program uses only the Python 3.10+ standard library.

~~~sh
python3 -IB adaptive_products.py
python3 -IB policy.py --test
python3 -IB policy.py --z 21 48 54 81 168 174 --cap 12
~~~

The [controller](policy.py) takes the indices of negative original outcomes at the **first** nonzero intermediate round. Use --z for the Z rows and --x for the X rows. With both lists nonempty the policy needs no additional report. With --limit it optimizes coverage under a smaller budget. The output gives the generator product and its physical support. The example requests three measurements for the nine-edge witness. It is a reference implementation of the selection rule. It has no real-time latency guarantee.

[Rowshan, Eq. (28)](https://arxiv.org/html/2609.39121v2) optimizes fixed partial repetition for every single-fault ambiguity with static data. [Delfosse and Reichardt](https://arxiv.org/abs/2008.05051) and [Anker and Marvian](https://arxiv.org/abs/2509.07288) study fault-tolerant syndrome measurement sequences. Adaptive selection already appears in [Berthusen et al.](https://arxiv.org/abs/2502.14835) and [Nie et al.](https://arxiv.org/abs/2612.30517). The result here concerns the optimal leading excess and the causal query budget for this fixed BB360 memory model. It makes no claim on the processing cost of the lookup tables or on a noisy extraction circuit.
