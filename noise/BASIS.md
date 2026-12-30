# Using the fewest independent reports

## Two sharp optima

Keep the data model of [the joint theorem](JOINT.md), with $T\ge2$ fixed, independent report errors $q=\lambda p$, fixed $\lambda>0$, and exact final syndrome. At each intermediate round choose a predetermined set of stabilizer measurements that **determines the full noiseless syndrome**. They may replace any original checks. Compare with optimal logical decoding under perfect intermediate reports at the same data error rate. Write $\Delta$ for the excess failure probability caused by report noise.

The lexicographic optimum for $\Delta=O(p^{14})$ on the [[360,12,24]] code is

| Fault model | Fewest binary reports per round | Smallest maximum check weight at that count |
|---|---:|---:|
| X only | 174 | 10 |
| Depolarizing | 348 | 10 |

The same conclusions hold with positive fixed Pauli biases in the two-sector case. These minima concern predetermined measurement sets with noiseless injectivity. A decoder which deliberately discards some noiseless syndrome information is outside this optimization.

The [explicit basis](basis.txt) gives 174 Z measurements in order. Each line contains either one zero-based original row index or two such indices. Measure the indicated row, or the product of those two rows as **one** observable. Physical outcomes are referred to the known initial signs. For both sectors use these and their X partners, replacing every index $(x,y)$ with $(-x,-y)$ on the torus. Qubits and rows use the [two-check convention](TWO_CHECK.md).

The design has six weight-six and 168 weight-ten measurements per sector. It uses 1,716 qubit–check incidences versus 1,080 in the original 180 checks. The [second basis](basis12.txt) uses 60 checks of weight six, 69 of weight ten, and 45 of weight twelve for 1,590 incidences. Both achieve the same exponent. The [fixed extension](AUXILIARY.md) with 36 added weight-twelve checks takes 216 reports and 1,512 incidences. Fewer reports can therefore cost more physical interactions.

## Why these are lower bounds

The full syndrome ranges over a binary space of dimension 174 or 348. Fewer binary outputs cannot distinguish all its elements. With a physical weight cap of nine, the [short stabilizer classification](AUXILIARY.md) leaves only individual original checks and the identity. An injective list at the minimum count must be independent, so it can only select distinct original checks. Its noisy data are obtained by dropping coordinates from the original noisy measurement record. This cannot improve optimal success, since a decoder with the full record may ignore those coordinates. The original measurements have strictly positive order-thirteen excess by [the joint theorem](JOINT.md). For fixed positive biases the same lower bound follows from Section 4 of [the general theory](GENERAL.md) using the balanced twelve-versus-twelve syndrome pair. This proves the lower bound of ten.

## Why the listed basis works

For a fixed round write $R$ for the map from the original syndrome to the chosen reports. The verifier checks the following facts.

1. The 174 physical stabilizer rows are independent, and every original row is a product of the new ones. The X partner construction obeys the corresponding statement. This proves that the ideal decoding problem is unchanged.
2. On every one of the 28,590 minimum X supports $L$, the matrix of the new Z checks restricted to $L$ has rank 23. Its column span has minimum nonzero weight at least three. In particular every nonempty proper subset of $L$ has a report word of weight at least three. Inversion and block exchange transfer the test to the other sector. Each individual qubit also changes at least three reports.
3. The [complete enumeration](../distance/PROOF.md) excludes weight-25 logical Paulis and shows that every minimum logical is pure X or pure Z. One-sector errors need only the even parity and minimum X shell.

Here is how these facts imply the claimed excess. For a nonzero syndrome $v$ take two minimum representatives $U,V$ of different classes realizing the smallest weight sum $D(v)$ from [Section 3](GENERAL.md). We show $D(v)+|Rv|\ge27$.

* If $D(v)\ge26$, injectivity suffices.
* If $D(v)=24$, the representatives split a minimum logical into complementary pieces. The restricted span test gives $|Rv|\ge3$.
* For X only, $D(v)=25$ is excluded by parity. In the two-sector case, $UV$ must be a weight-24 minimum logical. Indeed it is logical, has weight at most 25 and cannot weigh 25. Exactly one overlapping site carries two different Pauli types. If the product is pure X, the overlap uses Y and Z. The X components partition the weight-24 logical, and the Z components of $U,V$ are both that same singleton. The singleton alone changes at least three X reports. Interchange the sectors for a pure Z product.

Thus the general crossing bound gives $\Delta=O(p^{14})$. The same reasoning applies round by round. This argument would fail if applied to arbitrary independent bases. A rank-minimal list has no classical syndrome redundancy and its full valid report image contains unit vectors. What matters here is **which** differences can arise from sufficiently light competing logical classes.

The achieved order is sharp for each listed design. For the weight-ten basis one minimum logical contains the two-site cut $\{86,119\}$ with exactly three differing reports, at indices $88,118,120$. For the other basis the verifier gives the analogous three-site cut $\{180,181,239\}$. Each complement has size at most 22. Each piece must be minimum in its own class, since replacing it by a lighter error in that class would shorten the logical product. The balanced-split obstruction of [Section 4](GENERAL.md) therefore yields $\Delta=\Theta(p^{14})$ for each witness. No optimality claim about the exponent among all rank-minimal bases is needed.

## Search and reproducibility

The basis search represented a pair product by an edge on original check indices. Its response is the XOR of its two endpoint bits. The weight-ten design consists of six paths on 29 vertices apiece and six isolated directly measured checks. Consecutive rows overlap on one physical qubit. The search varied the orders and placements of these paths, penalizing nonoverlapping consecutive rows, short intervals with a valid syndrome, and endpoint collisions. It rejected lists that failed the rank or minimum-support tests. The alternative basis uses six paths on 20 vertices and 60 direct measurements. The explicit lists are the existence certificates. There is no assertion that the heuristic search was exhaustive.

Run the independent verifier from the package root.

~~~sh
python3 -IB noise/verify_basis.py
~~~

It builds the physical rows from the polynomials, computes an inverse on the full valid syndrome image, expands all translation orbits, then reduces unit report vectors modulo the column span on each support. Zero reduced units would indicate a weight-one word and equal reduced units a weight-two word. Untouched rows reduce to their own independent units. No enumeration of the $2^{23}$ vectors per support is needed. The test is conditional on shell completeness unless the full rebuild is run.

Changing generators to improve syndrome fault tolerance is an established idea. See [Fujiwara](https://arxiv.org/abs/1409.2559), [Nemec](https://arxiv.org/abs/2302.01527) and [Anker and Marvian](https://arxiv.org/abs/2509.07288). The specific optimization here concerns leading logical excess under a noisy history, a full-information constraint, and the exact joint optimum in report number and maximum physical weight for BB360.
