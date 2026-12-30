# How faulty intermediate checks change optimal decoding

## Reading guide

For the shortest proof of the linear term using the known distance, start with [two-bit syndromes](TWO_CHECK.md). For simultaneous limits, including equal rates, see [the joint theorem](JOINT.md). For the optimum with extra noisy reports, see [measurement budgets](AUXILIARY.md). Below we give the independent calculation using the full minimum shell, and a separate criterion for perfectly protected checks. [Titov #1329](https://github.com/OpenRSI-Foundation/physics-commons/issues/1329) and the [review by Zhang and Cui #1677](https://github.com/OpenRSI-Foundation/physics-commons/issues/1677) establish the prior perfect-readout baseline.

## Main result

Consider $T$ intervals of independent X flips with probability $p$ on each qubit in each interval. Each intermediate round reports all 180 Z checks, with each reported bit independently flipped with probability $q$. The initial state has zero syndrome and the final readout is perfect. Readouts have no back-action on the data in this model. Use the maximum-posterior decoder of the final logical class given the entire record. Fix finite $T$ and take $p\to0$ first, at a fixed readout noise $q$. Then

~~~math
P_{\rm fail}(p,q)=C_T(q)p^{12}+O(p^{13}).
~~~

For $q\to0^+$ the exact expansion of the coefficient is

~~~math
\boxed{C_T(q)=26{,}528{,}785{,}860\,T+
973{,}495{,}440\,(T-1)q+O(q^2).}
~~~

For example, the leading coefficient with two rounds is $53{,}057{,}571{,}720+973{,}495{,}440q+O(q^2)$. At $q=1/2$ the intermediate outcomes contain no information and $C_T(1/2)=T^{12}\,26{,}528{,}785{,}860$.

The constant for a single interval agrees with [Titov's published computation](https://github.com/OpenRSI-Foundation/physics-commons/issues/1329). The calculation below regenerates it from a [separate enumeration of all minimum supports](../distance/PROOF.md). The coefficient of $q$ comes entirely from translates of **one** support. The same calculation gives criteria for choosing which measurements to protect.

The order of limits matters. The expansion describes the leading data-error term, with a noisy interim record and an exact final syndrome. It gives no circuit-level threshold. At $q=p$, [the separate joint proof](JOINT.md) determines the order-thirteen difference from perfect readout. The perfect-readout coefficient at order thirteen itself remains unevaluated.

## 1. The ambiguity graph

Use $H=H_Z$ and the indexing in the [distance proof](../distance/PROOF.md). At each final syndrome group errors into classes modulo X stabilizers. The conditional loss in unnormalized likelihoods $a_i$ is

~~~math
F(a)=\sum_i a_i-\max_i a_i.
~~~

This function is homogeneous, nondecreasing in each coordinate and superadditive. The complete failure probability sums $F$ over possible observation records.

Two histories with the same final syndrome and different classes have combined data weight at least 24. Thus an error of weight at most 11 cannot compete with another class at order 12 or below. Where an ambiguity remains at order 12, each error has exactly 12 different qubits, each flipped once. Any two from different classes have disjoint supports $E,F$ with $L=E\cup F$ a minimum logical support. Conversely any such split gives this ambiguity. A lower-weight explanation in any class is impossible for this syndrome since it would differ logically from at least one of the two errors. These facts also apply when some readout bits are perfect. Contributions from all histories with more than 12 flips are $O(p^{13})$ by finiteness and the Lipschitz bound for the loss.

Put an edge between each pair of weight-12 errors with equal syndrome in different classes. A nontrivial component is a complete multipartite graph, with one part per class. For one interval the component contributes its vertex count minus the largest part size. There are $\binom{24}{12}/2=1{,}352{,}078$ edges for every one of the 28,590 minimum X supports. An error's degree equals the number of minimum supports containing it.

For a two-part component, assigning each edge weight $1/\max(\deg E,\deg F)$ produces the desired total. The program **degrees.cpp** computes the histogram of this maximum by summing counts of support intersections over all supersets of each half. It weights every representative by its translation orbit size. The preliminary sum is 26,528,785,536.

In a component with more than two parts, every edge has a common neighbor $G$ disjoint from both endpoints. Thus another minimum support $E\cup G$ intersects $L$ in exactly $E$. Inspect all such intersections and test for common neighbors. The union of the neighborhoods of $E,F$ contains all vertices of their component. Grouping by nonadjacency recovers every part. The only exceptional shapes have sizes $(1,1,1)$ and $(1,1,4)$ with 1,080 and 6,480 edges respectively, including translation multiplicities. Replacing the provisional edge weight by the component loss divided by its edge count adds exactly 324. This gives $C=26{,}528{,}785{,}860$.

## 2. Timing records

For each ambiguous support $E$ choose a time in $\{1,\ldots,T\}$ independently for each of its 12 flips. Write $h$ for this history and $z_h$ for the concatenation of the exact $T-1$ intermediate syndromes. At fixed final syndrome and observed intermediate string $y$, let

~~~math
a_i(y)=\sum_{h\text{ in class }i}\Pr(y\mid z_h).
~~~

Then $C_T(q)$ sums $F(a(y))$ over all ambiguous final syndromes and $y$. In fact each history has data probability $p^{12}(1-p)^{360T-12}$. At $q=1/2$ all $T^{12}$ timings have equal record likelihood, giving the value in the introduction.

Call a history synchronous if all its flips occur in one interval. At any given syndrome the synchronous histories by themselves contribute exactly $TC$ after summing over records and syndromes, for **every** $q$. Their class weights are the single-interval class counts times a common likelihood summed over the $T$ choices of interval.

For any competing pair of histories $h,h'$ on $E,F$, let $U_j$ contain all qubits of $L$ already flipped in either history by round $j$. Their record difference in this round is $HU_j$. The sets $U_j$ are nested. The only subsets of $L$ with zero syndrome are the empty set and $L$ itself. Otherwise the two pieces would give a logical of smaller weight. Thus identical records for different classes require two synchronous histories with the same timing. In particular $C_T(0)=TC$.

## 3. Where the linear term comes from

For each of 161 translation representatives $L$, binary elimination checks that $H[:,L]$ has rank 23. Test every weight-one and weight-two vector on the touched checks for membership in this image. Outside those rows the image is zero. There are no weight-one images. Only one representative has a weight-two image, and it has exactly one. Here are its complementary preimages in the independently generated catalogue.

~~~text
D = 0 6 12 18 33 45 60 66 93 120 126 153
L minus D = 228 246 247 248 249 250 251 300 302 304 355 356
syndrome = 102 174
~~~

There are 180 distinct translates. Two different translates overlap in at most nine qubits. These checks are finite tests in **verify_noise.py**.

Two distinct noiseless records can contribute a new ambiguity at linear order only if their Hamming distance is at most two. Indeed a given observed string gets mass at order zero or one only from histories at distance zero or one from it. For different classes a distance-two difference therefore requires one partial $U_j$, equal to $D$ or its complement up to translation. All other $U_i$ are empty or full. All data flips occur in intervals $j,j+1$.

The split $\{E,F\}=\{D,L\setminus D\}$ gives two synchronous histories, already counted. For every other unordered split, **both** histories are nonsynchronous because $|D|=|E|=|F|=12$. Choosing which of the two complementary subsets is earlier gives two history pairs. Each pair has two intermediate strings at distance one from both records. Each string contributes $q+O(q^2)$ to loss.

There is no multiple counting at these strings. Any third history at distance at most one from that string must compete with one of the two given histories. The common history's 12-qubit support identifies the exceptional translated $L$ uniquely by the overlap bound. Its two occupied intervals identify $j$, and its earlier qubits determine the choice of $D$ or its complement. The other history is therefore fixed as well. This also excludes extra synchronous mass. Away from the listed strings, a nonsynchronous history at distance at most one meets no different class within that distance. Hence it cannot change the linear part of synchronous loss.

Multiplying gives

~~~math
4\cdot180\cdot(1{,}352{,}078-1)\cdot(T-1)
=973{,}495{,}440\,(T-1).
~~~

More generally, let intermediate bit $(j,c)$ flip independently at rate $\lambda_{j,c}q$ with fixed nonnegative rates. For a pair of checks $a,b$ the smaller of the two competing single-flip likelihoods determines the loss. Thus the coefficient of $q$ is

~~~math
4(1{,}352{,}078-1)
\sum_{j=1}^{T-1}\sum_{\{a,b\}\in\mathcal E}
\min(\lambda_{j,a},\lambda_{j,b}).
~~~

Here $\mathcal E$ consists of all 180 translated pairs $\{(x,y),(x+12,y)\}$ on the $30\times6$ torus. This graph is a disjoint union of 36 cycles of length five. Setting a bit's rate to zero means protecting it perfectly. The minimum number of protected bits to eliminate the linear term is exactly **108 per intermediate round**, since a vertex cover of each five-cycle needs three vertices and three suffice.

## 4. A criterion for eliminating the entire excess at order twelve

Let $T\ge2$ and let $P$ denote the subset of checks protected perfectly at each intermediate round. All others flip independently at a common rate $0<q<1$. Then

~~~math
C_T(q)=TC \quad\Longleftrightarrow\quad
\operatorname{rank}_{\mathbb F_2} H[P,L]=23
\quad\text{for every minimum X support }L.
~~~

If the rank condition holds, any unlike pair involving a nonsynchronous history differs somewhere on a protected check. No such pair can have a common observed record, so only the synchronous baseline contributes.

For the converse, a rank failure gives a proper nonempty $D\subset L$ with $HD$ supported on unprotected checks. If $2\le |D|\le22$, choose a split into two halves each meeting both $D$ and its complement. Place $D$ early and the rest late across one readout as before. Both histories are nonsynchronous, and the two different classes have overlapping noisy record distributions. By superadditivity this gives strictly positive excess over the baseline.

For a singleton or its complement, the three checks of one qubit are all unprotected. A separate witness deals with this case. The script supplies weight-12 errors $E,F,G$ with $E\cup F,G\cup F$ minimum logicals, $E,G$ differing by a stabilizer and $E$ contained in exactly one minimum logical. Hence the class of $F$ has only one error at this syndrome, while the class of $E$ has at least two. The support $F$ meets both blocks and can be translated to contain the given qubit. Put only that qubit early and the other eleven flips of $F$ late. This nonsynchronous history can produce the record of a synchronous late history. At that record the synchronous mass in the class of $F$ is strictly less than the largest class mass. Adding the new positive mass increases loss strictly, even if it changes the winning class. Other histories cannot decrease this loss. The argument works separately for each round when the protected subset varies over time.

### First nonvanishing order for any mask

Let $\delta$ be the minimum weight of $HD$ over all the proper nonempty subsets above with $HD$ zero on $P$, or infinity if none exist. When $\delta$ is finite,

~~~math
C_T(q)-TC=\Theta(q^{\lceil\delta/2\rceil}) \quad(q\to0^+).
~~~

For the upper bound, any record has likelihood of order lower than $\lceil\delta/2\rceil$ only from histories within $\lceil\delta/2\rceil-1$ unprotected flips and with matching protected bits. Two such histories of different classes must both be synchronous by the triangle inequality. Dropping all other histories changes the loss and the synchronous baseline by at most their combined mass. There are only finitely many records and histories.

For the lower bound in the nonsingleton construction, use a record halfway between the two centers, rounding toward either center if the distance is odd. The smaller of the two likelihoods has the stated order. For the singleton witness the distance is three. At a halfway record the increase from adding the minority history is bounded below by the smaller of its mass and the synchronous deficit to the winning class. The deficit is at least one synchronous late likelihood there. Thus the increase is at least of order $q^2$.

### Consequences for design

A minimum support touches as few as 34 checks. Summing over all 180 translates of one such support, a protected set of size $m$ supplies $34m$ touched protected rows in total. The rank test needs at least $23\cdot180$ rows, hence $m\ge122$. The [periodic-mask calculation](../noise_extra/PERIODIC.md) gives a sharp bound of **156** under the extra condition that the mask is invariant under at least six translations including the identity. It enumerates 600 attaining masks in 20 translation orbits. A separate construction with three symmetries uses 153 protected checks. Our unrestricted bound is therefore **122 to 153**.

## Reproduction

Run in this directory with a GCC or Clang C++17 compiler and standard Python 3.10 or later. Compare the first program's output with **degrees.txt**. The second program reads that file.

~~~sh
c++ -O3 -std=c++17 degrees.cpp -o degrees
./degrees ../distance/orbits24.txt > recomputed.txt
python3 -IB verify_noise.py
~~~

The linear-term test and protection test do not depend on the histogram. All shell-wide conclusions require the completeness calculation in [distance/PROOF.md](../distance/PROOF.md).
