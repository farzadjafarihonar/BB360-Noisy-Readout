# Two check pairs with the same minimum cost have different effects on logical decoding

## Result and provenance

The coefficient of the linear readout penalty for the [[360,12,24]] code follows from a separate search with **no input catalogue of minimum logical operators**. It uses the known X distance 24 for the interpretation of logical loss. The data-error searches themselves use only the two check polynomials. Run the following in this directory with Python 3.10 or later.

~~~sh
python3 -IB two_check.py
~~~

[Rowshan, *Metachecks in Bivariate Bicycle Codes*, Theorem 2, equation (28) and Section V](https://arxiv.org/html/2609.39121v2) characterized the full single-fault ambiguity classes of BB codes. The paper also studied partial remeasurement under static data and the minimum physical weight $\mu$ of a data error producing an ambiguous syndrome. Those are relevant prior results. Here we ask which pairs can change the leading logical loss in a noisy *history*. A two-bit syndrome of minimum cost 12 can have either one or two data-error preimages of that weight. That distinction turns out to decide whether the pair contributes.

Use $H=H_Z=[B^T\mid A^T]$ to measure X errors and $H_X=[A\mid B]$ for X stabilizers. On $\mathbb Z_{30}\times\mathbb Z_6$, let $A=x^9+y+y^2$ and $B=y^3+x^{25}+x^{26}$, with each shift having its one in the shifted column of a row. Check indices are $6x+y$ and qubit indices are $180b+6x+y$. The script verifies both binary ranks, commutation, and the translations by both coordinate generators.

## Distinguishing the two orbits

A pair $i,j$ is indistinguishable as single measurement faults from metacheck information alone precisely when $e_i+e_j\in\operatorname{im}H$. Binary elimination on the full image excludes every weight-one vector. Testing all pairs yields the following exhaustive list up to translation.

| Syndrome support | Displacement up to sign | Number of translates | Minimum data weight | Number of minimum preimages | Search nodes |
|---|---|---:|---:|---:|---:|
| $\{0,36\}$ | $(6,0)$ | 180 | 12 | 1 | 521,518 |
| $\{0,72\}$ | $(12,0)$ | 180 | 12 | 2 | 476,304 |

The minimum preimages in this order are

~~~text
{0,36}      30 36 42 63 69 90 218 219 220 271 272 324
{0,72}      18 24 51 78 84 90 96 111 123 138 144 171
{0,72}      198 200 202 253 254 306 324 325 326 327 328 329
~~~

For each target syndrome, start from no selected qubits with 12 additions allowed. The residual syndrome is the target plus the syndrome of the chosen set. Each nonzero residual row must be hit by an odd number of further qubits. A greedy packing of pairwise disjoint residual rows lower-bounds the number needed. If its size exceeds the budget, prune. Otherwise choose the lowest numbered residual row and branch on the first additional qubit of the target completion in that row. Exclude earlier siblings and all selected qubits. Every minimum solution follows exactly one branch at each step. A zero residual ends the branch since any strict extension cannot be minimum. Both searches return weight-12 solutions only, so they establish the minimum and list every minimizer.

The two preimages of $\{0,72\}$ are disjoint. Denote them by $D,D'$. The script checks $L=D\cup D'$ has zero syndrome and is outside the X stabilizer space. Its 180 translates are distinct, and any two overlap on at most nine qubits. These checks use binary elimination and direct translation.

A weight-two syndrome on a proper subset of *any* weight-24 logical support is also the syndrome of its complement there. Both pieces must have weight at least 12 by the table. They therefore have weight 12 each and are two distinct minimum preimages. Only the second orbit admits these, and its two pieces must be translates of $D,D'$. This proves the uniqueness needed below independently of an enumeration of all logical supports.

The full-image graph consists of 36 cliques of size five, one for each row and column residue modulo six. Thus Rowshan's static-data partial-repetition formula **applied here** would require $36(5-1)=144$ extra reports to resolve every single-fault ambiguity. The pairs that can contribute to the linear logical-loss penalty instead form 36 five-cycles within those cliques. Perfectly protecting bits in a noisy history and repeating checks on static data are different operations with different objectives. The two counts do not measure a hardware saving.

## From pair multiplicity to the logical-loss slope

Take $T\ge2$ fixed intervals with independent X flips at probability $p$ per qubit per interval, independent bit-flip readout noise $q$ on all intermediate Z-check reports, known zero initial syndrome and exact final syndrome. For optimal recovery of the final logical class, first take $p\to0$ at fixed $q$ and denote by $C_T(q)$ the coefficient of $p^{12}$ in the failure probability. Let $C$ be the single-interval value. We show

~~~math
C_T(q)-TC=973{,}495{,}440\,(T-1)q+O(q^2).
~~~

The value of $C$ is not needed here. Two competing histories in different logical classes with equal final syndrome must use at least 24 data flips between them by the distance bound. Truncate to at most 12 flips per history. This changes optimal loss by $O(p^{13})$ since deleting probability mass can change the unnormalized loss $\sum_i a_i-\max_i a_i$ by at most that mass, for logical-class weights $a_i$. A competing pair now has exactly 12 distinct qubits each with disjoint supports $E,F$ whose union is a minimum logical. The leading data likelihood of either is $p^{12}$. Histories with every flip in a common interval contribute exactly $TC$ in isolation for all $q$, because at each final syndrome their likelihood factor summed over the possible common intervals is independent of the logical class.

For a competing pair, let $U_j$ be the subset of $E\cup F$ flipped by intermediate round $j$ across the two histories. The exact records differ in that round on $HU_j$. A proper nonempty subset of a minimum logical cannot have zero syndrome, since one of the two resulting shorter pieces would be logical. Thus identical records for competing histories require all flips to occur in one common interval. At first order in $q$, an observed string can receive mass only from exact records at Hamming distance zero or one from it. Two different competing records giving such mass must then differ by exactly two bits, using the absence of single-bit syndromes.

Consequently precisely one round $j$ has a proper nonempty $U_j$. It must be $D$ or $D'$ up to translation. All data flips occur in intervals $j,j+1$. Of the $\binom{24}{12}/2$ unordered splits into $E,F$, omit $\{D,D'\}$, which gives only single-interval histories already counted. For any other split, both histories have flips in both intervals. There are two ways to choose the earlier piece and two distinct observed records one bit from each competing record. No third history can contribute at order zero or one to the same observation and final syndrome. It would have to compete with one of the first two histories. That shared history's 12 qubits fix the translated logical by the overlap bound, its two occupied times fix $j$, and its earlier qubits fix which piece is first. These data uniquely fix its competitor.

Each such observation gives leading loss $q+O(q^2)$ in $C_T(q)$. Elsewhere, the histories that extend over several intervals meet no different class within the one-bit observation radius and cannot affect first-order loss. The multiplier per intermediate round is therefore

~~~math
180\cdot 2\cdot 2\left(\frac12\binom{24}{12}-1\right)=973{,}495{,}440.
~~~

Each surviving edge requires at least one perfectly protected endpoint to suppress the linear term for that edge. Three vertices cover a five-cycle, and two cannot. The exact minimum is therefore **108 protected bits per intermediate readout**. This statement concerns the linear term only. It makes no claim about the full leading coefficient at arbitrary readout noise, a joint $p=q$ expansion, or a circuit noise threshold.
