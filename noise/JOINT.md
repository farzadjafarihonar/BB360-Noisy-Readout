# Exact leading cost of noisy readout as both error rates vanish

## Equal rates and the general formula

Use the [readout model](AUXILIARY.md) with a fixed number $T\ge 2$ of intervals, exact final syndrome and independent faults. Put $a=1$ for X-only faults, and $a=1/3$ for depolarizing data faults with both check sectors reported. Each allowed nonidentity Pauli on a given site in one interval has probability $ap$. Use the optimal decoder of the final logical class. Define

~~~math
\Delta(p,q)=P_{\rm fail}(p,q)-P_{\rm fail}(p,0).
~~~

Both terms use the same data error rate $p$. Let $N$ count surviving cycle edges summed over intermediate rounds and relevant sectors. An edge survives when both endpoints have identical auxiliary labels in the round under consideration.

**At comparable rates**, with $q=\lambda p$ and fixed $\lambda>0$,

~~~math
\boxed{\displaystyle
\Delta(p,\lambda p)=N p^{13}
\left[5{,}408{,}308\,a^{12}\lambda+
4{,}992{,}240\,\min\{a^{13},a^{11}\lambda^2\}\right]+O(p^{14}).}
~~~

With X faults, $\lambda=1$ and the original checks alone, this gives **$1{,}872{,}098{,}640(T-1)p^{13}+O(p^{14})$**. Substituting $q=p$ in the [iterated expansion](README.md) would miss the second contribution. The crossover is at $\lambda=a$. Higher terms in the noiseless failure probability cancel in this comparison.

**Uniform result.** Let $p,q$ tend to zero through positive values in any relation. Define

~~~math
B=4\left(\tfrac12\binom{24}{12}-1\right),\qquad
A_d=2\left[\binom{24}{12-d}-2\binom{12}{12-d}\right]\quad (1\le d\le10).
~~~

Then, with $\epsilon=\max(p,q)$,

~~~math
\boxed{\displaystyle
\Delta(p,q)=N\left[
B(ap)^{12}q+\sum_{d=1}^{10} A_d
\min\{(ap)^{12+d},(ap)^{12-d}q^2\}\right]
+O(p^{12}q\sqrt{\epsilon}).}
~~~

The minimum in the term indexed by $d$ compares the mass of $12+d$ data errors with that of $12-d$ data errors and two faulty reports. Relative to $(ap)^{12}q$ this term has factor $\min\{(ap)^d/q,q/(ap)^d\}$. Thus for $q=\lambda p^\beta$ with fixed $\beta>0$ the additional terms affect the leading coefficient only at integer $\beta$ from one through ten.

Since the first term is positive, the [exact budget curve](AUXILIARY.md) minimizes the leading penalty across all these regimes. With at most $m$ added reports per intermediate round and weight limit $w\le14$, the minimum $N$ is $(T-1)f_h(r(w)m)$, with $h=36$ or $72$. With weight at most twelve, 36 extra reports in the X model or 72 in the depolarizing model leave $\Delta(p,\lambda p)=O(p^{14})$. The asymptotics assume fixed $T$ and no data changes during a round of measurements.

## Comparing the two decoders directly

The X proof assumes distance 24 and uses the [two-check facts](TWO_CHECK.md). Depolarizing noise additionally uses [purity of the minimum shell](../energy/README.md). Work at a fixed final syndrome and observed noisy record $y$. Call the exact intermediate record $z$ the center of a history. Write $W_i(z,y)$ for the joint probability mass at these records, the given final syndrome and final logical class $i$. The contribution to excess loss is

~~~math
\sum_z \max_i W_i(z,y)-\max_i \sum_z W_i(z,y).
~~~

The first term counts correct decisions with access to the exact record. Given the exact record, the report channel is independent of the logical class. Summing over $y$ therefore recovers perfect-record success. The second term uses only the noisy record. Their difference is nonnegative, and vanishes if all centers share a maximizing class.

For an event with $k$ data and $r$ report faults use the size $p^kq^r$. Its actual mass is $(ap)^k q^r(1-p)^{360T-k}(1-q)^{M-r}$ with $M$ the total number of interim reports. Delete all events of size at most $\tau=p^{12}q\sqrt{\epsilon}$. This changes the summed expression by $O(\tau)$ since each maximum changes by at most the deleted mass and the experiment is finite.

A positive excess requires a pair of different classes at different centers. Call this a crossing pair. For every retained crossing pair,

~~~math
k+k'\ge24,\qquad r+r'\ge d_H(z,z')\ge2.
~~~

Distance gives the first inequality. The second uses the absence of single-bit syndrome differences in each sector and retention of every original check. If either bound were strict the product of sizes would be at most $p^{24}q^2\epsilon=\tau^2$, which is impossible. Consequently both are equalities and each size in a crossing is less than $p^{12}q/\sqrt{\epsilon}$. Replacing the no-fault factors by one in these events costs $O(\tau)$.

Every data flip of a crossing pair is on a different qubit across both histories. Any reuse would make the final difference weigh at most 23. Their union is a minimum logical $L$, pure X or pure Z, so the two histories have the same Pauli type. At distance two, all flips lie in two adjacent intervals around one round $j$, partitioned in time as $D,D'$ or $D',D$ from the two-check calculation. The union is one of 180 exceptional translated supports in its sector. Its corresponding edge survives in round $j$. Within a sector a set of at least ten qubits identifies at most one exceptional support, by the overlap bound of nine.

## One report fault on each side

Here $y$ is one bit from each center and cannot itself be an exact record. Every retained history thus has at most twelve data faults, because $p^{13}q\le\tau$. A crossing needs twelve on each side.

Whenever the split of $L$ into the two physical supports is $\{D,D'\}$, both histories are synchronous, with all flips in one interval. Both centers then have the same set of synchronous possibilities across classes, simply placed at their respective times. Both contain both classes. Every additional retained history would have to compete across centers with a synchronous one and so be synchronous itself, since a synchronous twelve must occupy one whole time half. All represented centers therefore have proportional class masses, contributing zero excess.

For any other split both histories use both intervals. A history of a different class at the same center as one of them is impossible. The syndrome increments in each interval would agree, and the product in each would weigh at most $11+12<24$, hence be a stabilizer. Any additional history must then compete across centers with at least one of the two. The shared history fixes $L$ by its twelve qubits, fixes $j$ by its times and identifies the earlier half by its early sites. Its competitor is unique. The excess is the smaller of the two masses.

There are $\binom{24}{12}/2-1$ remaining unordered splits, two choices of earlier half, and two records one flip from both centers. This gives $B=5{,}408{,}308$ observations per surviving edge, each costing $(ap)^{12}q$ to the stated precision.

## Two report faults against none

Here $y$ is an exact center. Every history away from $y$ has at least two report faults, hence at most eleven data faults after deletion. They all belong to one logical class $A$ by distance. A crossing compares a history $E$ away from $y$ with $12-d$ faults and a history $F$ at $y$ outside $A$ with $12+d$ faults, for $1\le d\le12$.

The history $F$ always occupies both intervals. For fixed $F$ its support determines $L$, its two times fix $j$, and its earlier sites specify the early half. Thus $E$ is unique and no other retained history occurs away from $y$. Conversely the two changed bits between the center of $E$ and $y$ specify the sector, round and edge. The two-check search shows that the edge determines the unordered pair $D,D'$. For nonempty $E$ any one flip of $E$ determines the time order, hence $F$ is the only retained history outside $A$ at $y$.

* If $E$ is nonempty and synchronous it lies entirely in one half, say $D$. Then $F$ uses $D\setminus E$ in that interval and all of $D'$ in the other. Replace $D'$ by $D$ in $F$. The center stays the same since $D$ and $D'$ have identical syndromes. The final error is $E$, so this is a class-$A$ history with the same probability as $F$. Adding more mass in $A$ gives zero excess. For empty $E$ the two time orders of $D,D'$ have matching class-$A$ histories using $D,D$ and $D',D'$, again giving zero excess.
* If $E$ uses both intervals, each piece of $F$ is a proper nonempty subset of its time half. We show that $F$ is then the only retained history at its center, including class $A$.

For the last assertion, every proper nonempty subset $G$ of $D$ is the **unique** minimum preimage of its syndrome in that sector. Replacing $G$ by another preimage of weight at most $|G|$ in $D$ would give, by symmetric difference with $D\setminus G$, a preimage of $HD$ of weight at most twelve. Equality is necessary. It forbids cancellations and keeps $D\setminus G$, thus excludes the disjoint solution $D'$. The only possibility is $D$ itself, proving uniqueness. Interchange $D,D'$ for the other half. For depolarizing data, apply this first to the matching binary component. Equality leaves the other component supported on $G$ with zero opposite syndrome. Full column rank on $L$ in the opposite check matrix forces that component to vanish.

The center and final syndrome fix the syndrome increment in every interval. Applying this uniqueness result to both increments, every other history at $y$ must use at least one more data fault than $F$. Its size is at most $p$ times that of $F$, hence at most $\tau$ by the crossing bound. This proves the assertion. Thus the excess from a nonsynchronous $E$ is precisely the smaller of the two masses up to the stated error.

Of the $\binom{24}{12-d}$ choices for nonempty $E$, exactly $2\binom{12}{12-d}$ are synchronous. Each remaining choice determines both histories for each of the two time orders. The two erroneous readouts on the $E$ side are fixed. No additional factor of two occurs. For $d=11$ there are no nonsynchronous choices. For $1\le d\le10$ the count is $A_d$, with $A_1=4{,}992{,}240$.

These counts can use **all** the listed splits even after truncation. If one side of a listed crossing was discarded, its proposed minimum is at most $\tau$. The total error remains $O(\tau)$ by finiteness. The uniqueness arguments count each retained positive observation once. This proves the uniform formula.

At $q=\lambda p$ only the $d=1$ minimum contributes through order thirteen. The error bound improves from $O(p^{13.5})$ to $O(p^{14})$ because each mass is a polynomial in $p$ on this ray. Finitely many maxima of polynomials each select a fixed polynomial sufficiently close to zero on the right. Only integer powers can occur there.

## Robustness and checks

The same formula holds if each added measurement has its own independent flip probability $O(q)$ while original bits have rate $q$. The size bound then holds up to fixed factors. In every contributing crossing only original bits flip, because the two original bits already exhaust the report-fault budget. Synchronous cancellation requires only a common report channel across classes. Even for nonpolynomial auxiliary rates, on the ray $q=\lambda p$ one can truncate at thirteen total faults directly. A retained crossing pair must then have exactly thirteen faults on each side by the same two inequalities. All its no-fault factors are $1+O(p)$, yielding the same $O(p^{14})$ remainder.

[Joint counting code](joint.py) verifies the split counts and tests the calculation against exact optimal decoding on small repetition codes with one ambiguous cut. These small cases test the argument independently. The code-specific inputs for the 360-qubit claim are checked by [two_check.py](two_check.py), the [distance search](../distance/PROOF.md) and, for depolarizing noise, the [minimum-support check](../energy/shell_paths.py).
