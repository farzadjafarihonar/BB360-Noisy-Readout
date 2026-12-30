# Fully noisy final recovery for the 360-qubit bicycle code

## Two physical tasks

A noisy boundary measurement can mean either returning a quantum memory to the code space or reading a classical logical word destructively. The success criteria differ. The exact counts below apply to the first, with a separate reduction for the second at the end.

For **exact recovery**, the residual physical Pauli after decoding must be a stabilizer. Even a single correctable residual qubit error counts as failure. The decoder sees only reported bits. All reports, including the final ones, may flip. In the last round retain the original 180 Z checks for X-only faults, or all 360 checks for arbitrary Pauli faults. Add any predetermined stabilizer products, allowing repeated measurements, with physical weight at most $w$ after cancellations. The data are fixed during this round. The recovery itself is ideal or recorded as a Pauli frame.

**Theorem.** The minimum additional reports in the last round for joint data–syndrome distance 24 are as follows. The lower bounds allow arbitrary stabilizers including mixed Paulis.

| Maximum check weight | X data errors | Arbitrary Pauli data errors |
|---|---:|---:|
| 6–9 | 1,200 | 2,400 |
| 10–11 | 720 | 1,200 |
| 12–13 | 600 | 1,200 |

The two-sector weight-ten design achieves the same report count as the two-sector weight-twelve design by measuring mixed checks. These numbers measure final-round reports. A single mixed outcome is counted as one report. No claim concerns ancilla cost or realizability at a given circuit depth.

With any fixed finite number of intervals, independent data errors of probability $p$ and independent report flips of probability $\lambda p$ with fixed $\lambda>0$, the failure probability for optimal exact recovery changes from $\Theta(p^2)$ with only original final reports to $\Theta(p^{12})$ with any listed design. For arbitrary Pauli data errors assume every nonidentity Pauli type has a fixed positive fraction of $p$. This concerns the exponent. The theorem minimizes the reports for distance **24**. Distance 23 would suffice for the same exponent and correction of eleven faults. The [eleven-fault theorem](ELEVEN.md) solves that separate optimization at distance 23.

## Distance and the final boundary

Write $E$ for a final physical Pauli up to phase and $S$ for the stabilizer group. Use $|E|$ for the size of its support and $s(E)$ for its syndrome on the original final checks. Let $M$ append to $s$ the parities defining the extra reports, retaining the original bits. The relevant distance is

~~~math
D=\min_{E\notin S}\left(|E|+|Ms(E)|\right)
~~~

over allowed data errors. This is the quantum data–syndrome distance criterion for an exact return to the code space. We use the convention of [Ashikhmin, Lai and Brun](https://arxiv.org/abs/1907.01393) with all original redundant checks retained.

In fact $D$ is the minimum number of faults in a history giving the all-zero report record and a nontrivial final class modulo $S$. The net error requires at least $|E|$ data faults. The last record requires $|Ms(E)|$ faulty reports. Conversely place all the data errors in the last interval and flip exactly those reports. Earlier noisy measurements cannot increase this adversarial distance when a last data interval is available.

Two histories with identical reports and different final classes have a difference history of cost at least $D$. Data Pauli multiplication may cancel a fault or combine two into one. This can only decrease the cost relative to the sum. A minimum-fault explanation therefore succeeds for every history of cost below $D/2$. Conversely split a minimizing last-interval zero-record fault pattern into two parts of sizes $\lfloor D/2\rfloor,\lceil D/2\rceil$. They yield identical reports and different classes. Their smaller probability bounds any decoder's failure below by a positive constant times $p^{\lceil D/2\rceil}$. This proves the claimed exponent under the fixed-rate assumptions.

With only the original checks $D=4$. A singleton X error changes three reports. No singleton changes fewer in the chosen fault model. Any nonempty syndrome weighs at least two by the [two-check computation](../noise/TWO_CHECK.md), so an error of weight at least two with nonzero syndrome costs at least four. A nontrivial zero-syndrome error costs at least 24 by the [known distance](../distance/PROOF.md). That same logical witness proves $D\le24$ for every design.

## Lower bounds by singleton faults

Each of the 360 singleton X errors needs at least 23 distinguishing reports to attain $D=24$, and three are already present. The Z support of each extra stabilizer can distinguish at most its own number of qubits. Thus 7,200 additional qubit incidences are necessary. Pure components have even weight. The [short-check census](../noise/AUXILIARY.md) gives maximum Z-component weights 6, 10 and 12 in the three stated ranges, yielding the first column.

For arbitrary Pauli faults sum the requirements for all singleton X and singleton Z errors. A check $X^u Z^v$ contributes $|u|+|v|$, counting Y sites twice. The short-check census gives no mixed checks below ten. Each mixed check through weight thirteen uses two original generators, one per sector, so the sum of component weights is twelve. Pure checks have weight at most twelve here. The resulting 14,400 required incidences counted with this multiplicity give the second column.

More generally, for any stabilizer code with no singleton stabilizers, attaining exact joint distance $d$ requires the total physical weight of **all** reported stabilizers to be at least $n\lceil3(d-1)/2\rceil$. At each site the three possible singleton Paulis each need $d-1$ distinguishing reports. Each nontrivial check factor distinguishes exactly two of the three. This elementary incidence obstruction explains the large cost of exact return as distance grows. It does not apply to a recovery criterion that permits small residual errors.

## X-error designs

Index rows by $i=(x,y)\in\mathbb Z_{30}\times\mathbb Z_6$. Write $A=\{(9,0),(0,1),(0,2)\}$ and $B=\{(0,3),(25,0),(26,0)\}$ as in the [matrix convention](../noise/TWO_CHECK.md). Let $c(i)=x+y\bmod3$. Each of $A,B$ contains all three colors. Write $s=H_Z E$ for the original syndrome of an X error, $t=|s|$ and $k=|E|$. We have $t\le3k$, $t\equiv k\bmod 2$, and $t=2$ implies $k\ge12$ by the two-check calculation. It suffices to handle $t\ge2$ by the distance and image conditions.

### Weight six

Take **total** row multiplicities 7, 8, 8 for colors 0, 1, 2. There are 1,200 additional reports. Each qubit sees all three colors, giving 23 reports. For $t=2$ we have $k+7t\ge26$. For $t=3$ a nonsingleton has $k\ge3$, so $k+7t\ge24$. Larger $t$ are immediate. For arbitrary Pauli errors take the dual construction also, inverting coordinates and swapping blocks. A nonstabilizer Pauli has a nonstabilizer component, and the total cost dominates that component's cost.

### Weight ten

Take the 180 translates of each pair of rows with displacements

~~~math
(0,1),\quad(9,-1),\quad(1,0),\quad(25,-3).
~~~

Each product has physical weight ten. The resulting 720 edges form a simple 8-regular triangle-free graph, checked directly from the four offsets. If $b$ is the number of edges induced by the nonzero syndrome vertices, the reports have weight $9t-2b$, including the original checks. At $t=2$ the data cost suffices. At $t=3$, $b\le2$ gives at least 23 reports. For $4\le t\le15$ use $b\le\lfloor t^2/4\rfloor$ by Mantel's theorem, giving $9t-2b+\lceil t/3\rceil\ge24$. At $t=16,17$ the horizontal and vertical edges each have at least two crossing edges, since neither size is divisible by 30 or 6. Thus $t+4+\lceil t/3\rceil\ge24$. For $t\ge18$ the original bits and data cost suffice.

### Weight twelve

For every $i$ take one product on each row triple $i-A$ and $i-B$. Take a second copy of both when $c(i)\ne0$. This gives 600 products. Each has physical weight twelve. Every qubit belongs to 20 extra reports, each check vertex appears in ten extra triples, each row pair occurs in at most two, and the graph joining row pairs in a triple has no four-clique. These finite properties are checked in [the verifier](verify_terminal.py).

With $t=2$ neither displacement of a valid syndrome pair occurs in a triple, giving 22 reports and $k\ge12$. For $t=3$ a singleton error gets 23 reports. Otherwise $k\ge3$ and there are at least $11t-4\binom{t}{2}=21$ nonzero reports. Indeed a triple loses at most two relative to the sum of its individual incidences for every selected pair it contains. At $t=4$ the absence of a four-clique yields at least $44-4\cdot5=24$ reports.

The full first copy of the two triple families gives $H_Z^T s'$ up to a permutation, where $s'$ is $s$ reflected by negating both coordinates. This is because the columns of $H_Z$ have supports $i+A$ or $i+B$. Every nonzero dependency of the Z rows weighs at least 80. The verifier obtains 9, 48, 6 dependencies at weights 80, 90, 120 by binary elimination. For $5\le t\le23$ the word $H_Z^T s'$ must have weight at least 16. Otherwise the short-check census gives a representation with at most three rows, yielding a nonzero dependency of weight at most 26. At $t=5$ add the five original reports and $k\ge3$. At $t\ge6$ use $16+t+\lceil t/3\rceil\ge24$ until $t=23$, and for $t\ge24$ the original bits suffice.

## Mixed weight-ten design for arbitrary Pauli errors

Take the nine distinct offsets in $A+B$, in the order obtained by looping over $A$ and then $B$ in the displayed order. For the first six offsets $d$ take every product of X row $i$ and Z row $i+d$. For the seventh take the same products only at $c(i)\ne0$. The rows meet in two physical qubits, giving weight ten. There are exactly 1,200 reports. The product of commuting Pauli rows has a known phase that is incorporated into the readout convention.

In the bipartite graph of these products every vertex has degree six or seven, and two vertices on the same side have at most three common neighbors. A singleton X or Z error changes 23 reports in total. The verifier checks these properties. Write $t$ for the sum of the two syndrome weights. With only one nonempty sector the reports have weight at least $7t$. At $t=2$ the affected data component has weight at least twelve. At $t=3$ its weight is one or at least three, and in the former case the report record is the singleton record even if the other component is nonzero. All larger values suffice.

If both sectors are nonempty let $a\le b$ be their syndrome weights, each at least two, with $a+b=t$. For $e$ induced bipartite edges there are at least $7t-2e$ reports. To bound $e$, write $e=bj+r$ with $0\le r<b$. Count ordered pairs of neighbors of each selected vertex on the larger side, restricting to the smaller selected side. The sum is minimized by balanced degrees and bounded above by the common-neighbor count. Hence

~~~math
bj(j-1)+2rj\le 3a(a-1).
~~~

For each $4\le t\le23$, maximizing over these integers with $e\le ab$ gives the respective report lower bounds
~~~text
20 23 24 29 28 31 30 33 32 35 32 35 32 33 30 31 26 27 22 23
~~~
At $t=4$ the two-bit condition requires at least twelve data faults. Else $|E|\ge\lceil t/6\rceil$ suffices throughout, since a Y can flip up to six original checks. At $t\ge24$ the original reports suffice. This proves the matching upper bound even at cap ten.

## Destructive computational-basis readout

For a distinct operational task, encode a uniformly random 12-bit logical computational word, allow X faults in $T$ intervals and measure all physical qubits destructively in the computational basis with independent readout flips of probability $p$. Measure the Z stabilizers noisily after each interval, including immediately before destruction. There is **no independent perfect syndrome measurement**. Assume ideal projective stabilizer measurements with classical bit flips and no data disturbance inside each round.

Let $C=\ker H_Z$ and $S_X=\operatorname{row}H_X$. A logical computational word labels a coset in $C/S_X$. Its noiseless physical output $U$ is uniform over this coset, hence uniform on $C$ after averaging the prior. Let $F$ combine the physical X flips and final readout flips. The observed physical word is $Y=U+F$, and $H_ZY=H_ZF$. Conditional on a fault history, any $Y$ with this syndrome has the same likelihood $1/|C|$. The intermediate record depends only on the fault history. Thus at fixed observed $Y$ the posterior on histories is exactly the one given the intermediate records and $H_ZF$. The map $F+S_X\mapsto Y+F+S_X$ bijects the possible final error classes with the logical words.

Consequently the optimal classical word-error probability equals the logical-class failure probability for **$T+1$** intervals with exact final syndrome, counting destructive bit noise as the last data interval. The [joint theorem](../noise/JOINT.md) applies with this substitution. For example, with equal rates and no extra reports the increase over perfect intermediate reports at the same destructive error rate is $1{,}872{,}098{,}640\,T p^{13}+O(p^{14})$. This reduction reads classical logical information and destroys the quantum state. The exact-return theorem above handles the separate case of preserving an unknown quantum state.

## Verification and context

Run the following command at the repository root. Omit the CSV option to verify without writing files.

~~~sh
python3 -IB terminal/verify_terminal.py --csv reproduced.csv
~~~

Compare with [terminal_schedule.csv](terminal_schedule.csv). Indices are zero-based, apart from the serial number. Each model and cap identifies a separate set of extra reports. The mixed cap-ten design applies for caps ten through thirteen.

Related work includes [quantum data–syndrome codes](https://arxiv.org/abs/1907.01393), [Rowshan on BB redundancy](https://arxiv.org/abs/2601.01137), [Guttentag and Gómez-Fonseca on bounded-weight products](https://arxiv.org/abs/2605.25317) and [Anker and Marvian on measurement schedules](https://arxiv.org/abs/2509.07288). The new optimization here is for this fixed BB360 code, the original reports retained, and an exact return criterion with a static final batch. A protocol tolerating residual correctable errors can need fewer measurements. The result gives no minimum number of rounds for circuit-level fault tolerance.
