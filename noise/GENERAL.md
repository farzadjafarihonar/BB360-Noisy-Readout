# How many measurements buy another power of error suppression?

There are two distinct questions. One asks how often a quantum memory fails. The other asks how much failure probability **is added by noisy reports**, compared with ideal reports on exactly the same data. The following results address the second question. They include an exact exponent formula with ties, a simpler sufficient test with matching obstructions, and a closed solution at every order for repeated checks on the 360-qubit bicycle code.

## 1. Model

Take a stabilizer code encoding at least one qubit, working modulo Pauli phases. Write $H$ for a complete syndrome map, possibly with dependent rows. Errors with the same syndrome are in the same class if their product is a stabilizer. Denote the minimum weight of a nontrivial logical Pauli by $d$. Either use all Pauli faults or restrict the entire discussion, including $d$, the image and the class minima, to a binary sector closed under products such as X faults on a CSS code. Assume every allowed one-site fault has positive probability proportional to $p$, with idle probability $1-O(p)$, independently per site and time. Fixed positive biases are allowed.

Start at zero syndrome. There are $T\ge2$ fixed data intervals. At each intermediate boundary $j$, the noiseless reports on syndrome $s$ form the binary vector $R_js$, given by a predetermined list of stabilizer products. The map $R_j$ must be **injective on the valid syndrome image**, as happens whenever all original checks are kept. There are no data changes inside a measurement round. Each reported bit flips independently at rate $\lambda p^\beta$ with fixed $\beta,\lambda>0$. The exact final syndrome is supplied to both decoders. The loss is the probability of choosing the wrong final logical class, using the optimal decision from the available information. The quantity of interest is

~~~math
\Delta=P_{\rm fail}(\text{noisy reports})-P_{\rm fail}(\text{exact reports}).
~~~

Throughout, the code, times, lists and rates apart from the small parameter are fixed. A larger exponent of $\Delta$ indicates smaller asymptotic readout cost. It need not increase the exponent of the total failure probability. Empty minima are interpreted as infinity. All per-round assertions concern predetermined schedules, with no adaptive choice of the measured checks.

## 2. Exact formula retaining ties

Fix a final syndrome $s$. Choose any common labeling of its logical classes. Write $b_{s,z,i}(p)$ for the joint probability of final syndrome $s$, exact intermediate record $z$ and class $i$, before report noise. These probabilities are polynomials in $p$ under the stated independent linear data rates. Let

~~~math
g_{s,z,i}=\max_\ell b_{s,z,\ell}-b_{s,z,i}.
~~~

For sufficiently small positive $p$ the maximum selects a fixed polynomial, since there are finitely many. Write $g_{s,z,i}=c_{s,z,i}p^{\gamma_{s,z,i}}+o(p^{\gamma_{s,z,i}})$ for positive leading coefficient $c$, taking $\gamma=\infty$ when the gap vanishes identically. Let $Q(y\mid z)$ be the binary report channel. Then

~~~math
\Delta=\sum_{s,y}\min_i\sum_z Q(y\mid z)g_{s,z,i}.
~~~

Indeed ideal success, also sampling and ignoring the noisy observations, sums $\sum_z Q(y\mid z)\max_\ell b_{s,z,\ell}$ at each $(s,y)$. Noisy success uses $\max_i\sum_z Q(y\mid z)b_{s,z,i}$. Subtracting gives the identity. All summands inside the minimum are nonnegative. It follows that the **exact leading exponent** of $\Delta$ is

~~~math
E=\min_{s,y}\max_i\min_z
\left[\gamma_{s,z,i}+\beta\,d_H(y,z)\right].
~~~

When $E$ is infinite the excess is identically zero near zero. For finite $E$, at each minimizing $(s,y)$ take the classes attaining the middle maximum. For each of these classes sum $c_{s,z,i}\lambda^{d_H(y,z)}$ over its minimizing $z$. Take the smallest of these sums, then add over minimizing $(s,y)$. This gives the exact leading coefficient, since a minimum of positive functions first selects the largest exponent, then the smallest coefficient. This prescription also handles a tie between exact decisions that is broken only by higher-order probabilities.

Equivalently, for any real $K$, suppression through order $K$, meaning $\Delta=o(p^K)$, holds precisely when for every $(s,y)$ the sets

~~~math
\{i:\gamma_{s,z,i}+\beta\,d_H(y,z)>K\}
~~~

have a common element over all $z$. This compatibility test can use many centers. Two-center tests alone need not account for arbitrary ties. The identity requires only a class-independent report channel given the record. It remains valid for rank-deficient reports if both decoders use that same reduced record as their baseline. In that case the baseline itself can already lose information compared with the full exact syndrome history.

## 3. A one-boundary bound for every storage time

The exact formula can be costly. The next test only uses one-interval syndrome cosets and the lists of checks. For each nonzero valid syndrome $v$, minimize weight separately in each logical class of $v$. Let $\mu_1(v)\le\mu_2(v)$ be the two smallest minima from **different classes**, allowing equal values. Put $D(v)=\mu_1(v)+\mu_2(v)$ and $w_j(v)=|R_jv|$. Necessarily $D(v)\ge d$. Define

~~~math
F_\beta(D,w)=
\min_{\substack{0\le i\le D,\ 0\le r\le w\\i,r\ \mathrm{integers}}}
\max\left\{i+\beta r,\ D-i+\beta(w-r)\right\}.
~~~

This is the minimum possible larger cost on distributing $D$ data and $w$ report faults between two sides. It is nondecreasing in either argument, since a fault can be removed from an optimal allocation. For all $T$,

~~~math
E\ \ge\ \min_{j,v\ne0}F_\beta(D(v),w_j(v)).
~~~

In particular for $q=\lambda p$, define

~~~math
D_*=\min_{j,v\ne0}\left[\mu_1(v)+\mu_2(v)+w_j(v)\right].
\qquad E\ge\left\lceil D_*/2\right\rceil.
~~~

**Proof.** At fixed $(s,y)$ a positive excess requires two histories with different classes and different exact records. Without such a pair either there is only one center or every center contains just the same single class. Pick a boundary $j$ where the two histories have different exact reports. Multiply their cumulative physical errors up to $j$ to obtain $U$, and their remaining errors to obtain $V$. Both have the same nonzero syndrome $v$, since the final syndromes agree. Their product is a nontrivial logical, so they have different classes. Across the two histories the total number of data faults is at least $|U|+|V|\ge D(v)$. The report faults together number at least $w_j(v)$ by the triangle inequality. If a history has $k$ data faults and $r$ report faults, its event mass at $y$ is $O(p^{k+\beta r})$. Thus at least one of the pair has cost at least the displayed bound. Deleting all events at or above the bound changes either success probability by at most their combined mass and eliminates all such pairs. Finiteness proves the inequality.

In fact $D_*$ is the exact minimum **sum** of fault counts for a pair of different classes with distinct centers and common observation. Realize $\mu_1,\mu_2$ in adjacent intervals around $j$ by taking their whole errors in one history and the empty history on the other side. Their common final syndrome is zero. Only that boundary differs, and one can assign its differing bits arbitrarily to one side or the other. Similarly, splitting the two supports arbitrarily, interval by interval, realizes any allocation in $F_\beta$. Even if the two representatives overlap physically, their faults occur at different times. This fact alone gives no guarantee that both histories win the ideal decision at their own centers. The next condition addresses this issue.

## 4. A matching obstruction without uniqueness of preimages

Let $U,V$ be any two errors of different classes with the same nonzero syndrome $v$, each minimum **within its own class**. Suppose $U$ is split into $U_1,U_2$ and $V$ into $V_1,V_2$, retaining the Pauli at each site of each piece. Assume all four pieces have weight strictly below $d/2$. Empty pieces are allowed. For any integer $r$ between 0 and $w_j(v)$,

~~~math
E\le\max\left\{|U_1|+|V_1|+\beta r,\ |U_2|+|V_2|+\beta(w_j(v)-r)\right\}.
~~~

To prove this, a subset $A$ of a class minimum $U$ is itself minimum within its class. Replacing it by a lighter error of that class and multiplying by the rest of $U$ would strictly decrease the weight of $U$ in its own class. Since $|A|<d/2$, no other class with syndrome $HA$ can have equal or smaller weight, by distance. The same holds for all four pieces. This argument allows arbitrary degeneracy within the preferred class.

History $i$ consists of $U_i$ in interval $j$ and $V_i$ in interval $j+1$, with zero elsewhere. Their exact records differ only at $j$, on $w_j(v)$ bits. The final syndromes agree and the final classes differ. Because each $R_j$ is injective on the image, the center and final syndrome determine every interval syndrome increment. The minimum possible data cost at each center is therefore attained by that history and all other histories of the same minimum cost at that center have the same class. Every competing class has strictly higher cost. The ideal winning gaps to other classes are thus of the order of the indicated data probabilities.

Choose $y$ on the Hamming geodesic between the two centers with distances $r$ and $w_j(v)-r$. No single decision can win at both centers. The exact nonnegative gap identity in Section 2 bounds the penalty below by a positive constant times $p$ raised to the larger displayed cost. Additional centers cannot reduce this lower bound. This proves the matching obstruction.

For $\beta=1$ the exponent bound of Section 3 is therefore **exact** whenever one minimizing pair has both weights at most $2\lfloor(d-1)/2\rfloor$. Split each representative as evenly as possible, orienting the two splits so the total data counts differ by at most one. Distribute the report faults to balance the overall counts. For general $\beta$ the same conclusion holds when a pair attaining the Section 3 minimum admits the required split at an optimizing allocation in $F_\beta$. A more general sufficient condition for the obstruction is that every piece is a global minimum for its own syndrome and all such minimizers agree in class. That property is exactly what the proof needs from the weight bound.

**Important qualification.** A cut of a minimum logical into weights $1,d-1$ can violate the sufficient balanced-split condition. So can other highly uneven pairs. Without a matching obstruction, Section 3 gives an upper bound on the loss, and Section 2 resolves the ties. Rank-deficient measurements can also invalidate the obstruction because each center may no longer fix the interval increments. Section 3 still applies to boundaries with $w_j(v)>0$ when comparing to a reduced exact baseline, omitting zero-weight cases from its minimization.

The weighting test can also be evaluated in one integer loop. For each report allocation $r=0,\ldots,w$ the two affine costs cross at $i_0=(D+\beta(w-2r))/2$. Check the two nearest integers bracketing $i_0$, clipped to $[0,D]$, and take the best result over $r$. To test the piece-size criterion for a given allocation, put $b=\lfloor(d-1)/2\rfloor$. For a representative of weight $a$ the possible sizes on side one run from $\max(0,a-b)$ through $\min(a,b)$ inclusive. Both representative intervals must be nonempty and their integer sum interval must contain $i$. This gives a finite exact test of the stated sufficient condition.

## 5. Designing extra measurements by covering syndromes

Keep the original complete lists $R_j^0$. An allowed extra measurement is specified by a binary functional $u$ on syndrome space. Any two products realizing that same functional agree on valid syndromes. Select $x_{j,u}$ independent reports of it. The augmented weight is

~~~math
w_j(v)=|R_j^0v|+\sum_u x_{j,u}\mathbf 1\{u(v)=1\}.
~~~

For any real target order $K$ define

~~~math
L_\beta(D,K)=\min\{w\in\mathbb Z_{\ge0}:F_\beta(D,w)>K\}.
~~~

This threshold exists since $F_\beta(D,w)\ge(D+\beta w)/2$. In particular $L_1(D,K)=\max\{0,2K+1-D\}$ for integer $K$. At every boundary the following simultaneous integer covering inequalities guarantee $\Delta=o(p^K)$,

~~~math
\sum_{u:u(v)=1}x_{j,u}\ge
\max\left(0,L_\beta(D(v),K)-|R_j^0v|\right)
\qquad(v\ne0).
~~~

For necessity take any $v$ with positive right side. If the obstruction of Section 4 can realize a pair with both costs at most $K$ at $w=L_\beta(D(v),K)-1$, then this constraint is necessary as well. Removing report faults from this allocation preserves the two cost upper bounds. Thus any design violating the constraint incurs a positive penalty through order $K$. In particular for $\beta=1$ the constraint is necessary whenever the two minima have weights at most $2\lfloor(d-1)/2\rfloor$. If every positive constraint has this property the design problem is exactly an integer multicover, and otherwise its sufficient and necessary subsets give two bounds. This reduction allows arbitrary candidate stabilizer products and additive costs. It need not be computationally efficient for a general code.

### The first unit of redundancy

As an example, suppose $d$ is even, the original image has no weight-one vector, and every single data fault has syndrome weight greater than two. To force $\Delta=O(p^{d/2+2})$ at $q=\lambda p$, only syndromes of original weight two with $D(v)=d$ need to be covered. Equality $D(v)=d$ means the two representatives are disjoint pieces of a minimum logical, each of weight at least two by the single-fault hypothesis. The obstruction therefore applies. Form a graph on original reports joining the two positions of each such syndrome. Added products must separate every adjacent pair. With no weight constraint the exact number of added reports is $\lceil\log_2\chi\rceil$, where $\chi$ is the chromatic number of that graph. Indeed the binary membership labels of the rows give a coloring, and any coloring encoded in bits yields products. If only repeated original rows are allowed, the optimum is the minimum vertex cover size. This criterion does not require the two pieces to have equal weight or the minimum preimages to be unique.

## 6. Exact all-order frontier for repeated BB360 checks

Let $\beta=1$ with any fixed $\lambda>0$. Use $h=36$ for X data with the 180 original Z checks, and $h=72$ for depolarizing data with both sectors and 360 original checks. Fix an integer $t\ge1$. The exact minimum **extra reports per intermediate round** needed for

~~~math
\Delta(p,\lambda p)=O(p^{13+t})
~~~

when repeating original checks is

~~~math
\boxed{m_t=h(5t-2).}
~~~

The same statement holds if arbitrary extra stabilizers of weight at most nine are allowed under the short-check classification. The construction attains $\Theta(p^{13+t})$. Thus these are exact best exponents over all finite budgets. The table shows the first three steps.

| Target excess | Extra reports, X data | Extra reports, depolarizing data |
|---|---:|---:|
| $O(p^{14})$ | 108 | 216 |
| $O(p^{15})$ | 288 | 576 |
| $O(p^{16})$ | 468 | 936 |

The inputs are the following finite facts. The code has $d=24$ and no weight-one syndrome in the original image. Each original weight-two syndrome corresponds to one edge of one of $h$ disjoint five-cliques. In each clique the edges with $D(v)=24$ form a five-cycle. Each cycle edge has two representatives of weight twelve in distinct classes. Every other original weight-two syndrome has $D(v)\ge25$. These properties follow from the two-check calculation and, for the two-sector model, the purity of every minimum Pauli. In particular a pair realizing $D(v)=24$ would have to split one pure minimum logical, so mixing fault types cannot add new critical edges.

**Necessity.** Let $a_x$ be the number of added copies of check $x$. For every cycle edge $\{x,y\}$ we need

~~~math
a_x+a_y\ge2t-1.
~~~

Otherwise its report weight is at most $2t$, and splitting the two twelves into sixes in Section 4 forces $E\le12+t$. Summing the five edge inequalities on each cycle gives $\sum_x a_x\ge\lceil5(2t-1)/2\rceil=5t-2$. Each nonidentity stabilizer of weight at most nine is one original row by the short-check calculation.

**Sufficiency.** Around every cycle use added counts $(t-1,t,t-1,t,t)$. This means $t$ or $t+1$ total copies including the original. A cycle edge has total weight at least $2t+1$, every other pair at least $2t$, and a syndrome of weight at least three has total weight at least $3t\ge2t+1$. Consequently $D_*\ge24+2t+1$, and Section 3 gives $E\ge13+t$. At least one edge has exactly $2t+1$ reports, so Section 4 gives equality. These arguments apply separately to every intermediate round, even if the schedules vary.

Equivalently, if $m$ extra reports are available per round the maximum exponent is

~~~math
13+\left\lfloor\frac{m+2h}{5h}\right\rfloor .
~~~

The case $m<3h$ follows from the uncovered edge obstruction with two original reports and from Section 3 applied to the original checks. Excess reports can be omitted. For the larger allowed weights whose products use at most $r$ original rows, the general lower bound is $\lceil h(5t-2)/r\rceil$. For this bound count all occurrences of row indices in the products, which dominate the numbers of edge distinctions even when a product contains both endpoints. Attaining this lower bound for $r>1$ and $t>1$ requires checking cancellations on other syndromes.

The arbitrary-order law concerns repeated reports in independent noise. It leaves the perfect-record contribution unchanged, and the final syndrome is exact. Increasing $t$ means choosing another finite experiment before taking the low-noise limit. The result gives no uniform control when $t$ or $T$ diverges with $1/p$.
