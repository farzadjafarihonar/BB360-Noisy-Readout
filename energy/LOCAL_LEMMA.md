# A local obstruction to paths with at most four defects

This argument gives a second proof of the lower bound for the 360-qubit bicycle code. It uses only a table of twelve directed differences. There is no search over syndrome paths and no assumption about the distance, the minimum logical supports or the rank of the code.

## Lemma

Let $G$ be a finite abelian group of order $n$. The check locations are the elements of $G$. A binary flip toggles a triple $t+T$ of checks, with one flip location $(t,T)$ for each $t\in G$ and each of two three-element sets $T=A,B$. Repeating a flip cancels it. The syndrome of a set of flips is the symmetric difference of their triples.

Let $D$ consist of all directed differences $a-b$ with $a\ne b$ in the same triple $A$ or $B$. Suppose $|D|=12$ and, for every $d\in D$,

~~~math
|D\cap(d+D)|=2,\qquad 2d\notin D,\qquad D\cap(2d+D)=\{d\}.
~~~

Then **any path from the empty error that never exceeds four violated checks has at most four currently flipped locations. It can return to zero syndrome only at the empty error.** There is no restriction on the number of steps or repeated flips. In fact the reachable syndrome graph at this cap has $1+49n$ vertices and $68n$ undirected edges.

### Geometry of pairs and triangles

Join two check locations if they lie in a common toggle triple, equivalently if their difference belongs to $D$. Every adjacent pair determines exactly one such triple, since the twelve ordered differences are distinct. In particular two distinct toggle triples meet in at most one check.

Take an edge with endpoints $t+a,t+b$ from $T=\{a,b,c\}$. Its two common neighbors are $t+c$ and $t+a+b-c$. Both are common neighbors by subtraction. They differ because $c-a=b-c$ would repeat a directed difference. The first hypothesis on common neighbors makes this list exhaustive. Thus every triangle of checks is a translate of $T$ or $-T$. The first triangle uses a single toggle triple for all three edges. The second uses three different toggle triples.

### All possible moves at cap four

Track the actual set of currently flipped locations, reducing repetitions modulo two. We prove closure of the following list under every allowed move.

1. **Empty set and singleton.** The first flip creates three defects. A second distinct triple must meet the first, hence meets it once and leaves four defects. Repeating the first flip returns to the empty set.
2. **Intersecting pair.** A third distinct triple must meet at least two of the four defects. It can meet at most one site of each previous triple. Thus it meets one of each at two different sites. The three pairwise intersections are distinct and form a triangle of checks. Its edges belong to three distinct toggle triples, so it must be a translate of $-T$ for some $T=\{a,b,c\}$. Write its vertices as $g+a+b,g+a+c,g+b+c$. Uniqueness of the triple containing an edge forces the flipped triples to be $g+a+T,g+b+T,g+c+T$. Toggling either member of a pair again simply leaves a singleton.
3. **Three flips forming that triangle.** The pairwise intersections cancel, leaving precisely the three sites $S=g+\{2a,2b,2c\}$. They are distinct because a nonzero difference of order two would equal its reverse. They are pairwise nonadjacent by $2d\notin D$. Undoing one flip returns to an intersecting pair. A fourth distinct triple must meet $S$ in exactly one point $u$. This leaves the other two old sites and two new ones, four defects in total.
4. **Four flips.** A legal next triple must contain at least two defects. Both old sites are impossible by nonadjacency. Both new sites force a reversal of the fourth flip, by uniqueness. For an old site $v$ and a new site $w$, the existence of the proposed triple would make $w$ a common neighbor of $u$ and $v$, since the fourth triple contains $u,w$. Writing $u=g+2a$ and $v=g+2b$, the last difference hypothesis forces $w=g+a+b$. But then the fourth triple must be $g+a+T$, the original triple through $u,w$. This contradicts its being a fourth distinct triple.

This exhausts the allowed moves, including reversals. The nonempty cases have syndrome weights $3,4,3,4$, proving the return statement.

### Counting the reachable graph

The allowed physical subsets above give distinct syndromes. For weight three the singleton syndromes are adjacent triples, whereas the syndromes after three flips have no adjacent pair. The latter determine the three flips uniquely. Indeed each pair $u,v$ in $S$ determines its unique common neighbor, and the edge from $u$ to that neighbor identifies the original toggle triple through $u$.

For weight four, the fourth-step syndromes have degree one. The pair syndromes have degree two or three. There are two reversals and at most one way to add a third distinct triple, since the difference between the two flip translations uniquely determines $a,b$ in the displayed construction. Two different pairs with the same syndrome would have to be disjoint as sets of flips, since equal toggle triples would be the same flip. Their reversals would then yield at least four distinct singleton neighbors. This is impossible. A fourth-step syndrome determines its unique three-flip neighbor and the flipped triple on their edge, so those syndromes are unique as well.

There are $2n$ singleton states. Each site belongs to six toggle triples, hence $n\binom62=15n$ intersecting pairs. There are $2n$ three-flip states, one for each choice of $g,T$. These are distinct because a nonzero translation preserving a triple would repeat a directed difference. Each such state admits $3(6-1)=15$ fourth flips, so there are $30n$ four-flip states. All listed subsets are attainable in the stated orders. This gives $1+49n$ vertices. Counting edges between successive levels gives $2n+2(15n)+3(2n)+30n=68n$.

## Application to BB360

Use $G=\mathbb Z_{30}\times\mathbb Z_6$, $A=\{(9,0),(0,1),(0,2)\}$ and $B=\{(0,3),(25,0),(26,0)\}$. For the X-error sector these are the two toggle shapes, with $B$ on the left block and $A$ on the right. Encode $(x,y)$ by $6x+y$ only **after** performing group arithmetic in the two coordinates. In this numbering

~~~math
D=\{1,5,6,27,33,58,59,127,128,153,159,174\}.
~~~

The following half-table suffices by negation. In every row $2d$ is outside $D$.

| $d$ | $D\cap(d+D)$ | $2d$ | $D\cap(2d+D)$ |
|---:|:---:|---:|:---:|
| 1 | 59, 128 | 2 | 1 |
| 6 | 33, 159 | 12 | 6 |
| 27 | 33, 174 | 48 | 27 |
| 33 | 6, 27 | 60 | 33 |
| 58 | 5, 59 | 110 | 58 |
| 59 | 1, 58 | 112 | 59 |

Running `python3 -IB differences.py` recomputes all twelve rows. The graph counts at $n=180$ are 8,821 vertices and 12,240 edges, agreeing with the independent breadth-first search.

The Z sector follows by inversion and block exchange. A sequence of single-qubit Pauli moves, including Y moves, projects to two binary paths with possible idle steps. Each projected violation count is bounded by the total, so a zero-syndrome endpoint at cap four must be the identity up to phase in both sectors. The lemma therefore excludes every nonidentity physical endpoint of zero syndrome, including stabilizers. The explicit peak-five generating paths in the energy calculation give the complementary upper bound.

## A family consequence

The test passes to lifts. Let $\pi:\widetilde G\to G$ be a surjection of finite abelian groups and choose any two triples lifting $A,B$ element by element. Their twelve directed differences project bijectively to $D$. Every common neighbor of $0,\tilde d$ belongs to the lifted difference set, so projection bounds their number by two. The two neighbors constructed above always exist. Likewise $2\tilde d$ is outside the lifted difference set and has exactly one common neighbor with zero, namely $\tilde d$. Thus the lower bound holds without a separate path calculation on any such lift.

For example take periods $(30r,6s)$ with positive integers $r,s$ and the same displayed offsets. Use the same CSS construction as for BB360. At least twelve logical qubits persist. Indeed each of the six independent dependencies among rows of either base check matrix pulls back to a dependency among rows of the corresponding lifted matrix. At each column the three summands in a pulled-back dependency agree with the summands in the base calculation at its projection. Surjectivity preserves independence. Each lifted check matrix therefore has rank at most $|\widetilde G|-6$.

There is also a matching upper bound for **nonidentity stabilizers** in this family. Each X generator flips the left triple $A$ and the right triple $B$ up to a common translation, with lifted symbols understood. Its six flips toggle checks at the nine sums $a+b$ for $a\in A,b\in B$. All nine are distinct, since a collision would repeat a directed difference between the two shapes. Each sum occurs at one left and one right flip. Alternating left and right gives the cut sizes $3,4,5,4,3,0$ of the complete bipartite graph on these two triples. Inversion and block exchange give the same Z construction. Concatenation at zero syndrome reaches every stabilizer at peak at most five. For general lifted **logical** operators the argument supplies only a lower bound. In particular it is not a scaling law or a prediction of finite-temperature lifetime.

## Relation to earlier work

[Physics Commons #614](https://github.com/OpenRSI-Foundation/physics-commons/issues/614) and [reviews #1399](https://github.com/OpenRSI-Foundation/physics-commons/issues/1399) and [#2826](https://github.com/OpenRSI-Foundation/physics-commons/issues/2826) already use low-defect syndrome components, loop labels and translated witnesses for the **different** period-seven trivariate bicycle code of [Xu and Xu](https://arxiv.org/abs/2611.06469). Review #2826 also counts shortest paths at optimal barrier. [Review #1440](https://github.com/OpenRSI-Foundation/physics-commons/issues/1440) discusses the distinct-difference test at cap three in [#1423](https://openrsi.foundation/openrsi-physics/commons/r/PCR-1423/) and develops larger-cap exclusions for that family. The extra common-neighbor hypotheses here are restrictive. For the Xu and Xu triples $\{0,e_x,e_y\},\{0,e_x+e_y,e_z\}$ at period seven, the edge $0,e_x$ has four common neighbors $e_y,-e_y,e_x-e_y,e_x+e_y$. The lemma does not explain that family's barrier. This is a local sufficient test, with no inference about thermal lifetimes.
