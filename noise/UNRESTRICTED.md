# What a change of basis can do without a weight cap

This is an existence calculation, separate from the [explicit sparse bases](BASIS.md). It uses the elementary random-measurement idea studied in [quantum data–syndrome codes](https://arxiv.org/abs/1907.01393) and [Delfosse, Reichardt and Svore](https://arxiv.org/abs/2002.05180). Here the physical code is fixed. The same choice of generators can serve two different objectives.

Let the full syndrome of a stabilizer code have rank $r$ on the allowed data errors, with $n$ physical sites and $b$ allowed nonidentity Pauli types per site. Use either the full Pauli group or a binary sector of a CSS code. Let $d$ be the corresponding distance. Set

~~~math
V(r,t)=\sum_{j=1}^{\min(r,t)}\binom rj
~~~

with an empty sum equal to zero. For integer $K$ form

~~~math
A=\sum_{k=1}^{d-2}\binom nk b^k V(r,d-1-k),\qquad
B_K=\sum_{k=1}^{K-1}\binom nk b^k V(r,2K-\max\{2k,d\}).
~~~

If $A+B_K<2^r-1$, there is an independent list of exactly $r$ stabilizer measurements satisfying both of the following properties.

* Used as the sole final batch, it has [exact-recovery data–syndrome distance](../terminal/README.md) $d$, even when the final reports are noisy.
* Used at every intermediate round, with an exact final syndrome in this second experiment, the excess logical failure over noiseless readout is $O(p^{K+1})$ when $q=\lambda p$ for fixed $\lambda>0$ and fixed finite storage time. This controls the difference of two failure probabilities. The ordinary data-only failure remains.

**Proof.** Choose any independent complete syndrome coordinates and multiply them by a uniformly random invertible binary $r\times r$ matrix. This corresponds to measuring the products selected by the rows directly, with independent report noise after measurement. For any fixed nonzero valid syndrome its new report string is uniform among the $2^r-1$ nonzero words by transitivity.

For a failure of the first property there must be a nonstabilizer with nonzero syndrome and weight $k$ whose report weight is at most $d-1-k$. A logical of zero syndrome cannot beat $d$. Union bounding over all errors of each weight gives probability at most $A/(2^r-1)$.

For the second property use the [one-boundary criterion](GENERAL.md). A syndrome $v$ with smallest preimage of weight $k$ has $D(v)\ge\max\{2k,d\}$. At most $\binom nk b^k$ syndromes have this minimum since each needs a representative. Hence the probability that any such syndrome has $D(v)+|Rv|\le2K$ is at most $B_K/(2^r-1)$. Avoiding all these events gives the desired order. No independence across different syndromes is needed. The same basis works for each intermediate round, so this union bound has no factor of $T$.

## BB360

The [integer check](bounds.py) computes these bounds before conversion to decimals.

| Model | $r$ | $b$ | $K$ | Upper bound on fraction failing either sufficient test | Guaranteed order of interim excess |
|---|---:|---:|---:|---:|---:|
| X only | 174 | 1 | 24 | 0.157 | $O(p^{25})$ |
| Full Pauli | 348 | 3 | 45 | 0.225 | $O(p^{46})$ |

The full-Pauli bound allows arbitrary mixtures of X and Z generators. These are sufficient orders and do not determine the largest possible exponent. There is no bound here on check weight beyond the block length, no claim of efficient decoding and no explicit witness meeting both sufficient tests. Dense stabilizers can be very costly. The terminal lower bounds with the original checks retained and a weight cap concern a different feasible set.
