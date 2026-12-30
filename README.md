# Noisy syndrome measurements for the [[360,12,24]] bicycle code

Farzad Jafarihonar · Åbo Akademi University · 30 December 2026

[Physics Commons Problem 3](https://openrsi.foundation/openrsi-physics/tasks/ctl-bb360-v2/) asks about the distance of a quantum memory. The distance is known. The question here is how many noisy stabilizer measurements are needed to preserve logical information during storage and to recover the state at the end.

The two results use different criteria for success. Both assume independent faults and static data during each measurement batch. One report is one measured stabilizer outcome. Its physical weight is the number of qubits on which that stabilizer acts.

## Logical failure during storage

Take $T\ge2$ fixed data intervals. Start at zero syndrome and supply an exact final syndrome. For independent X errors of probability $p$ per qubit per interval, report all 180 Z checks between intervals. If each report also flips with probability $p$, the increase in optimal logical failure over noiseless readout is

~~~math
P_{\rm fail}(p,p)-P_{\rm fail}(p,0)
=1{,}872{,}098{,}640(T-1)p^{13}+O(p^{14}).
~~~

The [derivation](noise/JOINT.md) counts two ways to confuse histories. Twelve data faults and one report fault can occur on each side. Eleven data faults and two report faults can also compete with thirteen data faults alone. The second case contributes 898,603,200 per boundary to the displayed coefficient.

The following designs remove the order-thirteen term. Each number is the minimum under the rules in its row.

| Measurement rule | X errors | Depolarizing errors | Maximum weight |
|---|---:|---:|---:|
| [Keep the original checks and choose additions in advance](noise/AUXILIARY.md) | 36 extra per round | 72 extra per round | 12 |
| [Keep the original checks and choose additions after seeing their reports](noise/ADAPTIVE.md) | 3 extra in total | 3 extra in total | 12 |
| [Replace the original checks while preserving all noiseless syndrome information](noise/BASIS.md) | 174 per round | 348 per round | 10 |

The [adaptive policy](noise/policy.py) acts only on the first nonzero vector of original reports. Its mean number of extra reports for X errors is $19{,}620(T-1)p^2+O(p^3)$. For the [174-check basis](noise/basis.txt), ten is also the smallest possible maximum weight at that report count. The basis increases the sum of physical check weights from 1,080 to 1,716. The optimal report count alone says little about circuit cost. The leading data-only error remains of order twelve.

## Final recovery when every report is noisy

Now require a residual error that is a stabilizer. Even a single correctable residual qubit error counts as failure. Retain the original final checks and add predetermined stabilizer products. The minimum numbers of extra final reports for [correcting every pattern of up to eleven data and report faults](terminal/ELEVEN.md) are

| Maximum physical weight | X errors | Arbitrary Pauli errors |
|---|---:|---:|
| 6 | 1,140 | 2,280 |
| 10 | 684 | 1,140 |
| 12 | 570 | 1,140 |

These [explicit schedules](terminal/eleven.csv) attain data–syndrome distance 23. A logical operator of weight 24 rules out guaranteed correction of twelve faults. A [separate calculation](terminal/README.md) gives the minimum budgets for distance 24 and treats destructive readout of an encoded classical word.

## Reproduction

From the repository root, use Python 3.10 or later. The first command checks the supplied certificates, recomputes the measurement schedules and runs the small exact decoders. The second also builds and runs the exhaustive searches with a GCC or Clang C++17 compiler.

~~~sh
python3 -IB verify.py
python3 -IB verify.py --full --threads 2
~~~

For a specific example of the adaptive policy, pass the row indices of the negative Z-check outcomes at the first nonzero round.

~~~sh
python3 -IB noise/policy.py --z 21 48 54 81 168 174 --cap 12
~~~

The three returned products use rows $(0,153,174)$, $(6,12,165)$ and $(33,54,60)$. See the [work log](log.md), [verification output](replay.log) and [SHA-256 manifest](SHA256SUMS).

## Scope and prior work

The proof starts with the [two-check classification](noise/TWO_CHECK.md) and [optimal decision rule](noise/GENERAL.md). The [related work](RELATED_WORK.md) distinguishes the measurements studied here from prior results on distance, logical supports and perfect readout. The [distance enumeration](distance/PROOF.md) and [energy calculation](energy/README.md) provide additional checks.

The original distance checker accepts the [weight-24 witness](submission/logical.txt) at L1. Its [verdict](check_output.txt) applies only to that witness. The noisy-readout results require the arguments and verification programs in this repository. This community extension consulted earlier submissions and post-cutoff publications, which precludes a blind benchmark entry.

OpenAI Codex assisted with the derivations, programming, literature search and verification. The results have not undergone external peer review.

Text and data are available under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is available under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
