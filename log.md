# Research log

30 December 2026 · Farzad Jafarihonar · Åbo Akademi University

This retrospective log records the computations, unsuccessful searches and checks. OpenAI Codex and parallel agents assisted with the mathematics, code, literature review and preparation of the text. The verification output is a replay. The full agent session is separate.

## 1. Baseline and scope

The starting point was the code of [Bravyi et al.](https://arxiv.org/abs/2308.07915), the [distance result](https://openrsi.foundation/openrsi-physics/discoveries/D8/) and [Titov's perfect-syndrome calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/1329). The [pinned reference orbits](https://github.com/DTitovAI/physics-commons-research/tree/0dfe1ba8da973a5cb81ed67bb82bebdfa29e4b5b/problem-3-logical-loss) were used during exploration and comparison. The included C++ searches generated the catalogues here from the two polynomials. They do not read external orbit files.

The controlled benchmark excludes Physics Commons materials and work after 17 October 2026. Those sources were used openly for the community extension. The [checker verdict](check_output.txt) documents the submitted distance witness.

## 2. Distance, supports and paths

The path search first tested the component of zero syndrome at an energy cap of four. All labels were consistent. At cap five it found twelve independent X logical paths. The first provides the submitted weight-24 witness. The [barrier proof](energy/README.md) and [local argument](energy/LOCAL_LEMMA.md) describe the checks.

The support search uses connected growth, packing and stabilizer moves, building on [Lee](https://arxiv.org/abs/2611.21709). At cutoff 22 it found no logical. At 24 it recovered 28,590 X supports in 161 translation orbits. At 26 the search used weight and left-block reductions and restored all supports from the remaining seeds. The count was 547,740 pure supports per sector at weight 26. The initial literature search missed [Zhang and Cui's review](https://github.com/OpenRSI-Foundation/physics-commons/issues/1677), which had already reported this count and the erasure expansion through degree 27. The [enumeration](distance/PROOF.md) is a replication of these results.

Separate SAT experiments used [CaDiCaL 2.1.3](https://github.com/arminbiere/cadical/releases/tag/rel-2.1.3). The unsplit K = 10 proof verified locally by reverse unit propagation. The K = 12 run stopped at 450,000 conflicts. Three K = 14 attempts stopped at 200,000, 900,000 and 1,050,000 conflicts. The unfinished runs give no bound. The public submission uses the upper witness alone. The mathematical distance input is established in prior work and by the exhaustive search.

## 3. Noisy histories

An initial conjecture was that the excess at fixed leading data order begins quadratically in readout noise. A complete image test found one minimum orbit with a two-bit syndrome on a proper subset, ruling that out. Inspection of the two displacement classes in the full syndrome image then gave a shorter proof. The two residual searches visited 521,518 and 476,304 nodes. Their minima were both twelve, with one and two preimages respectively. Only the latter class contributed to the leading loss.

The first calculation sent the data error rate to zero before the readout rate. When both rates vanish together the comparison also includes eleven data errors and two bad reports against thirteen data errors. Removing 24 synchronous choices left 4,992,240 such observations per surviving edge. The [joint proof](noise/JOINT.md) derives the coefficient for arbitrary relative rates. Exact small repetition-code calculations checked the counting in fourteen cases.

## 4. Measurement design

The first design retained the original rows. Enumerating all light stabilizers through weight 14 and checking 990 nonempty schedule prefixes gave the [fixed-budget results](noise/AUXILIARY.md).

For adaptive selection the decisive observation was that the two histories differ at a single boundary. On invalid original reports the relevant edges have a common endpoint. On valid reports, the possible edges depend on a uniquely identified subset of a twelve-site half. An initial mean calculation omitted two report faults with no data error. Exhaustive enumeration of two-fault events found 720 such histories per sector. The [policy analysis](noise/ADAPTIVE.md) includes this correction.

For replacement bases, attempts to minimize incidences with triples often lost rank. Some full-rank candidates still admitted harmful low-weight differences. A second search used paths on original row indices. Each edge represents a product of two rows. Swaps and reversals of path segments produced the [weight-twelve basis](noise/basis12.txt) at seed 351 and the [weight-ten basis](noise/basis.txt) at seed 841. Both lists are explicit. A separate Python program checks rank, reconstructs the original rows and tests the restricted column spaces on every minimum support.

## 5. Final recovery

The singleton incidence constraints led to the [distance-24 schedules](terminal/README.md). For distance 23, a first attempt to remove a disjoint cover from the 720-pair construction failed. A triangle-free search did not produce the required 684 rows. A binary search with SciPy and HiGHS then imposed degrees seven or nine and shifts of five columns. The resulting [114 seed pairs](terminal/edges23.txt) give a witness checked by graph inequalities. The verifier regenerates the [distance-23 schedules](terminal/eleven.csv) and [distance-24 schedules](terminal/terminal_schedule.csv), covering 5,814 and 6,120 additional report definitions respectively.

## 6. Reproduction

The local run used Python 3.14 and LLVM-MinGW Clang on Windows with two enumeration threads. From the repository root, set CHECKER to the absolute path of the original tests/check.py from the [gated task](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/ctl-bb360-v2). The SHA-256 digest of the local checker was e8def52d0d7160d94c347e67583ef51a355812fe208d209593517537bb1bfd9a.

~~~sh
python3 -IB verify.py --full --threads 2 --checker "$CHECKER"
~~~

The [run output](replay.log) records the tests. Omitting the checker option runs the scientific verification independently. The [related work](RELATED_WORK.md) gives the source comparisons.
