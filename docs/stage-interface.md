# Short words at the stage-3 interface

For a target of 52 whole-cube turns, reaching reduction in 32 suffices. For 51 it suffices to reduce in 31. Byun's general entrance cost is 17. The experiments below examine families of entries and predecessors where some of that cost can be saved. A stage-3 coordinate records relative wing permutation and centres. Each coordinate has many three-cube residual labellings. The all-start proof is developed in the [English paper](../paper/en/obtm52-en.pdf).

## When one outside turn is possible

Fix the right/left orientation. The stage uses twenty moves. All twelve half turns preserve the three centre-axis blocks, allowable right/left centre masks, wing halves and wing permutation parity. The six wide quarter turns change wing parity. The remaining turns outside the stage are `R`, `R′`, `L` and `L′`. Each exchanges four-slot sets between the two sides. Label the second side by position and the first by the relative permutation `P`. If `A` is the exchanged subset, the number of copies of `P(i)` on the new first side is `[i ∉ A] + [P(i) ∈ A]`. Every label occurs once precisely when `P(A)=A`. The change in the number of type-B pieces on a side is even because four pairs exchange sides. The right and left faces meet the centre condition exactly when the result has one of the twelve permitted masks.

`JunctionDomain.seamCriterion` proves the multiplicity test for a Boolean subset. `centreCheck` checks the four moves and twelve masks. The right and left four-slot subsets are disjoint. The numbers of even permutations fixing one specified subset and both subsets are `4! 8!/2` and `(4!)³/2`. Each ordinary axis has 35 centre choices, and there are two right/left masks and two parity choices. Inclusion–exclusion gives 4,707,763,200 coordinates admitting a turn out of 7,041,323,520,000. Admissibility alone does not establish a saving.

## Obtaining witnesses from a published layer

`scratch/dvprefix.bin` in the companion paper's W2 archive contains the first 3,000,000 bytes of a delta-encoded layer listing. Cells are `29400*k+c`. `junction_prefix.py` reconstructs the 16 signed symmetries preserving the right/left axis. The minimum rank of the even wing orbit identifies its representative and `k` is decoded in rank order. Available upstream `(cell,edge,centre)` examples are checked individually. The fragment comprises 1,559,689 increasing cells on 291,545 edge representatives. Its last cell is 38,083,742,676. [Whole-layer input](../data/global_source.json) · [Source archive](../data/PROVENANCE.md)

In each canonical orientation, 1,049 cells pass the union of the two face tests, including 27 passing both. There are 711 right and 365 left choices, or 2,152 signed moves. Exhausting at most 13 and 14 subsequent stage moves gives the following results.

| Total budget | Successful signed moves | Distinct raw coordinates |
| ---: | ---: | ---: |
| 14 | 28 | 18 |
| 15 | 625 | 375 |

Rows in `certificates/junction_quarters.json` give the list index, cell, edge coordinate, centre coordinate and word. The verifier executes the initial quarter turn followed by the stage moves and checks the target `(0,0)`. For the 18 shortest new words there are also equalities on symbolic stickers. Given an original length-sixteen reduction `a`, each equality has the form `z a⁻¹ [rewind] solution rotation = z outer_effect` for every legal reduced `z`. Assign common symbols to paired wings on each face and to the four centres of a face. Give all other virtual three-cube stickers distinct symbols. The symbolic identity then holds for any colouring. The explicit outer effect establishes legality and the three-cube diameter supplies the twenty-turn bound. Three predecessor solutions come from the indicated W1 JSONL records. [Geometric identities](../certificates/junction.json)

## Completeness of the two-ended searches

`src/junction_search.cpp` builds the full stage ball through radius eight, with 36,518,853 positions. The key contains the wing permutation and a fifteen-bit centre identifier. Ten of the twelve wing images determine the others by bijectivity and even parity, so the hash table compares all 55 bits of its key. Forward search merges repeated turns of a family and orders commuting turns on one axis. A shortest word always has such a representative. For each position whose exact depth sixteen was checked locally, 242,978,384 canonical length-seven prefixes were tested against the reverse ball. Hits before depth seven are accepted separately. All 32 queries were empty and positive sixteen-turn words supplied equality. Other layer assignments use the upstream enumeration.

The costed reverse search starts at alternative entries reached by short physical words, labelled with their true costs. On twenty selected sign-change obstructions and their forty sign choices, the 15-turn search yields one witness at `(1975069,11160)`, verified on 96 stickers. `junction_weighted.py` repeats this search.

## Two arbitrary opening moves and rotation

`junction_obstruction.py` takes a legal 96-sticker position and checks every length-zero, length-one and length-two word on 36 generators. A final stage move can be absorbed into the stage suffix. Conjugating the stage move set by all 24 proper rotations gives three distinct sets, each with eight conjugating rotations. Solutions transform together with their target frames, so three representatives suffice. Exhaustive within-budget searches fail at seventeen entry queries and eight predecessor queries, with one shared query. These are obstructions to the specified form of 15- or 16-turn reduction. A different entrance prefix or an outside turn later in the word remains possible.

The default `python junction.py` uses Python's standard library. Its `--exact` mode, `junction_obstruction.py` and `junction_weighted.py` use C++20, OpenMP and x86-64 BMI2, SSSE3 and SSE4.1. `junction_prefix.py --scan` additionally uses NumPy and the companion verification archive. Lean 4.8.0 checks the 22 geometric identities, the interface tests and the corresponding implications. The search programs verify the large enumerations. [Lean coverage](../formal/README.md)
