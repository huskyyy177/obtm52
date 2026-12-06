# Boundary and short-tail experiments

These experiments preceded the all-start row certificate. The working note of 5 December 2026 recorded an open 52-turn problem. The 6 December manuscript proves the bound by a different route. The results below describe what the boundary method covers and identify the conditions that could give a smaller bound. Four-cube lengths are in OBTM and three-cube lengths in HTM. Half turns cost one and proper whole-cube rotations are free. A three-layer turn is equivalent to a turn of the opposite outer layer. [Current paper](../paper/en/obtm52-en.pdf)

## Stage-3 input and the last turn

Byun v1.1 supplies entrance within 17 turns, reduction within 16 further stage moves, and legality of the collapsed position in its own centre frame. The assignment of opposite colour pairs to face axes is arbitrary. The centre parity correction can be nonzero. The imported rerun logs authenticate 17 layer counts of the stage-3 breadth-first search. Each cell combines a canonical edge representative with a centre coordinate. A stabilizer can split a joint orbit into several cells. [Source, erratum and data](../data/PROVENANCE.md)

| Stage distance | Published cells | Raw projections | With a full 17-turn prefix and 20-turn finish |
| ---: | ---: | ---: | --- |
| At most 14 | Remaining cells | Remaining coordinates | At most 51 |
| 15 | 94,978,862,660 | 1,518,183,963,004 | At most 52, one further turn to save for 51 |
| 16 | 119,610,148 | 1,909,413,996 | One turn to save for 52 and two for 51 |

Fix a word `w` from a raw projection to the stage-3 origin. For every legal reduced `z`, moving backwards along `w` reaches a lift of that same projection. In particular there is a lift for which `w` leaves *superflip*, at outer distance twenty. A general nineteen-turn outer finish would require a choice of route or additional wide moves. This was checked on the 20 depth-sixteen and three depth-fifteen upstream examples by building superflip on 96 stickers in two ways and lifting both solved and superflip through each example word.

Write `W=Uw2` and let `Q` be the maximum OBTM solution distance of `zW` over all 43,252,003,274,489,856,000 legal reduced `z` in a normalized centre frame. Words act on the right, from left to right. The last move on a shortest positive stage path to reduction cannot be an outer face turn, since undoing it would leave the position reduced. The six remaining stage moves are wide half turns, each conjugate to `W` under a proper rotation. The position before this last turn is therefore a rotated `zW`. For stage distance zero the direct total is at most `17+20`. In general `G₄ ≤ max(17+20, 17+15+Q)`. Upper bounds of 20, 19 or 18 on `Q` would give 52, 51 or 50 globally by this method. Directly undoing `W` gives `Q≤21`.

## Short physical returns

Give each of the 54 virtual three-cube stickers its own symbol and expand them to the 96 four-cube slots. Pair wing stickers on the same reduced edge face and identify the four centre symbols on a face. A symbolic identity `W v = t`, up to a final proper rotation, implies `zWv=zt` for every reduced colouring. `src/interface_returns.cpp` enumerates words of length at most five after `W` in all 36 generators. Sorting commuting layers on one axis and merging adjacent identical families preserves a shortest representative. The last two steps use a necessary centre condition from all 24 solved frames. For a centre return, test wing pairing and retain a shortest word for each normalized effect. An intervening whole-cube rotation can be pushed to the end by conjugation. Python independently replays each word. An outer word for each effect establishes its legality.

A two-ended search from the three-cube identity through depth four in either direction gives the following exact HTM distances for the return effects.

| Return cost | HTM 0 | 1 | 2 | 3 | 4 | 5 | 6 | 8 |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 2 | 0 | 18 | 0 | 0 | 0 | 0 | 0 | 0 |
| 3 | 0 | 0 | 243 | 0 | 0 | 0 | 0 | 0 |
| 4 | 0 | 0 | 0 | 3,240 | 0 | 24 | 0 | 0 |
| 5 | 0 | 0 | 0 | 0 | 43,239 | 240 | 322 | 1 |

Of 47,328 effects, 587 improve on undoing `W` and then applying `t`. From `z Uw2`, the word `R2 L2 F2 B2 Uw2` has the effect of `R2 F2 R2 F2 B2 R2 F2 L2` from `z`, up to rotation. The latter has outer distance eight. The replacement costs five turns where the original continuation cost nine.

## Covering right-translated balls

If effect `tᵢ` costs `cᵢ` from the boundary, proving `Q≤B` requires the entire reduced group to be covered by the right translates `B₃(B−cᵢ) tᵢ⁻¹` for this set of routes. The following computations give partial covers.

1. **Optimal prefixes.** For outer distance `d`, take the first `k=min(5,d)` moves of a shortest word, with effect `p`. Realizing `p` in at most `B−d+k` boundary turns suffices. A direct finish covers `d≤B−1`. There are 574,908 distinct effects at depth five. For `(B,d)=(20,20),(19,19),(19,20)`, the short-return tables cover 264, 264 and 24 such effects, respectively. A missing prefix may admit another optimal spelling or fail to extend to an optimal word of the required length.
2. **Half-turn cosets.** Let `K` be generated by the six outer half turns. A BFS on 54 symbols gives `|K|=663,552` and internal half-turn diameter 15. If `z∈K b⁻¹tᵢ⁻¹`, then `ztᵢb∈K`. The entire right coset qualifies when `cᵢ+|b|+15≤B`. Canonicalization by a stabilizer chain yields 12,172 cosets at `B=20` (12,052 without the shortcuts), covering 8,076,754,944 states. At `B=19`, 970 cosets cover 643,645,440 states. The full denominator is 65,182,537,728,000 cosets.
3. **Multiple routes in one coset.** Write `z=h a` in `K a`. When `γ=a tᵢ b∈K`, the cost is bounded by `cᵢ+|b|+d_K(h⁻¹,γ)`. Each source is checked by its symbolic action and the costed BFS verifies the Bellman equalities. Among seven distinct cosets, each exhaustively enumerated, five qualify at 20 and four at 19. The worst certified cost on `K U` drops from 17 to 16. These seven may overlap the preceding counts. The later ambient HTM calculation gives distance at most 13 for all of `K` and checks all 24 hardest elements for half-turn adjacency. On a shortest path of positive length `k` to `K`, reversing the sign of its final quarter turn can leave a finish of at most twelve. This covers all boundary states with `k≤7` for 52, and `k≤6` for 51. [Formal results](../formal/README.md)
4. **Listed distance-20 examples.** Testing both directions of the given 1,130,279 outer words produces 2,260,558 cases with multiplicity. Using all shortest spellings of the known shortcuts, 371 continuations cost at most 19 and another 2,499 at most 20. The direct bound is 21 for the remaining 2,257,688. The list and the selected optimal word per state define the sample. Both successful cost classes have a 96-sticker witness. [Experiment](../results/hard_probe.json)

## Kociemba subgroup blocks

A fixed-frame right coset `H a` of the Kociemba subgroup has 19,508,428,800 residuals, among 2,217,093,120 cosets. Fixed-point counts for the 16 vertical-axis symmetries give 138,639,780 representatives. There are 1, 71 and 87 certified whole cosets at budgets 18, 19 and 20 respectively, inclusive of smaller budgets. All 55 cosets within two turns of `H` qualify at 19.

For a return of cost `c` and effect `t`, choose a word `b` with `atb=γ∈H`. The corresponding start is `z=γ⁻¹a`. Its source in the bitmap has cost at most `c+|b|`, and each subgroup generator adds one. The Cube20 table uses inverse `cubepos::move` coordinates. Inverting the input orientation reproduces all 22 independently generated sticker colourings in a test ball. The opposite convention reproduces twelve. For `H superflip` the bitmap covers 19,508,391,085 residuals. The 37,715 holes form 3,177 symmetry classes. Explicit verified words fill 5,500, leaving 32,215. [Block certificate](../certificates/boundary_fibres.json) · [Remaining holes](../certificates/superflip_open.sing.gz)

## The three-turn stage shell

Let `Cₖ` be the maximum solution length among all physical starts of exact stage-3 reduction distance `k`. Cutting a shortest stage word `k` turns before its end gives `G₄ ≤ 17+max(k−1+20,16−k+Cₖ)` for `1≤k≤16`. At `k=3`, costs 22, 21 and 20 suffice for global bounds 52, 51 and 50 respectively. The raw third shell has 356 coordinates. Stage-preserving proper rotations give 75 representatives. Spatial conjugation and outer actions on the residual reduce the search to 24 templates, checked on 96 stickers. Among all 47,989 words of length at most three, 341 coordinates admit only one three-cube endpoint and fifteen admit two. A lift leaving superflip rules out a uniform nineteen-turn outer suffix after returning to a unique endpoint. [Template transports](../certificates/joint_shell_transport.json) · [Short-word census](../results/joint_suffixes.json)

A survey of the twenty depth-sixteen and three depth-fifteen published entries found 2,483 distinct effects after deduplication within each entry. Lean checks 117 effects for entry `(28018059,11497)` on arbitrary residual labellings. For the third-shell templates there are 1,262 nontrivial certified returns through five turns. For `Uw2 F2 R2` and `Uw2 R2 L2`, the entire `H superflip` block qualifies at 22. Adding pulled-back subgroup cosets gives 1,971 complete blocks at the worst-case 52 budget and 356 at the 51 budget. The denominator is `356 × 2,217,093,120` equal blocks. Each template ranges over the complete three-cube residual group. To obtain a global bound through this approach, the intersection of unsolved residuals across routes must be empty on the whole domain. [Route survey](../results/joint_route_survey.json) · [Shell coverage](../results/joint_shell_coverage.json) · [Lean identities](../formal/JointRouteCertificates.lean)
