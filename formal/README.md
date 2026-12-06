# What the Lean kernel checks

This is a Lean **4.8.0** Lake project. Its only library dependency is the standard distribution. With the pinned `lean-toolchain` available through `elan`, run `lake build` in this directory. A direct installation of Lean 4.8.0 also works when its `bin` directory comes first on `PATH`. The default target `CubeBounds` imports the accompanying proof modules. Every `.lean` source needed for the build is included.

## The global implication

`CubeBounds.cover_by_remaining_rows` works with an actual move action and defines reachability by existence of a bounded word. Its inputs are the following four propositions.

1. A legal start either has a bounded reduction or projects to a required row.
2. Every legal lift of each required row can reach the entry set within the entrance budget.
3. Every entry can reach the reduction set in at most 16 turns.
4. Every reduced position can be solved in at most 20 turns.

With an entrance budget of 16 the resulting bound is 52. The first two global premises are supplied by the external physical census and matching check. The last two are published distance results. The Lean project checks the implication and individual certificates. There is no `sorry` or custom axiom asserting 52. The `#print axioms` commands in the source display the dependencies of selected declarations.

## Modules used to interpret the certificates

| Module or declaration | Statement checked |
| --- | --- |
| `CoarseFrontier.final_row_cut` | For row 3,518,962, the sixteen supplied moves have valid indices and the advertised action on three centre masks, a wing cut and wing parity. `largest_orbit_cut` gives the fourteen-turn example at row 404,787. |
| `CubeBounds.predecessor_intersection`, `threshold_sum` | Pullback and intersection for a common starting matching, and the integer layer-count identity used across axes. |
| `MatchingCover.retain`, `all_hit_of_small_residual` | A missed matching retains its entire cut set at every support-elimination round. A remaining set with fewer than 1,024 indices cannot contain that set. |
| `EntranceExample`, `TerminalSeed` | Physical nine-turn and seven-turn entrance witnesses on 24 centre and 24 wing slots. |
| `CubeBounds.fourth_shell_reduction`, `shell_four_finish`, `extend_uniform` | Mixed reduction budgets at the fourth shell and propagation of a uniform solution along strictly descending labels. `prefix_axis_cap` composes the external 7-, 16- and 20-turn bounds. |
| `FarRowCover.selected_axis`, `FarRowCover.totals` | Each of 5,599 enumerated triples contains a chosen row, with total weight 268,528. `CubeBounds.three_far_fifty` composes the external certificates for 555 rows to give the conditional 50-turn branch. |
| `CubeBounds.lift_distinct_short_tails`, `finish_fifty_one_at_limit`, `finish_fifty_at_limit` | Labelled lifts with distinct reduced tails stay distinct, and the remaining budget combinations needed for shorter global estimates. |

`cover_three_box_iff` formalises the Cartesian-product argument for the three independent centre splits. Both the completeness of the physical row identifiers and their word witnesses are computed outside Lean. Use `partition_cover.py --census` and `partition_cover.py --replay-52` for the two finite premises of the 52-turn step. [Replication guide](../docs/REPRODUCING.md)

## Other modules in the build

The same project retains the following results from the stages leading to the final argument. They can be checked with the same build.

- `CubeGeometry` generates 96 sticker positions from integer coordinates and normals. `JunctionEntry` checks the stage-3 entrance invariants of 20 turns and last-turn sign changes. `JunctionDomain` checks the two-side labelling criterion, twelve left/right centre masks, and arithmetic of the raw domain.
- `JunctionGeometry` and `JunctionCertificates` check 22 concrete entrance identities on symbolic stickers and lift them to arbitrary colourings. `JointRoutes`, `JointRouteWords` and `JointRouteCertificates` check 117 equal-length routes in thirty batches. `JointRouteCertificates.every_lift` transfers their identities to every residual labelling. `export_joint_routes.py` regenerates the two catalogue modules.
- `ShellTransport` checks 87 template transports sticker by sticker. `ShellReturns` checks 139 six-turn returns and eight length-three reductions. `export_shell_returns.py` regenerates the literal lists. The assignment of routes to spatial orbits and the remaining search seeds are checked externally.
- `BoundaryFibres` proves statements about a common bitmap index, seeds with costs, propagation and conjugation. It checks a centre three-cycle, preservation of centre blocks by 18 outer turns and eight physical identities between wide turns. Large bitmap and orbit counts come from the external calculations.
- `CubeExceptions` checks separation of 24 explicit permutations under six half turns. `SignedH.separated` checks 264 concrete exceptions under four half turns. The export scripts in this directory regenerate their finite data from the corresponding catalogues.
- In `CubeBounds`, `split_at_shell`, `suffix_global`, `suffix_global_mixed`, `joint_entry_cover` and `signed_bridge` prove length and set-theoretic implications used in the earlier approaches. Bounds of 51 or 50 in these statements retain their indicated hypotheses.
