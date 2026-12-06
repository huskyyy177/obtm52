# Local verification of the bilingual edition

**6 December 2026.** We extracted the proof material into a fresh directory with no project build products. The CPU check reconstructed both centre inventories and replayed every archived prefix in the two final 52-turn families. The output listed 223,593 distinct rows with zero missed matchings. The individual row identifiers and cut counts agreed with the certificate. The checks below were performed by the project on its own machine. Independent third-party review is pending.

## Environment

Windows x86-64, 64-bit Python 3.14.6, NumPy 2.5.4, GCC 16.2.0 (MinGW-w64/UCRT), Lean 4.8.0 and XeLaTeX from TeX Live 2026. Lean's own `bin` directory was first on `PATH`. The final matching replay used 18 workers. No GPU was required for the operations in the next two sections.

## From checkpoint bytes to physical rows

1. `python tools/restore.py all` authenticated the 19 decompressed members of the four input archives, including the packed phase-1 table, initial flags, predecessor inputs and the upstream archives. `python partition_cover.py` checked the final report, row records, prefix archive and associated arithmetic.
2. `python tools/check_initial_census.py` regenerated the coarse distance file and the two physical ledgers from the phase-1 table and the saved early coverage flags. The two ledgers matched their published digests. The counts were 441,326 partition orbits, 21,163,224 physical partitions, 946,604 chosen-axis row occurrences and 2,654,588,492 layouts. The layout counts by coarse radius were 680,742,604 at ten and 1,973,845,888 at eleven.
3. `python partition_cover.py --census` reconstructed 135,570 remaining orbits and 338,499,864 layouts. The 223,691 chosen-axis occurrences gave 223,593 distinct rows. The Python census and C++ physical enumeration agreed on the masks, parity and identifier of each required row. The physical-row digest, using the historical numeric-text encoding, was `d68e4c2350def367cda2c03320b7ad6a0026fd7e964745f060251e5386d4ad3b`.

## From physical prefixes to matching coverage

`python partition_cover.py --sample` checked two complete rows. Row 2,601,014 (`short16`) had 472,100 cuts. Row 3,518,962 (`long16`) had 1,290,161. Each had zero missed matchings. We then ran the full computation and obtained the following final output with exit status zero.

```sh
python partition_cover.py --replay-52 --workers 18
```

```text
replayed long16 203593
replayed short16 20000
OBTM 52 required rows 223593 far rows at 15 17470
```

| Family | Suffix cap | Distinct rows | Archived physical prefixes | Rows with a missed matching |
| --- | ---: | ---: | ---: | ---: |
| `short16` | 7 | 20,000 | 3,290,759 | 0 |
| `long16` | 8 | 203,593 | 209,023,339 | 0 |
| Combined | | 223,593 | 212,314,098 | 0 |

The verifier reconstructed the seven- and eight-turn suffix tables from the physical move action, checked their digests, applied the supplied prefixes and repeated the signed matching recursion in reversed wing-slot order. We also compared each emitted `(row identifier, cut count, verdict)` to the archived row and checked that the two sets of identifiers were disjoint. This comparison required equality on every row. The largest prefix archive has SHA-256 `e6dfc9aced31828dedec9d28498e4a6f27e3c80c9967bb8741b4712be69728e7`.

## Other checks and scope

| Command or check | Result in this edition |
| --- | --- |
| `lake build` inside `formal/` | All 19 proof modules compiled with the pinned toolchain. `CubeBounds.cover_by_remaining_rows` has explicit hypotheses for coverage and downstream distances. |
| `python -m unittest discover -s tests -v` and the `check_signed_tree` oracle | All 54 tests passed. Forty small signed cases agreed with literal enumeration. |
| `entrance_shells.py`, `terminal_layers.py`, `stage_rescue.py`, `coarse_rescue.py`, `coarse_frontier.py` and `residual_paths.py` in their default modes | The six portable checks passed. The fourth-shell mixed check covered 9,994 triples and validated 31,842 distinct stage words. The third-shell mixed check included 1,136 residual obligations and 4,544 stage words. |
| `python shorter_wave.py` and `python joint_far.py` | Recomputed the reported proportions at shorter budgets and the incidence census of the 268,528 all-three-far layouts. The 5,599 triples are met by 555 certified rows. |
| Two XeLaTeX passes per language | Both manuscripts compiled with resolved cross-references. Each has six A4 pages. |

The early positive flags and predecessor bounds were inputs to the fresh final census. This edition used their published checkpoints and audited the portable early reports. Full generation of the GPU flags, the complete predecessor graph and Byun's stage-3 breadth-first search belong to separate computations. The stage-3 distance bound of sixteen and the three-cube diameter of twenty are cited inputs. Before packaging, the certificate, ledger and input bytes used in these checks were compared with their release copies. The current all-row replay covers the two families needed for the global 52-turn result. The supplementary lower-budget word replays have their own commands and historical records. The exact diameter and a universal 51-turn bound remain open in this work. [Regeneration commands](REPRODUCING.md) · [Upstream inputs](../data/PROVENANCE.md) · [Lean coverage](../formal/README.md)

`SHA256SUMS` identifies the files of this bilingual edition. The earlier `results/replay_audit.json` identifies the 30-page Chinese working paper by its original digest and records the matching-order choices in that audit. [Earlier report](../results/replay_audit.json) · [Archived working paper](../paper/history/working-paper-zh.pdf)
