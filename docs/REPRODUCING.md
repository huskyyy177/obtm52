# Reproducing the 52-turn upper bound

Run commands from the distribution root unless another directory is indicated. This release contains both the software and the inputs to replay the final physical words and reconstruct the final row census offline. The checkpoints have explicit producers. A reader can choose which earlier computations to regenerate.

## Environment

- The manifest utility and default `partition_cover.py` check use Python's standard library. Use a 64-bit Python 3.11 or newer. `hashlib.file_digest` is required. For the centre census install NumPy with `python -m pip install numpy`.
- Physical replay and the regression suite require a C++20 compiler named `g++` on `PATH`, or a suitable executable selected by `CXX`. The x86-64 GCC kernels use BMI2 and POPCNT. The published binary inputs use little-endian integers. Run the Python programs with ordinary assertion checking enabled.
- The release check used Windows x86-64, Python 3.14.6, NumPy 2.5.4, GCC 16.2.0, and Lean 4.8.0. The GPU search for the original full-table flags is a separate route requiring CuPy and a matching CUDA installation. The replay and census commands below use the CPU.
- The three census assets expand to about 7.44 GiB. The replay writes roughly 3.90 GiB of unpacked prefix groups, two short-suffix text tables of about 635 MiB combined and per-row outputs. These figures exclude the ZIP and the extracted distribution. More memory is needed for the census than for checking hashes. The deep graph and GPU commands use additional multi-gigabyte tables.

## 1. Authenticate the distribution and read the result

```sh
python tools/verify.py
python partition_cover.py
```

The first command hashes each manifest entry. The file `tools/checkpoint-members.json` also identifies each decompressed input. The second checks the archive digest and compares the JSON and compressed row records, row shapes, counts, and exact-arithmetic summaries. It prints `OBTM 52 required rows 223593 far rows at 15 17470`. Under this command the earlier coverage flags and physical paths are recorded inputs.

## 2. Reconstruct the two residual inventories

```sh
python tools/restore.py census
python tools/check_initial_census.py
python partition_cover.py --census
```

`restore.py` verifies every decompressed member against its saved length and SHA-256. An interrupted restore may be repeated. It places the numeric inputs under `build/`. The following dependencies are included.

| Asset | Restored files used |
| --- | --- |
| `phase1-distance.zip` | `build/phase1-all-distances.nibble`, including the original 208-byte header |
| `census-flags.zip` | `build/coarse/wave-rescue/combined.u8`, the coverage flags for the two wing parities and four budgets |
| `census-rows.zip` | `wave-rescue/parts.txt`, `rows.txt`, the coarse distance table, designated-root nodes/indices/sizes and the all-axis physical centres, indices, layer offsets and propagated sizes under `build/coarse/` |

`check_initial_census.py` recomputes the coarse distances and the entire pre-predecessor ledger from the phase-1 distances and coverage flags. It verifies both files against the original digests and all six totals. Expected counts include **441,326** support-partition orbits, **21,163,224** physical partitions, **946,604** chosen-axis occurrences and **2,654,588,492** layouts. Its new files go to `build/coarse/reconstructed-ledger/`.

`--census` starts from all those partition orbits. Python computes the still-open split sets for all three axes, chooses a minimum axis and builds the list. C++ independently enumerates the physical splits on each support and compares the identifier, masks and parity with the proposed list. The driver checks the final physical-list digest and the identities of the archived word rows. Inspect `build/coarse/cover52/physical-summary.txt` for the following totals.

```text
10 78007 105218 78077664
11 57563 118473 260422200
0 223593
```

The first two lines give the coarse radius, number of partition orbits, selected row occurrences and orbit-weighted layouts. The last line gives the distinct required rows. The sum of the layout counts is 338,499,864. These operations use the saved positive flags and predecessor bounds. Section 5 describes their provenance and reconstruction.

## 3. Check the physical words and all perfect matchings

```sh
python partition_cover.py --sample --workers 4
python partition_cover.py --replay-52 --workers 12
```

Both commands use a C++20 compiler and the distributed physical prefixes. They reconstruct the 36 centre and wing actions, the 18 joint targets, the 406 shell-three representatives with 14,568 physical endpoints, the transport permutations, and the short-suffix tables at depths seven and eight. The latter tables are compared with published digests. Numeric ASCII tables are serialised with CRLF for comparison with the original byte fingerprints. Binary artifacts are always hashed verbatim. Neither command requires the phase-1 distance table.

`--sample` takes one **complete archived row** from each of the two final families, runs the physical-word verifier and performs the matching test. The sample rows are 2,601,014 in `short16` (472,100 cuts) and 3,518,962 in `long16` (1,290,161 cuts), with zero missed matchings. `--replay-52` repeats the check for every final row. The result for each row must equal the archived pair (cut count, zero). The complete job reports `long16 203593` and `short16 20000` in its replay messages. Output is under `build/coarse/cover52/portable-replay/`. Valid worker counts are 1 through 32.

`python partition_cover.py --replay --workers 12` additionally checks the three families `far15`, `trial15` and `trial14` used in lower-budget work. In the final two families `short16` contributes 3,290,759 prefixes and `long16` contributes 209,023,339. The program only removes a cut when an actual prefix followed by a budget-compatible physical suffix reaches a joint target. The signed matching recursion has an independent small-size oracle. To compile and run that oracle and the regression suite:

```sh
python -c "from run import binary; import subprocess; subprocess.run([binary('check_signed_tree')], check=True)"
python -m unittest discover -s tests -v
```

The oracle compares forty small signed cases with literal enumeration. The regression suite includes intentionally corrupted words, negative coverage cases, coordinate conventions and consistency with generated Lean data.

## 4. Compile the formal development and either paper

```sh
cd formal
lake build
cd ..
```

Use the version in `formal/lean-toolchain`. The default target imports the 19 proof modules. No mathlib checkout is needed. To inspect the hypotheses and concrete witnesses, open `formal/CubeBounds.lean` and `formal/CoarseFrontier.lean`. [Formal coverage](../formal/README.md)

A XeLaTeX installation with the TeX Gyre Pagella/Heros, Latin Modern, CTeX and Fandol packages builds the manuscripts. Each language directory is a complete TeX project. Run both passes inside the chosen directory. The second resolves the numbered references. The build writes `main.pdf` alongside the sources. The published PDFs have language-specific filenames.

```sh
cd paper/en
xelatex -halt-on-error -interaction=nonstopmode main.tex
xelatex -halt-on-error -interaction=nonstopmode main.tex
cd ../zh
xelatex -halt-on-error -interaction=nonstopmode main.tex
xelatex -halt-on-error -interaction=nonstopmode main.tex
```

## 5. Where the early coverage comes from

Four early inputs deserve separate scrutiny. A positive centre flag denotes a bounded solution for **every** lift of that centre row. To interpret a mixed-stage flag, add the cost of the stage word actually checked. A numerical cost of 24, for example, can come from 9 entrance moves and 15 stage moves. It need not supply an eight-turn entrance.

| Object consumed by the final computation | How it was obtained |
| --- | --- |
| Phase-1 distances | Kuznetsov's full quotient index, packed distance table and independent exhaustive checker. `data/phase1_distance_check.json` contains the per-table verification summary. |
| Initial small-shell and far-row guarantees | `entrance_shells.py` checks the six-turn inventories and physical returns. `terminal_layers.py` handles the complete distance-twelve catalogue, the listed eleven-turn detours and alternate axes. `stage_rescue.py` replays the physical stage words for all 9,994 mixed triples. |
| Initial all-axis flags and partitions | `seed_cover.py`, `hard_partition.py`, `coarse_wave.py` and `coarse_frontier.py` generate the weighted labels, explicit row flags and the coarse orbit census. `coarse_rescue.py` checks the mixed third-shell seeds. `src/remaining_rows.cpp` emits physical partitions and chosen-axis rows. |
| Designated and all-axis predecessor bounds | `src/residual_dag.cpp`, `src/intersect_dag.cpp`, `src/residual_sizes.cpp` and `residual_paths.py` transport exception sets and upper bounds over descending physical edges. Unfinished searches retain an unknown marker. A zero bound is used to eliminate a row. |

The following commands check the portable early reports, selected physical identities and explicit mixed-stage words. They can be run individually. The `--words` replay regenerates the shell-three tables from physical geometry before checking the archived direct-path families.

```sh
python entrance_shells.py
python terminal_layers.py
python stage_rescue.py
python coarse_rescue.py
python coarse_frontier.py
python residual_paths.py
python residual_paths.py --words --workers 12
```

For full source regeneration of the early tables, use a fresh extracted tree on a CUDA-equipped machine, with NumPy, CuPy built for its CUDA runtime, and the C++ toolchain. Start with the original upstream inputs. Running `research/fetch_phase1.py` can accept an already authenticated offline table or assemble the two public release parts. To use the bundled copy in a separate fresh tree, first run `python tools/restore.py census`; the regenerated products below supersede those checkpoints. The following producer order identifies the prerequisites of the earlier computations. This GPU chain can run considerably longer than the final CPU check.

```sh
python tools/restore.py upstream
python research/fetch_phase1.py
python prefix_joint.py --rebuild
python entrance_shells.py --rebuild --workers 12
python terminal_layers.py --rebuild --workers 12
python stage_rescue.py
python seed_cover.py --rebuild --workers 12
python hard_partition.py --rebuild --workers 12
python coarse_frontier.py --rebuild --workers 12
python residual_paths.py --diagram --trees --workers 12
python residual_paths.py --words --workers 12
python residual_paths.py --all-axes --workers 12
python partition_cover.py --census
python partition_cover.py --replay-52 --workers 12
```

In the historical flags, a bit described as an entry cost of eight can also denote a certified reduction cost of 24, paid as nine entrance turns plus 15 stage turns. The uses of those flags in the global proof propagate that reduction budget. The stage rescue check reads the supplied positive stage words. After the terminal-layer producer, `python stage_rescue.py --rebuild --workers 12` can additionally search for stage words with an edge pattern table. The graph step `--trees` rebuilds bounded small complements for levels three and four and the shell-three incidence moments. Fifth-level direct words are checked by `--words`. The all-axis propagation reconstructs the residual-size inputs and verifies their published digests. `--search` in `partition_cover.py` runs the prefix producer using the source distance table and the regenerated census. It is unnecessary for replay of the supplied words. The [local verification record](LOCAL-CHECK.md) lists the checks repeated for this edition. [Upstream data, changes and licences](../data/PROVENANCE.md)

## 6. Archived formats and shorter budgets

`certificates/partition_cover_rows.gz` decompresses to JSON. Each family is an ordered list of `[row_id, A, B, C, wing_parity, cut_count]`. IDs are interpreted within the family and matched against the physical census. The top-level `report` is compared to `results/partition_cover.json`. The gzip prefix archive starts with the eight bytes `4OBTMW2\n`. Each group has a one-byte family index and an eight-byte little-endian payload length, followed by its raw bytes. Indices use the order in `partition_cover.FAMILIES`, which includes unused retry slots. Each raw group starts with `4OBROW1\n`. A row starts with a four-byte little-endian identifier. Each prefix starts with its one-byte length followed by one byte per physical move. Byte 255 ends the row. Per-group byte lengths, counts and SHA-256 digests appear in the final report.

`results/shorter_wave.json` is the final ledger for bounds on the *proportion* of complete visible positions solvable in 51, 50 and 49 turns. The lower bounds are respectively 94.265728%, 54.965833% and 22.422151%, truncated down to six decimal places. `python shorter_wave.py` checks its arithmetic. A common bounded reduction word maps all consistent three-cube relabellings bijectively onto the possible outer residuals. Summing certified HTM ball sizes against the cumulative reduction bounds gives the reported fractions. The 268,528 layouts whose three axes are all at distance twelve have a separate 50-turn certificate. `python joint_far.py` reconstructs their incidence census. `python joint_far.py --replay --workers 12` rechecks the words on the selected rows. The global 52-turn result uses the two final families in Section 3.
