# Data provenance and third-party notices

## Enhanced phase-1 distance table

Vladislav Kuznetsov (AnanasClassic) published the enhanced phase-1 quotient, the packed distance table and an independent exhaustive checker. This package uses the `all` target set. The table has 6,902,491,710 entries packed into 3,451,245,855 payload bytes after a 208-byte header. It contains 17,470 distance-twelve spatial classes of total orbit weight 835,104. [Pinned source tree](https://github.com/AnanasClassic/4x4x4-obtm-54-research/tree/41a96fab5124ff66ad1d1c800e11fcd2d322b424/research/phase1) · [Original public release](https://github.com/AnanasClassic/4x4x4-obtm-54-research/releases/tag/proof-artifacts-v1) · [MIT notice](LICENSE.r54.txt)

| Original input | SHA-256 of the original bytes |
| --- | --- |
| `all_l12.tsv` | `d59612ccb41291c77ff95c4eb5553387d55348697c1bb3eebaf489ac8a28ed54` |
| `all_distances.nibble` | `c7dc31621c3b6b398bd223dd5cd768d11d510eafcab10375900309dbe4b771c2` |
| `independent_phase1_distance_check_v1.json` | `ed039fe740836c8d778d06f5d5a78d2db2e8a854501c03d6803320d7f6f0f5cb` |
| `independent_phase1_distance_checker_v1.cu` | `6e23e149778ef9b5556f376f11ef4dabbd3ab4d769297f36f00f3b9ea2015407` |

The JSON is included as `data/phase1_distance_check.json`. The offline assets restore the original table as `build/phase1-all-distances.nibble` and checker as `build/phase1-independent.cu`. Repackaging and local filenames are the changes. `python research/fetch_phase1.py` is an alternative way to reconstruct the table from the two upstream release parts. The logical index digest in `research/seed_wave.py` identifies the upstream index rebuilt from its source. Accepting the distance labels uses the upstream exhaustive verification of the value range, zero set, Lipschitz edges and descending neighbours.

TPR centre and wing numbering, literal move cycles and stage-coordinate conventions derive from Chen Shuang's solver, pinned at `e432528210ddcc4fb75586a14163b172795caa9f`. The project separately generates moves from integer coordinates for comparison. [TPR source](https://github.com/cs0x7f/TPR-4x4x4-Solver/tree/e432528210ddcc4fb75586a14163b172795caa9f) · [MIT notice](LICENSE.tpr.txt)

## Byun's stage bounds and archives

JiwonByun, *The 4×4×4 Cube Can Be Solved in 53 Outer Block Turns*, v1.1, 15 November 2026. `assets/upstream-inputs.zip` contains the unchanged preprint PDF and four original verification ZIPs. The paper corrects the assignment of opposite colour pairs to face axes and the parity term in the reduced centre frame in its closing note. These conventions are used here. [Version DOI and data](https://doi.org/10.5281/zenodo.24245952) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)

| File or verification suffix | SHA-256 |
| --- | --- |
| `P1_53_OBTM_v1.1.pdf` | `a5ebb8adab7e00823822e41fb44903530f8bdcf29afe05d272f58eb2b0baf0c7` |
| `1_main.zip` | `ac1e6db92c7c119808ca92e02ddedade1ea53a111e0246591ce4be776fa9e241` |
| `2_bsets.zip` | `9d77d5da32d6387e14f0abb5c3e8d0cb91fbf5436c2f74ed5d0e903f27491809` |
| `3_bv_out_a.zip` | `875a1a65f3f366d2549949f384e206eed1826d68ad0df584905cb00394951dd9` |
| `4_bv_out_b.zip` | `037fc6653183b33a8ae388573e67a6596a50fb4d97b670f145cd95b332862cf5` |

`data/global_source.json` is an adaptation of selected counts and witnesses. Timings were omitted and move numbers converted to face notation. `research/import_global.py` verifies the main archive and three member digests. `research/entrance_inventory.py` checks the four published digests and the 483 six-turn matching shards against the author's manifest, then compares their even-parity exceptions with the second archive. Byun's complete six-turn enumeration is an input to the early shell computations. His 16-turn stage-3 theorem is an external input to the global bound. `terminal_layers.json.gz` includes the 24,290 decoded dense identifiers from `fail_list.txt`. The support tests, alternate-axis checks and 31,842 mixed-case stage words were computed by this project. To extract the historical interface data after `python tools/restore.py upstream`, use the following command.

```sh
python -m research.import_global build/P1_53_OBTM_verification_1_main.zip build/global_source.json
```

## Three-cube diameter

The final 20 turns use T. Rokicki, H. Kociemba, M. Davidson and J. Dethridge, *The Diameter of the Rubik's Cube Group Is Twenty*, SIAM Journal on Discrete Mathematics 27 (2013), 1082–1105. The independent shorter-budget calculations also use the initial HTM shell sizes. [Published article](https://doi.org/10.1137/120867366) · [Authors' project](https://www.cube20.org/)

## Sources for the supplementary experiments

Byun's companion preprint *The 4×4×4 Cube Can Be Solved in 51 Block Turns*, v1.2, contains OBTM experiment data used in the earlier stage-interface studies. `P3_51_BT_r52_campaign.zip` has SHA-256 `0c25f4e4cdbabc815c4902298609a9c2c7fce71e14574f00c4785f632577323a`. The first ten raw coordinates in each W1 `bad_<type>.npz` form `junction_cases.json`. Three positive predecessors in W1, with source row numbers, form `junction_predecessors.json`. In W2 the first 3,000,000 bytes of the depth-sixteen layer locate test cases. This project reconstructed their sticker identities and distance checks. The 625 outer words and 22 identities are recorded in `certificates/junction_quarters.json` and `certificates/junction.json`. For that experiment, download the named ZIP from the record to `build/` and run `python junction_prefix.py build/P3_51_BT_r52_campaign.zip --scan`. [Companion preprint and data](https://doi.org/10.5281/zenodo.24245953)

The optional hard-case scan uses the authors' known distance-20 list `htm4.zip`, SHA-256 `ca043375c9dee63e14bad5a35fd08be8d9402ddd00878c4731757fc634753238`. To repeat it, download that file to `build/` and run `python hard_probe.py build/htm4.zip`. This list is used only for the experiment. The global proof uses the diameter theorem. Kunkle and Cooperman previously computed the ambient HTM distribution of the 663,552-element square subgroup, including its 24 distance-13 elements. The local half-turn certificates rederive positive words and run a separate negative search. [Known hard positions](https://www.cube20.org/distance20s/) · [Kunkle and Cooperman, ISSAC 2007, Table 3](https://doi.org/10.1145/1277548.1277581)

The earlier Kociemba-subgroup bitmap experiments use Tomas Rokicki's public Cube20 CWEB programs. `boundary_fibres.py` pins four source files and two headers. The locally authored search extension is `src/boundary_hcoset.inc`. Twophase and nxopt were used to propose outer words. Sticker replay verifies the words independently of those tools. Complement digests use sorted `SING ...` lines with LF line endings. The joint-route surveys use Byun's entrance IDs and anchor words, followed by this project's 96-sticker calculations. The historical 17-turn propagation and its 1,352 holes are recorded in `boundary_fibres.json`. [CWEB sources](https://www.cube20.org/src/) · [Pinned solver source](https://github.com/rokicki/cube20src/tree/f430921a48306874864b9f2ac8a059b43492fd3a)
