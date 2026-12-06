# A 52-turn upper bound for the 4×4×4 cube

Every legal visible position of the four-layer cube, modulo whole-cube rotation, can be solved in at most **52 moves in the outer block turn metric (OBTM)**. The computer-assisted argument gives 32 turns for reduction and uses the 20-turn theorem for the resulting three-layer cube. The exact diameter and a universal bound of 51 remain open in this work.

| Paper | Typeset manuscript | Editable XeLaTeX source |
| --- | --- | --- |
| English | [Read the English paper](paper/en/obtm52-en.pdf) | [Main file](paper/en/main.tex) · [Manuscript text](paper/en/article.tex) |
| 中文 | [阅读中文论文](paper/zh/obtm52-zh.pdf) | [主文件](paper/zh/main.tex) · [论文正文](paper/zh/article.tex) |

mohang Lv (Xi'an Jiaotong University). *A 52-turn upper bound for the 4×4×4 cube in the outer block turn metric(OBTM)*. Zenodo preprint, 6 December 2026. [DOI 10.5281/zenodo.24890453](https://doi.org/10.5281/zenodo.24890453) · [Citation metadata](CITATION.cff)

## Checking the result

Use a 64-bit build of Python 3.11 or newer. Extract the complete distribution and run these commands at its root. When starting from a Git checkout, first place the accompanying release assets in the locations listed below.

```sh
python tools/verify.py
python partition_cover.py
```

The first command verifies every file listed in `SHA256SUMS`. The second checks the physical row records, integrity of the prefix archive, and the arithmetic in the final report. Its expected summary includes `OBTM 52 required rows 223593`. To inspect the two computational premises of the global result, run the census and the all-row physical replay in the [replication guide](docs/REPRODUCING.md).

The proof concerns **all** legal starts. The last census has 338,499,864 layouts in 135,570 support-partition orbits, yielding 223,593 distinct rows after symmetry reduction. For each row the archived words give cuts that hit every compatible perfect matching. Some earlier branches share the reduction budget across two stages. Lean proves the composition given explicit coverage and distance hypotheses and checks selected physical words. The matching enumeration and the external stage-distance results have their own verifiers. [Final report](results/partition_cover.json) · [Scope of the Lean development](formal/README.md)

The physical sample and the full row replay both require a C++20 compiler. The initial and final centre censuses also use NumPy. [Commands and expected output](docs/REPRODUCING.md) · [Local verification record](docs/LOCAL-CHECK.md)

## Contents

| Path | Contents |
| --- | --- |
| `paper/en/`, `paper/zh/` | Standalone papers, printable PDFs and editable sources |
| `formal/` | Pinned Lean 4.8.0 project, all imported modules and certificate exporters |
| `certificates/` | Row records, physical words and archived finite certificates |
| `src/`, `research/`, root `*.py` | C++20 kernels, geometric models, proof drivers and earlier experiments |
| `data/`, `results/`, `tests/` | Upstream metadata, exact integer ledgers and regression suite |
| `assets/`, `tools/` | Compressed inputs for offline replication, checksums and restoration tools |

`results/replay_audit.json` is the historical audit of the [earlier 30-page Chinese working paper](paper/history/working-paper-zh.pdf). Its paper hash identifies that edition. `SHA256SUMS` identifies the two publication PDFs in this distribution. Reports from intermediate searches can describe residual cases as open. The global conclusion is in `results/partition_cover.json`. The separate lower-budget ledger is `results/shorter_wave.json`.

English technical notes describe the earlier methods and the scope of their certificates. [Local entrance families](docs/local-entrance.md) · [Stage-3 interface](docs/stage-interface.md) · [Boundary and short-tail experiments](docs/boundary-methods.md)

## Hosting on GitHub

The complete local ZIP is a ZIP64 distribution. For GitHub, commit the manuscript, code, notices and small certificates. The supplied `.gitignore` excludes the large assets below. Attach these five files separately to the same GitHub Release, retaining their basenames. All five fit the individual release-asset limit. A reader with a source checkout places them as follows.

| Release asset | Location in the checkout |
| --- | --- |
| `partition_cover_words.gz` | `certificates/partition_cover_words.gz` |
| `phase1-distance.zip` | `assets/phase1-distance.zip` |
| `census-flags.zip` | `assets/census-flags.zip` |
| `census-rows.zip` | `assets/census-rows.zip` |
| `upstream-inputs.zip` | `assets/upstream-inputs.zip` |

From a checkout with the GitHub CLI installed, the following commands retrieve the five assets. Replace `TAG` with the tag chosen by the publisher. The one-file offline distribution already contains them in the correct locations.

```sh
gh release download TAG --pattern 'partition_cover_words.gz' --dir certificates
gh release download TAG --pattern '*.zip' --dir assets
python tools/verify.py
```

GitHub documents a 100 MiB limit for ordinary Git files and an individual release-asset size below 2 GiB. The upstream MIT notices and CC BY attribution travel with their respective materials. The publisher retains the choice of licence for the original project material. [GitHub large files](https://docs.github.com/en/repositories/working-with-files/managing-large-files-on-github/about-large-files-on-github) · [GitHub releases](https://docs.github.com/en/repositories/releasing-projects-on-github/about-releases) · [Data provenance and third-party notices](data/PROVENANCE.md)
