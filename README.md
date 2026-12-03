# SPELL-tools

Scripts for preparing gene-expression datasets from GEO for
[SPELL](https://doi.org/10.1093/bioinformatics/btm403) (Serial Pattern of Expression
Levels Locator), a search engine that finds genes with similar expression patterns
across a large collection of datasets.

SPELL-tools turns GEO series into the files SPELL loads:

- **`{ID}.final.pcl`:** a gene × condition table of log-scale expression values,
  with gene IDs mapped to the SPELL instance's gene list
- **`{ID}.info`:** dataset metadata and value statistics
- **dataset rows:** metadata for SPELL's datasets table

It handles both microarray and RNA-seq data.

## Workflows

### Microarray (`bin/pipeline`)

1. **Get data:** `fetch_GSE` downloads GEO SOFT files. Optionally, `split-gse-by-platform`
   splits series by platform and `analyzeGSMs` finds samples shared between series.
2. **Process:** `bin/pipeline` runs, for each series:

   | Step | Tool | What it does |
   |---|---|---|
   | 1 | `SeriesFamilyParser` | SOFT file → PCL table plus `.info` |
   | 2 | `MissingValues` | removes genes and datasets with too many missing values |
   | 3 | `KNNImputer` (Sleipnir) | fills in the remaining missing values |
   | 4 | `mapGeneNames.rb` | maps probe IDs to standard gene IDs with a `--map` file |
   | 5 | `MeanGenesThatAgree` | averages genes measured by more than one probe |
   | 6 | `collectFinalData.rb` | log2-transforms data that isn't already log-scale |

   Optionally, `--qdab` also builds Sleipnir distance files.

### RNA-seq (`bin/rnaseq_pipeline`, `bin/rnaseq_counts2pcl.py`)

From a gene-level count table:

1. map gene IDs with a `--map` file
2. keep genes with ≥ 1 CPM in ≥ 3 samples
3. TMM-normalize
4. write log2(CPM + 1)

Accepted inputs include plain count matrices, featureCounts and HTSeq output, GEO
per-sample files, Salmon/RSEM estimated counts, and TPM/FPKM tables. The output files
have the same format as the microarray pipeline's.

### Loading into SPELL

`addExprs` and `deleteExprs` add datasets to, or remove them from, a SPELL database.
`spell_prepare` and `spell_merge` combine directories of PCL files. See `bin/README`.

## Requirements

- bash, wget or curl
- Java JDK (`java` and `javac`; `bin/pipeline` compiles its Java tools on first use)
- Ruby
- Python 3 with numpy and pandas
- [Sleipnir](https://github.com/FunctionLab/sleipnir)'s `KNNImputer` on the `PATH`
  (plus `Distancer` and `Dat2Dab` for `--qdab`)
- a MySQL client, for loading

The easiest way to get all of these is the Docker container in
[`docker/`](docker/README.md): build it once, then run any script with
`docker/spell-docker`.

## Quick start

```bash
git clone https://github.com/alliance-genome/spell-tools.git
cd spell-tools/docker && docker build -t spell-tools .   # one time, 10-20 minutes
./spell-docker /spell-tools/docker/selftest.sh            # check the image

cd ~/my_datasets
/path/to/spell-tools/docker/spell-docker pipeline -v --in download --out out --map genes.map GSE12345
/path/to/spell-tools/docker/spell-docker rnaseq_pipeline --in counts --out out --map genes.map GSE67890
```

Every script prints its options with `-h` or `--help`.

## Organisms and gene maps

SPELL-tools works for any organism, but several defaults assume *S. cerevisiae*.
Gene IDs are translated with a map file (`ALIAS<TAB>STANDARD_ID`) that matches your
SPELL instance's gene list. See
[Adapting SPELL-tools to other organisms](docs/adapting-to-other-organisms.md).

## Documentation

| Document | Contents |
|---|---|
| [`bin/README`](bin/README) | script reference: setup, merging PCL directories, utilities, RNA-seq |
| [`docker/README.md`](docker/README.md) | building and using the container, the self-test |
| [`docs/adapting-to-other-organisms.md`](docs/adapting-to-other-organisms.md) | gene maps, organism options, yeast defaults |
| [`Processing_RNA-seq_datasets.txt`](Processing_RNA-seq_datasets.txt) | a worked RNA-seq example, step by step |
| [`CHANGELOG.md`](CHANGELOG.md) | changes and releases |
| [`LICENSE`](LICENSE) | licenses: MIT for code written in 2026, original terms for the rest |

## Repository layout

```
bin/                              scripts (pipeline, rnaseq_pipeline, fetch_GSE, addExprs, ...)
edu/princeton/function/tools/     Java tools used by bin/pipeline
docker/                           container definition, run script, self-test
docs/                             guides
```

## History

SPELL-tools was written in 2011 at Princeton University by Peter Koppstein, for
preparing GEO datasets for SPELL. It was originally kept in a Mercurial repository on
Bitbucket (Atlassian). That repository no longer exists. The code was imported to
GitHub with its full commit history, probably around 2018, and moved to the
alliance-genome organization ([alliance-genome/spell-tools](https://github.com/alliance-genome/spell-tools))
in 2026. The `refs/import/...` references on GitHub are
left over from that import. Changes since 2011 are listed in
[`CHANGELOG.md`](CHANGELOG.md).

## Citation

If you use SPELL, please cite: Hibbs MA, Hess DC, Myers CL, Huttenhower C, Li K,
Troyanskaya OG. *Exploring the functional landscape of gene expression: directed
search of large microarray compendia.* Bioinformatics 2007;23(20):2692–2699.
[doi:10.1093/bioinformatics/btm403](https://doi.org/10.1093/bioinformatics/btm403)

## License

SPELL-tools contains files under different licenses; see [`LICENSE`](LICENSE).

- **Files written in 2026** are licensed under the MIT License, copyright Saccharomyces
  Genome Database (SGD): the RNA-seq scripts (`bin/rnaseq_counts2pcl.py`,
  `bin/rnaseq_pipeline`), `bin/build_systematic_map`, `bin/check_scale`, `docker/`,
  `docs/`, `README.md` and `Processing_RNA-seq_datasets.txt`. These files are marked
  `SPDX-License-Identifier: MIT` where the format allows a comment.
- **The original SPELL-tools** (written 2005–2011 at Princeton University) and the
  changes made to it since keep the terms stated in each file. Many of these carry a
  Creative Commons Attribution-NonCommercial-ShareAlike 3.0 notice
  ([CC BY-NC-SA 3.0](https://creativecommons.org/licenses/by-nc-sa/3.0/)), which also
  applies to changes made to them. Files without a notice remain under their original
  authors' copyright.
