# Changelog

Notable changes to SPELL-tools, newest first. Until December 2026 these notes were the
"News" list in the top-level `README`; the 2011 entries below keep their original
wording.

Releases have not been numbered so far. Two old git tags mark points in the 2011 work
(`Combination`, 2011-07-05, and `Automated_Excision`, 2011-08-04). See
[Versioning](#versioning) at the end for a suggested numbering from here on.

## [Unreleased]

## [2.1.2] - 2026-12-11

### Added
- `bin/split-gse-by-platform --organism NAME`: keep only samples of that organism, matched
  by the samples' organism names. Unlike `--winnow TAXID` it also keeps strain-level
  organisms (e.g. "Saccharomyces cerevisiae S288C", taxid 559292). It leaves out hybrids
  and two-channel samples with another organism in one channel.

### Fixed
- `bin/split-gse-by-platform --winnow TAXID` with a numeric taxonomy ID kept no samples:
  the ID was read from the wrong argument. `--winnow sce` was not affected.

### Changed
- `docs/adapting-to-other-organisms.md`: getting GEO series for another organism with
  `fetch_GSE --organism`, `select_GSE --organism` and `split-gse-by-platform --organism`.

## [2.1.1] - 2026-12-03

### Added
- `LICENSE`: the MIT License (copyright Saccharomyces Genome Database (SGD)) for the code
  written in 2026, listed by file. All other files keep their original terms.
- `SPDX-License-Identifier: MIT` headers in those files.

### Changed
- `bin/rnaseq_counts2pcl.py` and `bin/rnaseq_pipeline`: MIT license header instead of
  the CC BY-NC-SA 3.0 header copied from the older scripts.

## [2.1.0] - 2026-12-03
** the Docker container and documentation (minor version: new features,
  nothing changed for existing users)

### Added
- `docker/`: a container with everything SPELL-tools needs for both the microarray
  and the RNA-seq workflows:
  - Sleipnir KNNImputer, Distancer and Dat2Dab
  - Java JDK, Ruby, and Python with numpy/pandas
  - optional Salmon and sra-tools (`--build-arg WITH_SALMON=1`)
  - a run script (`docker/spell-docker`) and a self-test that uses made-up data
- `docs/adapting-to-other-organisms.md`: how to use SPELL-tools for organisms other
  than *S. cerevisiae*, including gene maps, `--map`, `--organism`, organism filters
  and the yeast defaults
- `README.md`: overview of the tools and workflows, with links to the other
  documentation
- `CHANGELOG.md` (this file): the "News" list from the old `README`

## [2.0.0] - 2026-12-01: RNA-seq support, gene mapping, current GEO access, pipeline fixes

Merged into `master` as pull request #1 (`7c095de`, from branch `mapping_fix`).

### Added
- RNA-seq processing (first added 2026-10-16 on branch `rnaseq`):
  - `bin/rnaseq_counts2pcl.py` converts a gene-level count table into `{ID}.final.pcl`
    and `{ID}.info`, in the same format as the microarray pipeline:
    - **Inputs:** a plain matrix, featureCounts output, HTSeq-count files, NCBI-computed
      GEO counts, Salmon/RSEM estimated counts, TPM/FPKM tables, or values that are
      already log-scale
    - **Processing:** gene-ID mapping with a `.map` file, CPM expression filter, TMM
      normalization, then log2(CPM + 1); `--no-log` writes linear values instead
  - `bin/rnaseq_pipeline` is the batch driver, the counterpart of `bin/pipeline`. It
    also reads unpacked GEO `{ID}_RAW/` folders of per-sample files.
  - See `bin/README` Part 5 and `Processing_RNA-seq_datasets.txt`.
- `bin/build_systematic_map`: builds an alias → systematic ORF name map for
  *S. cerevisiae* from SGD's `SGD_features.tab`.
- `bin/check_scale`: flags GEO datasets whose values may not end up on a log scale in
  `.final.pcl`.
- `.gitignore` for `__pycache__/` and `*.class`.

### Changed
- `bin/pipeline` uses the `--map` file for gene mapping. Its default map is
  `KEGG_ID_systematic.map`, built by `build_systematic_map`.
- `fetch_GSE`, `getPMID`, `getCitationInformationFromGEO` and `parseEntrezGeneInfo`:
  current GEO/NCBI addresses over https, and SuperSeries read from GEO's plain-text
  records.
- `SeriesFamilyParser.java`:
  - prefers the ORF column for gene names
  - splits multi-gene probe IDs on `///` and `;`
- `mapGeneNames.rb`: strips the `ORF:` prefix used by some Agilent platforms.
- `filename_to_PMID`: finds the GSE ID in any PCL file name.
- `addExprs`:
  - uses `create_expression_table.jar` when present
  - matches files in `dataset_list.txt` exactly
  - stops when CreateExpressionTable fails
  - runs `mysql --local-infile=1` for loading
- Compatibility:
  - `parseEntrezGeneInfo.py` runs on Python 3
  - the Ruby scripts run on Ruby 3
  - `#!/bin/bash` for scripts that use bash features

### Fixed
- `bin/pipeline` 0.1.16: KNN imputation (step 3) now starts from the MissingValues
  output. A dataset that MissingValues discards is skipped instead of processed.
- `bin/pipeline` 0.1.17: a failed step now skips the dataset under bash 4.4 and later.
  Before, it printed "continue: only meaningful in a loop" and carried on.
- `runKnnImpute.rb`:
  - exits with an error when KNNImputer fails
  - restores the EWEIGHT row that current Sleipnir KNNImputer no longer writes
- `MeanGenesThatAgree.java`: two genes with identical values could make the agreement
  cutoff NaN, so that every multi-probe gene was discarded (about 1 run in 20 for
  GSE111075). The cutoff now stays finite.

## [1.0.0] - 2011 (original development)

- **2011.07.31:** The following are now supported:
  - splitting of GSE files by platform (`split-gse-by-platform`)
  - analysis of sample overlaps amongst GSE files (`analyzeGSMs`)
  - automated excision of samples from GSE files based on analysis results
    (`analyzeGSMs --proceed`)
- **2011.07.19:** Pipeline now supports per-platform family.soft files
  (`GSEnnnGPLmmm_family.soft`)
- **2011.07.18:** `SeriesFamilyParser.java` now counts certain lines with terminating
  tabs toward missing value count
- **2011.06.29:** `.java` files are in `edu/princeton/function/tools`, and `.class`
  files are placed in the same directory
- **2011.06.27:** `split-pcl` for interactive splitting of PCL files

The last 2011 commit is `f8c2404` (2011-09-15).

This work was written by Peter Koppstein at Princeton University and kept in a
Mercurial repository on Bitbucket (Atlassian), which no longer exists. It was imported
to GitHub with its full history, probably around 2018, and moved to the alliance-genome
organization (https://github.com/alliance-genome/spell-tools) in 2026.

## Versioning

A suggested scheme from here on: number releases with
[semantic versioning](https://semver.org/) (MAJOR.MINOR.PATCH) and tag them in git:

- **`v1.0.0`:** the 2011 code as it stood before 2026 (`f8c2404`)
- **`v2.0.0`:** the 2026-12-01 merge (`7c095de`). It's a major version because the
  default gene map and several script behaviors changed.
- **Next:** this file's **[Unreleased]** section becomes `v2.1.0` (new features, nothing
  changed for existing users).

To create the tags and publish them as GitHub releases:

```bash
git tag -a v1.0.0 f8c2404 -m "SPELL-tools as of 2011"
git tag -a v2.0.0 7c095de -m "RNA-seq support, gene mapping, current GEO access, pipeline fixes"
git push origin v1.0.0 v2.0.0
```

On GitHub you can then turn each tag into a release under **Releases → Draft a new
release**, pasting the matching section of this file as the notes. With each new
release, rename **[Unreleased]** to the new version and date, and start a new empty
**[Unreleased]** section.
