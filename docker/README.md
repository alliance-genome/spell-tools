# SPELL-tools in Docker

A container with everything needed to run the SPELL-tools data-processing scripts,
for both microarray and RNA-seq data, on any machine with Docker (macOS on Apple
Silicon or Intel, Linux, Windows with WSL 2).

| | Needed for | In the image |
|---|---|---|
| Sleipnir `KNNImputer`, `Distancer`, `Dat2Dab` | microarray pipeline (`bin/pipeline`, `--qdab`) | built from [FunctionLab/sleipnir](https://github.com/FunctionLab/sleipnir) at commit `8c4bcf8` |
| Java JDK (`java`, `javac`) | microarray pipeline (SeriesFamilyParser, MissingValues, MeanGenesThatAgree) | OpenJDK 17 |
| Ruby | microarray pipeline (`mapGeneNames.rb`, `runKnnImpute.rb`, `collectFinalData.rb`), `analyzeGSMs` | Ubuntu's Ruby |
| Python 3, numpy, pandas | RNA-seq (`bin/rnaseq_pipeline`, `bin/rnaseq_counts2pcl.py`), `parseEntrezGeneInfo.py` | numpy 1.24.4, pandas 2.0.3 |
| wget, curl, mysql client | downloads (`fetch_GSE`, ...), `addExprs`/`deleteExprs` | Ubuntu packages |
| Salmon, sra-tools | quantifying raw RNA-seq reads (optional) | only with `--build-arg WITH_SALMON=1` |

The SPELL-tools code itself is **not** in the image. `docker/spell-docker` shares your
checkout with the container, so it always runs the branch you have checked out, and
code changes need no rebuild.

## Files

| File | Purpose |
|---|---|
| `Dockerfile` | image definition (Ubuntu 22.04 by default) |
| `.dockerignore` | sends only the Dockerfile to Docker when building |
| `spell-docker` | runs a command in the container with your checkout and data folder shared |
| `selftest.sh` | checks the image with made-up data (no downloads, no other files needed) |

## Build

```bash
cd spell-tools/docker
docker build -t spell-tools .                                   # about 10-20 minutes
docker build --build-arg WITH_SALMON=1 -t spell-tools:salmon .  # also Salmon + sra-tools
```

Other build options:

| Option | Default | |
|---|---|---|
| `--build-arg UBUNTU_VERSION=20.04` | `22.04` | Sleipnir's own CI last ran on 20.04; 22.04 is also tested |
| `--build-arg SLEIPNIR_COMMIT=<hash>` | `8c4bcf8…` | another Sleipnir version |
| `--build-arg SALMON_VERSION=…`, `SRATOOLS_VERSION=…` | `1.10.3`, `3.2.1` | with `WITH_SALMON=1` |

If the Sleipnir build fails, the build stops with "Sleipnir build did not produce
KNNImputer". Save the output (`docker build -t spell-tools . 2>&1 | tee build.log`) and
look at the first `error:` lines.

## Check the image

```bash
spell-tools/docker/spell-docker /spell-tools/docker/selftest.sh
```

The self-test generates its own data and checks:

1. the tools (and Salmon/sra-tools, if built with them)
2. KNNImputer fills in missing values
3. `bin/pipeline` with KNNImputer on two made-up GEO series, a two-channel log-ratio
   series and a single-channel linear series. It checks that missing values are
   imputed, mostly-missing genes removed, genes measured by two probes averaged, and
   values passed through (or log2-transformed) correctly.
4. `bin/rnaseq_counts2pcl.py` on a made-up count table: PCL format, and an 8-fold
   induced gene measured as a log2 fold change of about 3

The last line should be `selftest: all checks passed`. Work files go to
`/tmp/spell-selftest` inside the container and disappear with it. To keep them, for
example after a failure, run from a scratch folder:

```bash
spell-tools/docker/spell-docker env SELFTEST_OUT=/work/spell-selftest /spell-tools/docker/selftest.sh
```

## Run

`spell-docker` shares two folders with the container:

| Container | Your machine |
|---|---|
| `/spell-tools` | this SPELL-tools checkout (the folder above `docker/`) |
| `/work` | your data folder: `$SPELL_DATA` if set, otherwise the current folder |

The command runs in the container folder that matches your current folder, and
`spell-tools/bin` is on the `PATH`. Use paths **relative to the current folder**;
absolute paths from your machine (`/Users/...`, `/home/...`) don't exist inside the
container.

```bash
# optional: a shorter command (add to ~/.zshrc or ~/.bashrc)
alias spell-docker=/path/to/spell-tools/docker/spell-docker

cd my_datasets
spell-docker                         # interactive shell in the container
spell-docker pipeline -v --in download --out out --map genes.map GSE12345
spell-docker rnaseq_pipeline --in counts --out out --map genes.map GSE67890
spell-docker fetch_GSE --help
```

To work across several folders, set `SPELL_DATA` to a folder that contains them all,
then run `spell-docker` from anywhere inside it:

```bash
export SPELL_DATA=~/spell_data
cd ~/spell_data/2026_batch
spell-docker pipeline --in ../downloads --out out --map ../maps/genes.map GSE12345
```

| Variable | Default | |
|---|---|---|
| `SPELL_DATA` | current folder | data folder shared as `/work` |
| `SPELL_IMAGE` | `spell-tools:latest` | image to run, e.g. `spell-tools:salmon` |

Notes:

- **Gene map.** `--map` takes a tab-separated file `ALIAS<TAB>STANDARD_ID[|ID2...]`
  that maps the IDs in your data to the gene IDs your SPELL instance uses (see
  [Adapting to other organisms](#adapting-to-other-organisms)).
  `bin/build_systematic_map` builds such a map **for *S. cerevisiae* only**: it needs
  the yeast-specific file `SGD_features.tab` from the Saccharomyces Genome Database,
  which it downloads if it is not already in the download folder.
- **Java class files.** `bin/pipeline` compiles its Java tools on first use, which
  writes `.class` files into `edu/princeton/function/tools/` in your checkout. They are
  ignored by git.
- **Databases.** To reach a MySQL server running on the host from inside the container
  (for `addExprs`), use the host name `host.docker.internal` (Docker Desktop).
- **File ownership on Linux.** The container runs as root, so on a Linux host new files
  in `/work` are owned by root. Add `--user "$(id -u):$(id -g)"` to the `docker run`
  line in `spell-docker` if that is a problem. Docker Desktop on macOS and Windows maps
  ownership automatically.

## Adapting to other organisms

The tools work for any organism, but several defaults assume *S. cerevisiae*. For
another organism:

1. **Make a gene map** that translates the gene IDs found in GEO data (probe
   annotations, count tables) to the gene IDs in your SPELL instance's gene list.
   - Format: tab-separated, `ALIAS<TAB>STANDARD_ID`, one line per name. Several
     standard IDs can be given as `ID1|ID2`; such ambiguous names are dropped by the
     RNA-seq scripts.
   - Include a line mapping each standard ID to itself (`STANDARD_ID<TAB>STANDARD_ID`).
     The microarray pipeline's `mapGeneNames.rb` drops any ID that is not in the
     map, even if it is already a standard ID.
   - Sources: your model-organism database's gene/alias download, or NCBI Gene
     (see `parseEntrezGeneInfo` below).
2. **Always pass `--map`** to `bin/pipeline` and `bin/rnaseq_pipeline`. Without it:
   - `bin/pipeline` builds a yeast map with `bin/build_systematic_map` (yeast only)
   - `bin/rnaseq_pipeline` builds one with `bin/parseEntrezGeneInfo` for the `--kegg`
     organism (default `sce`)
3. **Set the organism name** where it is not taken from GEO. `bin/pipeline` and
   `rnaseq_pipeline` read it from the GEO SOFT / series-matrix files. When there is no
   GEO metadata, `rnaseq_pipeline` labels datasets "Saccharomyces cerevisiae" if
   `--kegg` is `sce` (the default) and leaves the organism blank otherwise, unless you
   pass `--organism "Genus species"` (also `rnaseq_counts2pcl.py --organism`).
4. **Keep only your organism's samples** from GEO series that mix organisms.
   `bin/split-gse-by-platform --winnow TAXID` keeps samples with that NCBI taxonomy
   ID (`sce` is accepted as a shorthand for 4932; use the number for other organisms).
   Strain-level taxonomy IDs differ from the species ID, so check what your series use.
5. **Optional: `--kegg <KEGG organism ID>`** (e.g. `hsa`, `mmu`, `dme`, `cel`) names the
   default output folder and the default map file (`<KEGG_ID>_systematic.map` for
   `bin/pipeline`, `<KEGG_ID>.map` for `rnaseq_pipeline`).

### Yeast defaults to know about

| Script | Default | Change with |
|---|---|---|
| `bin/pipeline` | `--kegg sce`; map `sce_systematic.map` from `build_systematic_map` (SGD) | `--map FILE`, `--kegg ID` |
| `bin/rnaseq_pipeline` | `--kegg sce`; map from `parseEntrezGeneInfo`; organism "Saccharomyces cerevisiae" when there is no GEO metadata and `--kegg` is `sce` | `--map FILE`, `--kegg ID`, `--organism NAME` |
| `bin/parseEntrezGeneInfo` | `--kegg_id sce --tax_id 559292` | `--kegg_id ID --tax_id TAXID` |
| `bin/build_systematic_map` | yeast only (`SGD_features.tab`) | not applicable to other organisms; build your own map |
| `bin/split-gse-by-platform` | no organism filter unless `--winnow` | `--winnow TAXID` |

### Using NCBI Gene for the map

`bin/parseEntrezGeneInfo --kegg_id ID --tax_id TAXID` downloads NCBI's `gene_info.gz`
and writes `<KEGG_ID>.map`, mapping official symbols and synonyms to **NCBI Entrez Gene
IDs**. Use it only if your SPELL instance's gene list uses Entrez Gene IDs; otherwise
build the map from the identifiers your instance uses. The Python part
(`parseEntrezGeneInfo.py`) currently knows these KEGG IDs: `sce`, `hsa`, `mmu`, `rno`,
`dme`, `cel`, `ath`, `ddi`, `xla`. Add an entry to its `org2taxID` table for others.

### Microarray platforms

`SeriesFamilyParser.java` picks the platform column with gene identifiers by name. It
tries `ORF`, `GENE_SYMBOL`, `GENE SYMBOL`, `GENE_NAME`, `GENE NAME`, `GENE ID`, `DDB`, in
that order. If your organism's platforms label gene identifiers differently, the
parser stops with "One or more columns are missing (… gn: 0 …)" and "Could not parse
SOFT file". Add the column name to the `"Gene names"` keyword list in that file.

## Sharing a built image

Others can build from this folder. To give them your built image instead:

```bash
docker save spell-tools:latest | gzip > spell-tools-image.tar.gz
docker load < spell-tools-image.tar.gz    # on the other machine (same CPU type)
```

The image contains only the tools listed above. No data or SPELL-tools code is
inside it. An image built on Apple Silicon (arm64) runs natively only on arm64
machines; build on the target machine, or use `docker buildx build --platform
linux/amd64`, for Intel/AMD hosts.
