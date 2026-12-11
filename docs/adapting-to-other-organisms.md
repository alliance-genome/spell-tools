# Adapting SPELL-tools to other organisms

SPELL-tools works for any organism, but several defaults assume *S. cerevisiae*.
This applies however you run the scripts: directly, or in the container from [`docker/`](../docker/README.md).

For another organism:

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
4. **Get your organism's GEO series, and keep only its samples.**
   - `bin/fetch_GSE --organism Genus+species` lists or downloads the GEO series for an
     organism (default `Saccharomyces+cerevisiae`; write spaces as `+`).
   - `bin/select_GSE --organism "Genus species"` keeps downloaded series whose platform
     organism matches (exactly or as a regular expression).
   - `bin/split-gse-by-platform --organism "Genus species"` removes samples of other
     organisms from series that mix them. It matches the samples' organism names, so it
     also keeps strains ("Genus species STRAIN"), but not hybrids or two-channel samples
     with another organism in one channel.
   - Alternatively, `--winnow TAXID` keeps samples with that NCBI taxonomy ID (`sce` is a
     shorthand for 4932). Strains have their own taxonomy IDs (e.g. 559292 for
     *S. cerevisiae* S288C), which `--winnow` drops, so `--organism` is usually better.
5. **Optional: `--kegg <KEGG organism ID>`** (e.g. `hsa`, `mmu`, `dme`, `cel`) names the
   default output folder and the default map file (`<KEGG_ID>_systematic.map` for
   `bin/pipeline`, `<KEGG_ID>.map` for `rnaseq_pipeline`).

## Yeast defaults to know about

| Script | Default | Change with |
|---|---|---|
| `bin/pipeline` | `--kegg sce`; map `sce_systematic.map` from `build_systematic_map` (SGD) | `--map FILE`, `--kegg ID` |
| `bin/rnaseq_pipeline` | `--kegg sce`; map from `parseEntrezGeneInfo`; organism "Saccharomyces cerevisiae" when there is no GEO metadata and `--kegg` is `sce` | `--map FILE`, `--kegg ID`, `--organism NAME` |
| `bin/parseEntrezGeneInfo` | `--kegg_id sce --tax_id 559292` | `--kegg_id ID --tax_id TAXID` |
| `bin/build_systematic_map` | yeast only (`SGD_features.tab`) | not applicable to other organisms; build your own map |
| `bin/fetch_GSE` | `--organism Saccharomyces+cerevisiae` | `--organism Genus+species` |
| `bin/select_GSE` | no organism filter | `--organism "Genus species"` |
| `bin/split-gse-by-platform` | no organism filter | `--organism "Genus species"`, or `--winnow TAXID` |

## Using NCBI Gene for the map

`bin/parseEntrezGeneInfo --kegg_id ID --tax_id TAXID` downloads NCBI's `gene_info.gz`
and writes `<KEGG_ID>.map`, mapping official symbols and synonyms to **NCBI Entrez Gene
IDs**. Use it only if your SPELL instance's gene list uses Entrez Gene IDs; otherwise
build the map from the identifiers your instance uses. The Python part
(`parseEntrezGeneInfo.py`) currently knows these KEGG IDs: `sce`, `hsa`, `mmu`, `rno`,
`dme`, `cel`, `ath`, `ddi`, `xla`. Add an entry to its `org2taxID` table for others.

## Microarray platforms

`SeriesFamilyParser.java` picks the platform column with gene identifiers by name. It
tries `ORF`, `GENE_SYMBOL`, `GENE SYMBOL`, `GENE_NAME`, `GENE NAME`, `GENE ID`, `DDB`, in
that order. If your organism's platforms label gene identifiers differently, the
parser stops with "One or more columns are missing (… gn: 0 …)" and "Could not parse
SOFT file". Add the column name to the `"Gene names"` keyword list in that file.
