#!/usr/bin/env python3
# License: Creative Commons Attribution-NonCommerical-ShareAlike 3.0 Unported (CC BY-NC-SA 3.0)
# See http://creativecommons.org/licenses/by-nc/3.0/
"""
rnaseq_counts2pcl.py -- convert an RNA-seq gene-level count matrix into a
SPELL-ready PCL file plus a pipeline-compatible .info file.

This is the RNA-seq counterpart of the microarray path in bin/pipeline
(SeriesFamilyParser -> MissingValues -> KNNImputer -> mapGeneNames ->
MeanGenesThatAgree -> collectFinalData).  RNA-seq counts have no missing
values and no probes, so those stages are replaced by:

  1. read      counts matrix / featureCounts table / per-sample HTSeq files
  2. map       gene IDs -> standard IDs using a SPELL .map file (optional);
               counts for IDs that map to the same gene are summed
  3. filter    keep genes with CPM >= --min-cpm in >= --min-samples samples
  4. normalize TMM (default), upper-quartile, or plain CPM
  5. log2      log2(CPM + --prior-count)   (skipped with --no-log: linear CPM)
  6. write     {ID}.final.pcl and {ID}.info

Requires: python3, numpy, pandas.  Run with -h for options.
"""

import argparse
import gzip
import math
import os
import re
import sys

import numpy as np
import pandas as pd

VERSION = "0.1.0"

FEATURECOUNTS_ANNOT = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]

INFO_HEADER = ["File", "DatasetID", "Organism", "Platform", "ValueType", "#channels",
               "Title", "Description", "PubMedID", "#features", "#samples", "date",
               "Min", "Max", "Mean", "#Neg", "#Pos", "#Zero", "#MV", "#Total",
               "#Channels", "logged", "zerosAreMVs", "MVcutoff"]


def log(msg, verbose=True):
    if verbose:
        print(f"rnaseq_counts2pcl: {msg}", file=sys.stderr)


def die(msg, code=1):
    print(f"rnaseq_counts2pcl: ERROR: {msg}", file=sys.stderr)
    sys.exit(code)


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "r", encoding="utf-8", errors="replace")


def sniff_sep(path):
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            if "\t" in line:
                return "\t"
            if "," in line:
                return ","
            return r"\s+"
    return "\t"


# ---------------------------------------------------------------- reading

def read_one(path, gene_col=None, verbose=False):
    """Read a single table and return (counts DataFrame indexed by gene ID)."""
    sep = sniff_sep(path)
    df = pd.read_csv(path, sep=sep, comment="#", dtype=str, engine="python" if sep == r"\s+" else "c")
    if df.shape[1] < 2:
        die(f"{path}: need at least an ID column and one sample column")

    cols = list(df.columns)
    # featureCounts: Geneid Chr Start End Strand Length sample...
    if cols[:6] == FEATURECOUNTS_ANNOT:
        log(f"{path}: featureCounts format detected", verbose)
        df = df.drop(columns=FEATURECOUNTS_ANNOT[1:]).set_index("Geneid")
        df.columns = [re.sub(r"\.(bam|sam|cram)$", "", os.path.basename(c)) for c in df.columns]
    else:
        idcol = gene_col if gene_col else cols[0]
        if idcol not in df.columns:
            die(f"{path}: gene column '{idcol}' not found; columns are: {', '.join(cols[:10])}")
        df = df.set_index(idcol)
        # HTSeq-count style headerless 2-column file: pandas used the first row as header
        if df.shape[1] == 1 and _is_number(df.columns[0]):
            first = pd.DataFrame({os.path.basename(path): [df.columns[0]]}, index=[df.index.name])
            df.columns = [re.sub(r"(\.counts?)?(\.txt|\.tsv)?(\.gz)?$", "", os.path.basename(path))]
            first.columns = df.columns
            df = pd.concat([first, df])

    df.index = df.index.astype(str).str.strip()
    df.index.name = "ID"

    # Drop non-numeric annotation columns (e.g. symbol/description in GEO supplementary tables)
    numeric = df.apply(pd.to_numeric, errors="coerce")
    keep = []
    for c in df.columns:
        frac = numeric[c].notna().mean()
        if frac >= 0.9:
            keep.append(c)
        else:
            log(f"{path}: dropping non-numeric column '{c}'", verbose)
    if not keep:
        die(f"{path}: no numeric sample columns found")
    return numeric[keep]


def _is_number(s):
    try:
        float(s)
        return True
    except (TypeError, ValueError):
        return False


def read_counts(paths, gene_col=None, verbose=False):
    frames = [read_one(p, gene_col, verbose) for p in paths]
    if len(frames) == 1:
        df = frames[0]
    else:
        df = pd.concat(frames, axis=1, join="outer")
        log(f"merged {len(paths)} files -> {df.shape[1]} samples", verbose)
    # HTSeq/STAR summary rows
    special = df.index.str.startswith("__") | df.index.isin(
        ["N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous"])
    if special.any():
        log(f"dropping {special.sum()} summary rows (e.g. __no_feature)", verbose)
        df = df[~special]
    if df.columns.duplicated().any():
        die("duplicate sample column names: " + ", ".join(df.columns[df.columns.duplicated()]))
    return df


def strip_versions(df, mode, verbose=False):
    """Strip Ensembl-style version suffixes (ENSG00000141510.17 -> ENSG00000141510)."""
    looks_versioned = df.index.str.match(r"^ENS[A-Z]*\d+\.\d+$").mean() > 0.5
    if mode == "yes" or (mode == "auto" and looks_versioned):
        df = df.copy()
        df.index = df.index.str.replace(r"\.\d+$", "", regex=True)
        df = df.groupby(level=0, sort=False).sum(min_count=1)
        log("stripped version suffixes from gene IDs", verbose)
    return df


TRANSCRIPT_SUFFIX = r"_(?:mRNA|transcript|tRNA|rRNA|ncRNA|snRNA|snoRNA)$"


def strip_suffixes(df, mode, verbose=False):
    """Strip transcript-type suffixes from IDs, e.g. YPL071C_mRNA -> YPL071C
    (SGD transcriptome names, as used by Salmon/kallisto indexes built from SGD)."""
    has = df.index.str.contains(TRANSCRIPT_SUFFIX, regex=True)
    if mode == "yes" or (mode == "auto" and has.mean() > 0.5):
        df = df.copy()
        df.index = df.index.str.replace(TRANSCRIPT_SUFFIX, "", regex=True)
        df = df.groupby(level=0, sort=False).sum(min_count=1)
        log(f"stripped transcript suffixes (e.g. _mRNA) from {int(has.sum())} IDs", verbose)
    return df


def clean_sample_names(columns):
    """Drop tool-generated suffixes/paths from sample names (Salmon quantmerge: ERR458493_quant)."""
    out = [re.sub(r"(_quant|\.quant\.sf|_counts?|\.counts?|\.genes\.results)$", "", os.path.basename(str(c)))
           for c in columns]
    return out if len(set(out)) == len(out) else list(columns)


def load_sample_map(path):
    """Two-column file: COLUMN<tab>TITLE (lines starting with # are ignored)."""
    m = {}
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                m[parts[0].strip()] = parts[1].strip()
    return m


def detect_input_type(df):
    vals = df.to_numpy(dtype=float)
    vals = vals[~np.isnan(vals)]
    if vals.size == 0:
        die("count matrix contains no numeric values")
    if (vals < 0).any():
        return "log"
    nz = vals[vals > 0]
    int_frac = np.isclose(nz, np.round(nz)).mean() if nz.size else 1.0
    if int_frac == 1.0:
        return "counts"
    # Estimated counts (Salmon NumReads, RSEM expected_count, kallisto est_counts) are mostly
    # whole numbers; TPM/FPKM values almost never are.
    if int_frac >= 0.5 and vals.max() >= 50:
        return "counts"
    if vals.max() < 50:
        return "log"
    return "abundance"


# ---------------------------------------------------------------- mapping

def load_map(path):
    """SPELL .map format: ALIAS<tab>STD1|STD2|...  (case-insensitive, like mapGeneNames.rb)."""
    alias = {}
    targets = set()
    with open_text(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").upper().split("\t")
            if len(parts) < 2 or not parts[1]:
                continue
            stds = [s for s in parts[1].split("|") if s]
            alias.setdefault(parts[0], set()).update(stds)
            targets.update(stds)
    return alias, targets


def map_ids(df, alias, targets, keep_ambiguous=False, verbose=False):
    """Map IDs to standard IDs and sum counts of IDs that collapse onto the same gene.

    An ID that is already a standard ID maps to itself.  An ID that maps to more
    than one standard ID is dropped (summing it into several genes would double
    count reads) unless keep_ambiguous is set.
    """
    rows, new_index = [], []
    unmapped = ambiguous = 0
    upper = df.index.str.upper()
    for i, gid in enumerate(upper):
        if gid in targets:
            stds = [gid]
        else:
            stds = sorted(alias.get(gid, ()))
        if not stds:
            unmapped += 1
            continue
        if len(stds) > 1 and not keep_ambiguous:
            ambiguous += 1
            continue
        for s in stds:
            rows.append(i)
            new_index.append(s)
    total = len(df)
    log(f"mapping: {total} input IDs, {unmapped} unmapped, {ambiguous} ambiguous (dropped), "
        f"{len(set(new_index))} standard genes", verbose)
    if not rows:
        die("no gene IDs could be mapped; check --map or use --no-map", code=2)
    out = df.iloc[rows].copy()
    out.index = new_index
    out.index.name = "ID"
    return out.groupby(level=0, sort=True).sum(min_count=1)


# ---------------------------------------------------------------- normalization

def calc_norm_factors(counts, method="tmm", logratio_trim=0.3, sum_trim=0.05):
    """Library-size normalization factors, following edgeR::calcNormFactors."""
    x = counts.to_numpy(dtype=float)
    nsamp = x.shape[1]
    lib = x.sum(axis=0)
    if method in ("cpm", "none"):
        return np.ones(nsamp)

    x_nz = x[(x > 0).any(axis=1)]
    if method == "uq":
        q = np.array([np.quantile(x_nz[:, j] / lib[j], 0.75) for j in range(nsamp)])
        f = q
    elif method == "tmm":
        uq = np.array([np.quantile(x_nz[:, j] / lib[j], 0.75) for j in range(nsamp)])
        ref = int(np.argmin(np.abs(uq - uq.mean())))
        f = np.array([_tmm(x_nz[:, j], x_nz[:, ref], lib[j], lib[ref], logratio_trim, sum_trim)
                      for j in range(nsamp)])
    else:
        die(f"unknown normalization method {method}")
    f = np.where(np.isfinite(f) & (f > 0), f, 1.0)
    return f / math.exp(np.mean(np.log(f)))


def _tmm(obs, ref, n_o, n_r, logratio_trim, sum_trim):
    with np.errstate(divide="ignore", invalid="ignore"):
        log_r = np.log2((obs / n_o) / (ref / n_r))
        abs_e = (np.log2(obs / n_o) + np.log2(ref / n_r)) / 2
        v = (n_o - obs) / n_o / obs + (n_r - ref) / n_r / ref
    ok = np.isfinite(log_r) & np.isfinite(abs_e) & (abs_e > -1e10)
    log_r, abs_e, v = log_r[ok], abs_e[ok], v[ok]
    if log_r.size == 0 or np.max(np.abs(log_r)) < 1e-6:
        return 1.0
    n = log_r.size
    lo_l = math.floor(n * logratio_trim) + 1
    hi_l = n + 1 - lo_l
    lo_s = math.floor(n * sum_trim) + 1
    hi_s = n + 1 - lo_s
    rl = pd.Series(log_r).rank().to_numpy()
    rs = pd.Series(abs_e).rank().to_numpy()
    keep = (rl >= lo_l) & (rl <= hi_l) & (rs >= lo_s) & (rs <= hi_s)
    if not keep.any():
        return 1.0
    f = np.nansum(log_r[keep] / v[keep]) / np.nansum(1 / v[keep])
    return 2 ** f if np.isfinite(f) else 1.0


def cpm(counts, eff_lib):
    return counts.div(eff_lib, axis=1) * 1e6


# ---------------------------------------------------------------- metadata

def parse_geo_metadata(path):
    """Parse a GEO series_matrix or family.soft file for series/sample metadata."""
    meta = {"title": "", "summary": [], "pmid": "", "organism": "", "platform": "",
            "date": "", "accession": "", "samples": {}}
    cur_gsm = None
    gsms, titles = [], []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith("!series_matrix_table_begin"):
                break
            # series_matrix style: !Key<TAB>"v1"<TAB>"v2"
            if "\t" in line and line.startswith("!"):
                key, *vals = line.split("\t")
                vals = [v.strip().strip('"') for v in vals]
                if key == "!Sample_geo_accession":
                    gsms = vals
                elif key == "!Sample_title":
                    titles = vals
                else:
                    _store(meta, key, vals)
                continue
            # SOFT style: ^SAMPLE = GSM1 / !Key = value
            m = re.match(r"^\^SAMPLE\s*=\s*(\S+)", line)
            if m:
                cur_gsm = m.group(1)
                continue
            m = re.match(r"^(![A-Za-z_0-9]+)\s*=\s*(.*)$", line)
            if m:
                key, val = m.group(1), m.group(2).strip()
                if key == "!Sample_title" and cur_gsm:
                    meta["samples"][cur_gsm] = val
                else:
                    _store(meta, key, [val])
    if gsms and len(gsms) == len(titles):
        meta["samples"].update(zip(gsms, titles))
    meta["summary"] = " ".join(meta["summary"])
    return meta


def _store(meta, key, vals):
    first = vals[0] if vals else ""
    if key == "!Series_title" and not meta["title"]:
        meta["title"] = first
    elif key == "!Series_summary":
        meta["summary"].extend(vals)
    elif key == "!Series_pubmed_id" and not meta["pmid"]:
        meta["pmid"] = first
    elif key in ("!Series_platform_id", "!Platform_geo_accession"):
        ids = [x for x in meta["platform"].split(",") if x]
        for x in vals:
            if x and x not in ids:
                ids.append(x)
        meta["platform"] = ",".join(ids)
    elif key in ("!Platform_organism", "!Sample_organism_ch1") and not meta["organism"]:
        meta["organism"] = first
    elif key == "!Series_last_update_date" and not meta["date"]:
        meta["date"] = first
    elif key == "!Series_geo_accession" and not meta["accession"]:
        meta["accession"] = first


def rename_samples(columns, sample_titles):
    if not sample_titles:
        return list(columns)
    def lookup(c):
        if c in sample_titles:
            return sample_titles[c]
        # GEO per-sample supplementary files are named GSMnnn_<anything>
        m = re.match(r"^(GSM\d+)(?:[_.-]|$)", str(c))
        return sample_titles.get(m.group(1), c) if m else c
    names = [lookup(c) for c in columns]
    seen = {}
    for n in names:
        seen[n] = seen.get(n, 0) + 1
    return [f"{n} ({c})" if seen[n] > 1 and n != c else n for n, c in zip(names, columns)]


# ---------------------------------------------------------------- output

def clean(s):
    return str(s).replace("\t", " ").replace("\n", " ").replace("\r", " ")


def write_pcl(values, path):
    """PCL layout as loaded by SPELL (Spell++ ExpressionDataset): YORF/NAME/GWEIGHT header,
    EWEIGHT row, one row per gene.  Missing values are written as NA, because the
    Spell++ tokenizer collapses consecutive tabs and an empty cell would shift columns."""
    with open(path, "w") as out:
        out.write("YORF\tNAME\tGWEIGHT\t" + "\t".join(clean(c) for c in values.columns) + "\n")
        out.write("EWEIGHT\t\t" + "\t1" * values.shape[1] + "\n")
        arr = values.to_numpy(dtype=float)
        for gid, row in zip(values.index, arr):
            g = clean(gid).upper()
            cells = ["NA" if np.isnan(v) else f"{v:.4f}" for v in row]
            out.write(f"{g}\t{g}\t1\t" + "\t".join(cells) + "\n")


def write_info(path, file_name, dataset_id, meta, value_type, values, logged=True):
    arr = values.to_numpy(dtype=float)
    finite = arr[~np.isnan(arr)]
    n_total = finite.size
    row = [file_name, dataset_id, meta.get("organism", ""), meta.get("platform", ""),
           value_type, "1", meta.get("title", ""), meta.get("summary", ""),
           meta.get("pmid", ""), str(values.shape[0]), str(values.shape[1]), meta.get("date", ""),
           f"{finite.min():.4f}" if n_total else "0", f"{finite.max():.4f}" if n_total else "0",
           f"{finite.mean():.4f}" if n_total else "0",
           str(int((finite < 0).sum())), str(int((finite > 0).sum())), str(int((finite == 0).sum())),
           str(int(np.isnan(arr).sum())), str(n_total),
           "1",   # #Channels: RNA-seq is single channel
           "1" if logged else "0",   # logged
           "0",   # zerosAreMVs
           "NA"]  # MVcutoff
    with open(path, "w") as out:
        out.write("\t".join(INFO_HEADER) + "\n")
        out.write("\t".join(clean(x) for x in row) + "\n")


# ---------------------------------------------------------------- main

def default_id(path):
    base = os.path.basename(path)
    m = re.match(r"^(GSE\d+(?:GPL\d+)?(?:_set[A-Za-z0-9]+)?)", base)
    if m:
        return m.group(1)
    return re.split(r"[._]", base)[0]


def main(argv=None):
    p = argparse.ArgumentParser(
        prog="rnaseq_counts2pcl.py",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        description=__doc__,
        epilog="""Examples:
  # NCBI-computed GEO counts (Entrez GeneIDs) with GEO metadata
  rnaseq_counts2pcl.py --map hsa.map --metadata GSE164073_series_matrix.txt.gz \\
      --out-dir out GSE164073_raw_counts_GRCh38.p13_NCBI.tsv.gz

  # featureCounts output for yeast, no ID mapping
  rnaseq_counts2pcl.py --id GSE999 --no-map --organism "Saccharomyces cerevisiae" counts.txt

  # one HTSeq-count file per sample
  rnaseq_counts2pcl.py --id MYSTUDY --map sce.map s1.counts s2.counts s3.counts
""")
    p.add_argument("counts", nargs="+", help="count matrix (tsv/csv, optionally .gz), featureCounts output, "
                   "or several single-sample HTSeq-count files")
    p.add_argument("--id", help="dataset ID used as the output file prefix and info DatasetID "
                   "(default: GSE accession or prefix of the first input file name); must not contain '.'")
    p.add_argument("--out-dir", default=".", help="output directory (default: .)")
    p.add_argument("--gene-col", help="name of the gene ID column (default: first column)")
    p.add_argument("--input-type", choices=["auto", "counts", "abundance", "log"], default="auto",
                   help="counts = raw read counts; abundance = TPM/FPKM/RPKM (no library normalization); "
                   "log = already log-scale (written as-is). Default: auto-detect")
    p.add_argument("--strip-version", choices=["auto", "yes", "no"], default="auto",
                   help="strip Ensembl version suffixes from IDs (default: auto)")
    p.add_argument("--strip-suffix", choices=["auto", "yes", "no"], default="auto",
                   help="strip transcript-type suffixes such as _mRNA from IDs (default: auto)")
    mg = p.add_mutually_exclusive_group()
    mg.add_argument("--map", help="SPELL .map file (ALIAS<tab>STD1|STD2...) e.g. from parseEntrezGeneInfo")
    mg.add_argument("--no-map", action="store_true", help="do not map gene IDs")
    p.add_argument("--keep-ambiguous", action="store_true",
                   help="assign IDs that map to several genes to each of them (default: drop them)")
    p.add_argument("--norm", choices=["tmm", "uq", "cpm"], default="tmm",
                   help="library-size normalization for counts (default: tmm)")
    p.add_argument("--min-cpm", type=float, default=1.0,
                   help="expression filter threshold in CPM (TPM/FPKM for abundance input; default: 1)")
    p.add_argument("--min-samples", type=int, default=3,
                   help="a gene must pass --min-cpm in at least this many samples "
                   "(default: 3, or all samples if fewer)")
    p.add_argument("--prior-count", type=float, default=1.0, help="pseudocount added before log2 (default: 1)")
    p.add_argument("--no-log", action="store_true",
                   help="write linear (not log2-transformed) normalized values; the .info file then has logged=0")
    p.add_argument("--min-total-samples", type=int, default=3,
                   help="refuse datasets with fewer samples than this (default: 3, as in MissingValues)")
    p.add_argument("--metadata", help="GEO series_matrix or family.soft file for title, PubMed ID, organism, "
                   "and sample titles")
    p.add_argument("--sample-map", help="two-column file COLUMN<tab>TITLE giving display names for samples "
                   "(applied after --metadata sample titles)")
    p.add_argument("--no-rename", action="store_true", help="keep the original column names")
    p.add_argument("--organism", help="organism name for the info file (overrides metadata)")
    p.add_argument("--title", help="dataset title (overrides metadata)")
    p.add_argument("--pmid", help="PubMed ID (overrides metadata)")
    p.add_argument("--platform", help="platform ID (overrides metadata)")
    p.add_argument("--warn-lib-size", type=float, default=1e5,
                   help="warn about samples with fewer assigned reads than this (default: 100000)")
    p.add_argument("--keep-counts", action="store_true",
                   help="also write {ID}.filtered_counts.tsv (mapped, filtered raw counts)")
    p.add_argument("-v", "--verbose", action="store_true")
    p.add_argument("--version", action="version", version=f"%(prog)s {VERSION}")
    a = p.parse_args(argv)
    v = a.verbose

    for f in a.counts:
        if not os.path.isfile(f):
            die(f"input file not found: {f}")
    dsid = a.id or default_id(a.counts[0])
    if "." in dsid or not dsid:
        die(f"invalid dataset ID '{dsid}': SPELL tools use the text before the first '.' as the ID")
    os.makedirs(a.out_dir, exist_ok=True)

    df = read_counts(a.counts, a.gene_col, v)
    df = strip_versions(df, a.strip_version, v)
    df = strip_suffixes(df, a.strip_suffix, v)
    if not a.no_rename:
        df.columns = clean_sample_names(df.columns)
    if df.index.duplicated().any():
        n = df.index.duplicated().sum()
        log(f"summing {n} duplicated gene ID rows", v)
        df = df.groupby(level=0, sort=False).sum(min_count=1)
    log(f"read {df.shape[0]} genes x {df.shape[1]} samples", v)

    if df.shape[1] < a.min_total_samples:
        die(f"{df.shape[1]} samples < --min-total-samples {a.min_total_samples}", code=2)

    itype = a.input_type if a.input_type != "auto" else detect_input_type(df)
    log(f"input type: {itype}", v)

    if itype in ("counts", "abundance"):
        nan_rows = df.isna().any(axis=1)
        if nan_rows.any():
            log(f"dropping {nan_rows.sum()} genes with missing values", True)
            df = df[~nan_rows]
        if (df.to_numpy() < 0).any():
            die("negative values in count/abundance data; use --input-type log if data are log-scale")

    # Map gene IDs (on raw counts, so that collapsed genes are summed before normalization)
    if a.map:
        if not os.path.isfile(a.map):
            die(f"map file not found: {a.map}")
        alias, targets = load_map(a.map)
        if itype == "log":
            # summing is wrong on log scale: average instead, as MeanGenesThatAgree would
            mapped = map_ids(np.power(2.0, df.astype(float)), alias, targets, a.keep_ambiguous, v)
            n_per = map_ids(df.notna().astype(float), alias, targets, a.keep_ambiguous, False)
            df = np.log2(mapped / n_per.replace(0, np.nan))
        else:
            df = map_ids(df, alias, targets, a.keep_ambiguous, v)

    # Filter, normalize, log-transform
    min_samples = min(a.min_samples, df.shape[1])
    if itype == "counts":
        lib = df.sum(axis=0)
        zero_lib = lib[lib == 0]
        if len(zero_lib):
            die("samples with zero total counts: " + ", ".join(map(str, zero_lib.index)), code=2)
        keep = (cpm(df, lib) >= a.min_cpm).sum(axis=1) >= min_samples
        filt = df[keep]
        factors = calc_norm_factors(filt, a.norm)
        eff_lib = filt.sum(axis=0) * factors
        for s, l, f in zip(filt.columns, filt.sum(axis=0), factors):
            log(f"  {s}: library size {int(l)}, norm factor {f:.4f}", v)
            if l < a.warn_lib_size:
                log(f"  WARNING: {s} has only {int(l)} assigned reads", True)
        norm_cpm = cpm(filt, eff_lib)
        value_type = {"tmm": "TMM-normalized CPM", "uq": "upper-quartile-normalized CPM",
                      "cpm": "CPM"}[a.norm]
        if a.no_log:
            out = norm_cpm
            value_type += " (linear)"
        else:
            out = np.log2(norm_cpm + a.prior_count)
            value_type = "log2 " + value_type
    elif itype == "abundance":
        keep = (df >= a.min_cpm).sum(axis=1) >= min_samples
        filt = df[keep]
        if a.no_log:
            out = filt.copy()
            value_type = "abundance (TPM/FPKM, linear)"
        else:
            out = np.log2(filt + a.prior_count)
            value_type = "log2 abundance (TPM/FPKM)"
    else:
        if a.no_log:
            die("--no-log cannot be used with log-scale input (--input-type log)")
        keep = df.notna().sum(axis=1) >= min_samples
        filt = df[keep]
        out = df[keep]
        value_type = "log-scale expression (as supplied)"
    log(f"expression filter: kept {int(keep.sum())} of {len(keep)} genes "
        f"(>= {a.min_cpm} in >= {min_samples} samples)", v)

    # Constant rows have undefined correlation in SPELL
    sd = out.std(axis=1, skipna=True)
    flat = ~(sd > 1e-8)
    if flat.any():
        log(f"dropping {int(flat.sum())} genes with zero variance", v)
        out = out[~flat]
        filt = filt.loc[out.index]
    if out.shape[0] == 0:
        die("no genes left after filtering", code=2)

    # Metadata
    meta = {"title": "", "summary": "", "pmid": "", "organism": "", "platform": "",
            "date": "", "samples": {}}
    if a.metadata:
        if not os.path.isfile(a.metadata):
            die(f"metadata file not found: {a.metadata}")
        meta.update(parse_geo_metadata(a.metadata))
    for k in ("organism", "title", "pmid", "platform"):
        if getattr(a, k):
            meta[k] = getattr(a, k)
    if not meta["platform"]:
        meta["platform"] = "RNA-seq"
    if a.sample_map:
        if not os.path.isfile(a.sample_map):
            die(f"sample map file not found: {a.sample_map}")
        meta["samples"].update(load_sample_map(a.sample_map))
    if not a.no_rename:
        out.columns = rename_samples(out.columns, meta["samples"])

    pcl = os.path.join(a.out_dir, f"{dsid}.final.pcl")
    info = os.path.join(a.out_dir, f"{dsid}.info")
    write_pcl(out, pcl)
    write_info(info, os.path.basename(a.counts[0]), dsid, meta, value_type, out, logged=not a.no_log)
    if a.keep_counts:
        filt.to_csv(os.path.join(a.out_dir, f"{dsid}.filtered_counts.tsv"), sep="\t")
    log(f"wrote {pcl} ({out.shape[0]} genes x {out.shape[1]} samples) and {info}", True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
