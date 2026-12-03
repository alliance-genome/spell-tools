#!/bin/bash
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Saccharomyces Genome Database (SGD). See LICENSE.
# selftest.sh: check that the SPELL-tools container works. Uses only made-up data that
# the script generates itself, so it needs no downloads and no other files.
#
# Run (from any folder):   docker/spell-docker /spell-tools/docker/selftest.sh
#
#   1. tools: java, javac, ruby, python3 + numpy/pandas, KNNImputer, Distancer, Dat2Dab
#      (and salmon/fasterq-dump if the image was built with WITH_SALMON=1)
#   2. KNNImputer fills in missing values in a small PCL file
#   3. microarray pipeline (bin/pipeline, with KNNImputer) on two made-up GEO series:
#      a two-channel log-ratio series and a single-channel linear-intensity series,
#      with missing values, mostly-missing genes and genes measured by two probes
#   4. RNA-seq (bin/rnaseq_counts2pcl.py) on a made-up count table with one gene
#      induced 8-fold
#
# Work files go to $SELFTEST_OUT (default /tmp/spell-selftest, which disappears with
# the container). To keep them, e.g. after a failure:
#   docker/spell-docker env SELFTEST_OUT=/work/spell-selftest /spell-tools/docker/selftest.sh
# The SPELL-tools code is copied to the work folder first, so nothing is written into
# the checkout.

set -u
TOOLS=${SPELL_TOOLS:-/spell-tools}
W=${SELFTEST_OUT:-/tmp/spell-selftest}
FAIL=0

pass() { echo "  PASS  $*"; }
fail() { echo "  FAIL  $*"; FAIL=1; }

rm -rf "$W" && mkdir -p "$W" || { echo "cannot create $W" >&2; exit 1; }
[ -r "$TOOLS/bin/pipeline" ] || { echo "SPELL-tools not found at $TOOLS" >&2; exit 1; }
mkdir -p "$W/tools"
(cd "$TOOLS" && tar -c --exclude=.git --exclude=__pycache__ --exclude='*.class' bin edu) | tar -x -C "$W/tools"

echo "== 1. Tools"
java -version 2>&1 | grep -v JAVA_TOOL_OPTIONS | head -1 | sed 's/^/        /'
javac -version > /dev/null 2>&1 && pass "javac $(javac -version 2>&1 | tail -1)" || fail "javac missing"
ruby -v > /dev/null 2>&1 && pass "$(ruby -v | cut -d' ' -f1-2)" || fail "ruby missing"
if python3 -c "import numpy, pandas" 2> /dev/null ; then
  pass "python3 $(python3 -V 2>&1 | cut -d' ' -f2), $(python3 -c 'import numpy, pandas; print("numpy", numpy.__version__, "pandas", pandas.__version__)')"
else
  fail "python3 with numpy and pandas"
fi
for t in KNNImputer Distancer Dat2Dab ; do
  p=$(command -v $t) && pass "$t at $p" || fail "$t not on PATH"
done
for t in salmon fasterq-dump ; do
  if command -v $t > /dev/null ; then pass "$t at $(command -v $t) (optional)" ; else echo "  ----  $t not installed (optional; build with WITH_SALMON=1)" ; fi
done

echo "== 2. KNNImputer on a small PCL with missing values"
python3 - "$W/knn_in.pcl" <<'EOF'
import sys, random
random.seed(0)
base = [random.gauss(0, 1) for _ in range(8)]
with open(sys.argv[1], "w") as f:
    f.write("YORF\tNAME\tGWEIGHT\t" + "\t".join("c%d" % j for j in range(8)) + "\n")
    f.write("EWEIGHT\t\t\t" + "\t".join("1" for _ in range(8)) + "\n")
    for i in range(60):
        g = "G%03d" % i
        vals = ["%.3f" % (b * (1 + i % 3) + random.gauss(0, 0.1)) for b in base]
        if i % 10 == 0:
            vals[i % 8] = ""          # 6 genes with one missing value each
        f.write("%s\t%s\t1\t%s\n" % (g, g, "\t".join(vals)))
EOF
if KNNImputer -i "$W/knn_in.pcl" -o "$W/knn_out.pcl" -k 10 -m 0.7 -d euclidean > "$W/knn.log" 2>&1 ; then
  # gene rows: skip the header and the EWEIGHT row (recent Sleipnir does not write one)
  rows=$(tail -n +2 "$W/knn_out.pcl" | awk -F'\t' '$1!="EWEIGHT" && $1!=""' | wc -l)
  missing=$(tail -n +2 "$W/knn_out.pcl" | awk -F'\t' '$1!="EWEIGHT" {for(i=4;i<=NF;i++) if($i=="") n++} END{print n+0}')
  [ "$rows" -eq 60 ] && [ "$missing" -eq 0 ] && pass "60 genes, 0 missing values after imputation" \
    || fail "after imputation: $rows genes, $missing missing values (see $W/knn.log)"
else
  fail "KNNImputer exited with an error: $(tail -3 "$W/knn.log")"
fi

echo "== 3. Microarray pipeline with KNNImputer (made-up GEO series)"
mkdir -p "$W/ma/in"
python3 - "$W/ma" <<'EOF'
# Two made-up GEO series in SOFT format, 300 genes (GENE0001..GENE0300) on 320 probes:
#   GSE900001  two-channel log2 ratios (max < 100, so the pipeline treats them as logged)
#   GSE900002  single-channel linear intensities (max > 100: logged, imputed, then
#              un-logged by runKnnImpute.rb and log2-transformed by collectFinalData.rb)
# In both: probes 301-320 measure GENE0001..GENE0020 a second time under alias names
# (ALIAS0001..ALIAS0020, mapped to GENE0001..GENE0020 by genes.map), so after mapping
# those genes have two agreeing rows for MeanGenesThatAgree to average;
# GENE0050-GENE0052 are missing in 6 of 8 samples (removed by MissingValues);
# GENE0100, 0110, ..., 0190 have one missing value each (imputed by KNNImputer).
import gzip, math, os, random, sys
out = sys.argv[1]
random.seed(1)
NS = 8
patterns = [[math.sin(j + k) * 1.5 for j in range(NS)] for k in range(5)]
genes = ["GENE%04d" % i for i in range(1, 301)]
level = {g: random.gauss(0, 0.3) for g in genes}
amp = {g: random.uniform(0.5, 2.0) for g in genes}
pat = {g: patterns[i % 5] for i, g in enumerate(genes)}
probes = [(str(i), g, g) for i, g in enumerate(genes, 1)] + \
         [(str(300 + i), "ALIAS%04d" % i, genes[i - 1]) for i in range(1, 21)]

def value(g, j, linear):
    v = level[g] + amp[g] * pat[g][j] + random.gauss(0, 0.15)
    return 2 ** (9 + v) if linear else v

with open(os.path.join(out, "genes.map"), "w") as fh:
    fh.writelines("%s\t%s\n" % (g, g) for g in genes)
    fh.writelines("ALIAS%04d\t%s\n" % (i, genes[i - 1]) for i in range(1, 21))

for gse, nch, linear in (("GSE900001", 2, False), ("GSE900002", 1, True)):
    L = ["^SERIES = " + gse, "!Series_title = SPELL-tools selftest series (made-up data)",
         "!Series_geo_accession = " + gse, "!Series_pubmed_id = 1",
         "!Series_summary = Synthetic data generated by docker/selftest.sh",
         "!Series_platform_id = GPL900000", "!Series_last_update_date = Jan 01 2026",
         "^PLATFORM = GPL900000", "!Platform_title = selftest platform",
         "!Platform_organism = Saccharomyces cerevisiae",
         "!Platform_data_row_count = %d" % len(probes),
         "!platform_table_begin", "ID\tORF\tSPOT_ID"]
    L += ["%s\t%s\t%s" % (p, name, name) for p, name, g in probes]
    L += ["!platform_table_end"]
    for j in range(NS):
        L += ["^SAMPLE = GSM9%05d%d" % (j, nch), "!Sample_title = sample %d" % (j + 1),
              "!Sample_channel_count = %d" % nch, "!Sample_organism_ch1 = Saccharomyces cerevisiae",
              "!Sample_platform_id = GPL900000", "!sample_table_begin", "ID_REF\tVALUE"]
        for p, name, g in probes:
            n = int(g[4:])
            missing = (50 <= n <= 52 and j < 6) or (100 <= n < 200 and n % 10 == 0 and j == n // 10 % NS and int(p) <= 300)
            L.append("%s\t%s" % (p, "" if missing else "%.4f" % value(g, j, linear)))
        L.append("!sample_table_end")
    with gzip.open(os.path.join(out, "in", gse + "_family.soft.gz"), "wt") as fh:
        fh.write("\n".join(L) + "\n")
EOF
if bash "$W/tools/bin/pipeline" --keep --in "$W/ma/in" --out "$W/ma/out" --map "$W/ma/genes.map" GSE900001 GSE900002 > "$W/ma.log" 2>&1 ; then :; fi
for gse in GSE900001 GSE900002 ; do
  f="$W/ma/out/$gse.final.pcl"
  if [ ! -s "$f" ] ; then fail "$gse: pipeline produced no final.pcl (see $W/ma.log)" ; continue ; fi
  python3 - "$f" "$W/ma/out/$gse.averaged.pcl.err" "$gse" "$W/ma/out/$gse.mv.pcl" <<'EOF' && pass "$gse: 297 genes, values as expected, missing values imputed, mostly-missing genes removed, 20 two-probe genes averaged" || fail "$gse: unexpected result (files in $W/ma/out, log in $W/ma.log)"
import sys, math
f, err, gse, mvf = sys.argv[1:5]
L = [l.rstrip("\n").split("\t") for l in open(f)]
problems = []
if L[0][:3] != ["YORF", "NAME", "GWEIGHT"] and L[0][2] != "GWEIGHT": problems.append("header %r" % L[0][:3])
if L[1][0] != "EWEIGHT": problems.append("line 2 is not EWEIGHT")
rows = {r[0]: r[3:] for r in L[2:] if r and r[0]}
vals = [x for v in rows.values() for x in v]
bad = [x for x in vals if x in ("", "NA", "NaN", "nan")]
nums = [float(x) for x in vals if x not in ("", "NA", "NaN", "nan")]
if len(rows) != 297: problems.append("%d genes (expected 297)" % len(rows))
if bad: problems.append("%d missing values left" % len(bad))
if any(g in rows for g in ("GENE0050", "GENE0051", "GENE0052")): problems.append("mostly-missing genes not removed")
if not all(len(v) == 8 for v in rows.values()): problems.append("rows without 8 values")
e = open(err, errors="replace").read()
if e.count("AVERAGED") != 20: problems.append("%d genes averaged from 2 probes (expected 20); %d did not agree" % (e.count("AVERAGED"), e.count("did not agree")))
if gse == "GSE900002" and nums and not (0 < min(nums) and max(nums) < 25):
    problems.append("values not on a log2 scale (%.2f to %.2f)" % (min(nums), max(nums)))
# Values of complete, single-probe genes must come through unchanged (GSE900001) or as
# log2 of the input (GSE900002). The first gene row is checked too: it is the one a
# missing EWEIGHT row from KNNImputer used to leave unconverted.
mv = {r[0]: r[3:] for r in (l.rstrip("\n").split("\t") for l in open(mvf)) if r[0] not in ("ID_REF", "YORF", "EWEIGHT")}
worst, checked = 0.0, 0
for g, v in mv.items():
    if g not in rows or not g.startswith("GENE") or int(g[4:]) <= 20 or "" in v or len(v) < 8:
        continue
    exp = [float(x) if gse == "GSE900001" else math.log2(float(x)) for x in v]
    got = [float(x) for x in rows[g]]
    worst = max(worst, max(abs(a - b) for a, b in zip(exp, got))); checked += 1
if checked < 250: problems.append("only %d genes could be compared with the input" % checked)
if worst > 0.01: problems.append("values differ from the input by up to %.3g" % worst)
for p in problems: print("        " + p)
sys.exit(1 if problems else 0)
EOF
done

echo "== 4. RNA-seq: rnaseq_counts2pcl.py on a made-up count table"
python3 - "$W/rs_counts.tsv" <<'EOF'
import sys, random
random.seed(2)
import numpy as np
rng = np.random.default_rng(2)
mu = rng.lognormal(4, 1.5, 3000)
cols = ["ctrl1", "ctrl2", "ctrl3", "treat1", "treat2", "treat3"]
depth = [1.0, 1.6, 0.7, 1.2, 0.9, 1.4]
with open(sys.argv[1], "w") as f:
    f.write("gene_id\t" + "\t".join(cols) + "\n")
    for i, m in enumerate(mu):
        row = []
        for j, d in enumerate(depth):
            lam = m * d * (8 if (i == 0 and j >= 3) else 1)   # GENE00001: 8-fold up in treat
            row.append(str(rng.poisson(lam)))
        f.write("GENE%05d\t%s\n" % (i + 1, "\t".join(row)))
EOF
C2P="$W/tools/bin/rnaseq_counts2pcl.py"
if [ ! -r "$C2P" ] ; then
  fail "bin/rnaseq_counts2pcl.py not in this checkout"
elif python3 "$C2P" --id SELFTEST1 --no-map --organism "test organism" --out-dir "$W/rs" "$W/rs_counts.tsv" > "$W/rs.log" 2>&1 ; then
  python3 - "$W/rs/SELFTEST1.final.pcl" "$W/rs/SELFTEST1.info" <<'EOF' && pass "PCL format, log2 values, 8-fold induced gene measured as log2 fold change ~3" || fail "unexpected RNA-seq result (files in $W/rs)"
import sys
L = [l.rstrip("\n").split("\t") for l in open(sys.argv[1])]
info = [l.rstrip("\n").split("\t") for l in open(sys.argv[2])]
problems = []
if L[0][:3] != ["YORF", "NAME", "GWEIGHT"]: problems.append("header %r" % L[0][:3])
if L[1][0] != "EWEIGHT": problems.append("line 2 is not EWEIGHT")
rows = {r[0]: [float(x) for x in r[3:]] for r in L[2:]}
if len(rows) < 2500: problems.append("only %d genes kept" % len(rows))
g = rows.get("GENE00001")
if g is None: problems.append("induced gene missing")
else:
    fc = sum(g[3:]) / 3 - sum(g[:3]) / 3
    print("        GENE00001 log2 fold change: %.2f" % fc)
    if not 2.6 < fc < 3.4: problems.append("fold change %.2f, expected ~3" % fc)
d = dict(zip(info[0], info[1]))
if d.get("logged") != "1": problems.append("info logged=%s" % d.get("logged"))
for p in problems: print("        " + p)
sys.exit(1 if problems else 0)
EOF
else
  fail "rnaseq_counts2pcl.py failed: $(tail -2 "$W/rs.log")"
fi

echo
if [ $FAIL = 0 ] ; then
  echo "selftest: all checks passed"
else
  echo "selftest: some checks FAILED (work files in $W)"
fi
exit $FAIL
