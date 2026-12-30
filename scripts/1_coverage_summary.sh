#!/bin/bash
set -euo pipefail
# ========================
# Per-sample + per-gene coverage from the mosdepth outputs 1_alignment.smk already wrote
# (ported from 00-pmbb/somatic/scripts/0c_coverage_pilot.sh; no mosdepth rerun)
#
#   bash scripts/1_coverage_summary.sh input/cases_batch.tsv qc/coverage [thresholds]
#
# manifest: sample<TAB>bam<TAB>batch (cases tsv + batch col); mosdepth prefix derived from the bam:
#   alignment/X/X_LB.bam -> alignment/X/mosdepth/X_LB   (so renamed samples still find old dirs)
# targets BED col 4 = comma-joined "GENE.exon.id" names -> gene = text before the first "."
# ========================

MANIFEST="${1:?usage: $0 <sample\tbam\tbatch tsv> <outdir>}"
OUTDIR="${2:?outdir}"
THRESHOLDS="${3:-100,500,1000,1500,2000,2500}"

mkdir -p "$OUTDIR"
IFS=',' read -r -a TH <<< "$THRESHOLDS"
th_cols=$(printf "pct_ge_%sx\t" "${TH[@]}"); th_cols=${th_cols%$'\t'}

SUMMARY="$OUTDIR/all_samples.summary.tsv"
PER_GENE="$OUTDIR/all_samples.per_gene.tsv"
printf "sample\tbatch\tmean_depth\tmedian_depth\t%s\n" "$th_cols" > "$SUMMARY"
printf "sample\tbatch\tgene\ttarget_bp\tmean_depth\t%s\n" "$th_cols" > "$PER_GENE"

n=0
while IFS=$'\t' read -r SAMPLE BAM BATCH; do
  [[ -z "${SAMPLE:-}" || "$SAMPLE" == \#* ]] && continue
  BATCH="${BATCH:-NA}"
  PREFIX="$(dirname "$BAM")/mosdepth/$(basename "$BAM" .bam)"
  for f in "$PREFIX.mosdepth.summary.txt" "$PREFIX.mosdepth.region.dist.txt" "$PREFIX.regions.bed.gz" "$PREFIX.thresholds.bed.gz"; do
    [[ -s "$f" ]] || { echo "ERROR: $SAMPLE missing $f" >&2; exit 1; }
  done

  # ---- per sample ----
  # mean: summary total_region row; median + % >= Nx: region.dist cumulative fractions
  md=$(awk '$1 == "total_region" {print $4}' "$PREFIX.mosdepth.summary.txt")
  med=$(awk '$1 == "total" && $3 >= 0.5 {print $2; exit}' "$PREFIX.mosdepth.region.dist.txt")
  pct=$(awk -v th="$THRESHOLDS" '$1 == "total" {d[$2] = $3} END {
    n = split(th, a, ",")
    for (i = 1; i <= n; i++) printf "%s%.2f", (i > 1 ? "\t" : ""), (a[i] in d ? d[a[i]] * 100 : 0)
  }' "$PREFIX.mosdepth.region.dist.txt")
  printf "%s\t%s\t%s\t%s\t%s\n" "$SAMPLE" "$BATCH" "${md:-NA}" "${med:-NA}" "$pct" >> "$SUMMARY"

  # ---- per gene: bp-weighted mean depth + % bp >= each threshold ----
  awk -F'\t' -v OFS='\t' -v n="${#TH[@]}" -v s="$SAMPLE" -v b="$BATCH" '
    FNR == 1 { f++ }
    /^#/ { next }
    f == 1 { md[$1 ":" $2] = $NF; next }                       # regions.bed.gz: mean depth per region
    {                                                          # thresholds.bed.gz: bp >= each threshold
      k = $1 ":" $2; len = $3 - $2; m = split($4, names, ",")
      split("", seen)
      for (j = 1; j <= m; j++) {
        g = names[j]; sub(/\..*/, "", g)
        if (g in seen) continue; seen[g]                       # merged neighbours of one gene: count once
        bp[g] += len; dsum[g] += len * md[k]
        for (i = 1; i <= n; i++) c[g, i] += $(4 + i)
      }
    }
    END {
      for (g in bp) {
        line = s OFS b OFS g OFS bp[g] OFS sprintf("%.2f", dsum[g] / bp[g])
        for (i = 1; i <= n; i++) line = line OFS sprintf("%.2f", 100 * c[g, i] / bp[g])
        print line
      }
    }' <(gzip -dc "$PREFIX.regions.bed.gz") <(gzip -dc "$PREFIX.thresholds.bed.gz") | sort -k3,3 >> "$PER_GENE"
  n=$((n + 1))
done < "$MANIFEST"

echo "$n samples -> $SUMMARY, $PER_GENE ($(($(wc -l < "$PER_GENE") - 1)) sample x gene rows)"
