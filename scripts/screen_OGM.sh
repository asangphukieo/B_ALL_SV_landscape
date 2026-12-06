#!/usr/bin/env bash
# ------------------------------------------------------------------------------------------------
# screen_OGM.sh - COSMIC cancer genes hit by optical genome mapping SVs (Supplementary Table S6)
#
# Input   Bionano Solve 3.8.1 Rare Variant Pipeline VCF (*_OGM_pass.vcf), one VCF per sample
# Calls   FILTER = PASS only
# CNV     CNV segments (ID starting with "CNV", or BNGTYPE gain/loss) are excluded from the SV table
# BND     mates are de-duplicated: a BND whose INFO/MATEID was already seen is skipped
#         (note: Bionano writes inversion breakpoints as SVTYPE=BND, so the BND row includes them)
# Gene    INFO/OVERLAPGENES only (NEARGENE is not used)
# Genes   COSMIC Cancer Gene Census v102 (758 genes)
# SV types reported: BND, DEL, DUP, INS, INV
#
# Usage:  bash screen_OGM.sh samples.tsv cgc_genes.txt [previous_long.csv] [outdir]
#   samples.tsv        tab-separated: <sample label> <TAB> <path to *_OGM_pass.vcf>
#   cgc_genes.txt      one gene symbol per line (first column used)
#   previous_long.csv  optional, columns sample,sv_type,gene -> writes a concordance table
# Needs only bash, awk, sort, grep.
# ------------------------------------------------------------------------------------------------
set -euo pipefail
SAMPLES=${1:?samples.tsv}; CGC=${2:?cgc_v102_user_list_758.txt}; PREV=${3:-}; OUT=${4:-S6_reproduced}
mkdir -p "$OUT/per_sample"
tr -d '\r' < "$CGC" | awk 'NF{print $1}' | sort -u > "$OUT/cgc_v102_genes.txt"
echo "CGC genes: $(wc -l < "$OUT/cgc_v102_genes.txt")"

while IFS=$'\t' read -r SAMPLE VCF; do
  [[ -z "${SAMPLE:-}" || "$SAMPLE" == \#* ]] && continue
  echo "[$SAMPLE] $VCF"
  # 1) PASS, no CNV, BND mate de-dup -> "SVTYPE <TAB> gene" for every gene in OVERLAPGENES
  grep -a -v '^#' "$VCF" | awk -F'\t' '
    BEGIN{OFS="\t"}
    $7!="PASS"{next}
    {
      n=split($8,kv,";"); type=""; mate=""; bng=""; ov="";
      for(i=1;i<=n;i++){
        if(kv[i] ~ /^SVTYPE=/)        type=substr(kv[i],8);
        else if(kv[i] ~ /^MATEID=/)   mate=substr(kv[i],8);
        else if(kv[i] ~ /^BNGTYPE=/)  bng=substr(kv[i],9);
        else if(kv[i] ~ /^OVERLAPGENES=/) ov=substr(kv[i],14);
      }
      if($3 ~ /^CNV/ || bng=="gain" || bng=="loss") { ncnv++; next }     # CNV segments
      if(type=="BND"){ if(mate!="" && (mate in seen)) next; seen[$3]=1 }  # keep one record per BND pair
      if(type!="BND" && type!="DEL" && type!="DUP" && type!="INS" && type!="INV") next;
      if(ov=="") next;
      m=split(ov,g,",");
      for(j=1;j<=m;j++) if(g[j]!="") print type,g[j];
    }' | sort -u > "$OUT/per_sample/$SAMPLE.all_overlap_genes.tsv"
  # 2) keep COSMIC CGC v102 genes
  awk -F'\t' 'NR==FNR{c[$1]=1;next} ($2 in c)' "$OUT/cgc_v102_genes.txt" "$OUT/per_sample/$SAMPLE.all_overlap_genes.tsv" \
    | sort -k1,1 -k2,2 > "$OUT/per_sample/$SAMPLE.cgc_genes_by_type.tsv"
done < "$SAMPLES"

# 3) long and wide tables, number of distinct cancer genes per sample
echo "sample,sv_type,gene" > "$OUT/S6_reproduced_long.csv"
while IFS=$'\t' read -r SAMPLE VCF; do
  [[ -z "${SAMPLE:-}" || "$SAMPLE" == \#* ]] && continue
  awk -F'\t' -v s="$SAMPLE" '{print s","$1","$2}' "$OUT/per_sample/$SAMPLE.cgc_genes_by_type.tsv"
done < "$SAMPLES" >> "$OUT/S6_reproduced_long.csv"

cut -f1 "$SAMPLES" | grep -v '^#' | grep -v '^$' > "$OUT/sample_order.txt"
awk -F',' -v ORD="$OUT/sample_order.txt" '
  BEGIN{ while((getline l < ORD)>0) order[++no]=l }
  NR>1{ k=$2 SUBSEP $1; g[k]=(k in g)?g[k] "; " $3:$3; if(!(($1 SUBSEP $3) in u)){u[$1 SUBSEP $3]=1; un[$1]++} }
  END{ split("BND DEL DUP INS INV",T," ");
       printf "SV_type"; for(i=1;i<=no;i++) printf "\t%s",order[i]; printf "\n";
       for(a=1;a<=5;a++){ printf "%s",T[a]; for(i=1;i<=no;i++){k=T[a] SUBSEP order[i]; printf "\t%s",(k in g)?g[k]:"None Detected"} printf "\n" }
       printf "SV-associated genes (n)"; for(i=1;i<=no;i++) printf "\t%d",un[order[i]]+0; printf "\n" }' \
  "$OUT/S6_reproduced_long.csv" > "$OUT/S6_reproduced_wide.tsv"
echo "wrote $OUT/S6_reproduced_wide.tsv and $OUT/S6_reproduced_long.csv"

