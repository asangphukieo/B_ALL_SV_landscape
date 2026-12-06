#!/usr/bin/env bash
# ------------------------------------------------------------------------------------------------
# screen_ONT.sh - COSMIC cancer genes hit by ONT structural variants (Supplementary Table S5)
#
# Input   Sniffles2 SV calls annotated with SnpEff (*.sniffles2.ann.vcf), one VCF per sample
# Calls   FILTER = PASS ; QUAL >= 20 ; INFO/SUPPORT >= 2 ; not IMPRECISE
# Size    DEL / DUP / INS / INV : 1,000 <= |SVLEN| <= 100,000 bp ; BND : no size limit
# Gene    only the FIRST SnpEff ANN entry of a call is used; gene name = ANN field 4 ('A&B' -> two genes)
# BND     the first ANN entry must have the effect 'transcript_ablation'
# Genes   COSMIC Cancer Gene Census v102 (758 genes)
# Output  each gene is listed once per sample, under the type of the first call in VCF order;
#         BND genes are added last, so a gene already found as DEL/DUP/INS/INV is not repeated under BND
#
# Usage:  bash screen_ONT.sh samples.tsv cgc_genes.txt [previous_long.csv] [outdir]
#   samples.tsv        tab-separated: <sample label> <TAB> <path to *.sniffles2.ann.vcf>
#   cgc_genes.txt      one gene symbol per line (first column used)
#   previous_long.csv  optional, columns sample,sv_type,gene -> writes a concordance table
# Needs only bash, awk, sort, grep.
# ------------------------------------------------------------------------------------------------
set -euo pipefail
SAMPLES=${1:?samples.tsv}; COSMIC=${2:?cancer_cosmic.txt}; PREV=${3:-}; OUT=${4:-S5_original_reproduced}
QUAL_MIN=20; SUPPORT_MIN=2; SVLEN_MIN=1000; SVLEN_MAX=100000
mkdir -p "$OUT/per_sample"
tr -d '\r' < "$COSMIC" | awk 'NF{print $1}' | sort -u > "$OUT/cgc_v102_genes.txt"
echo "CGC genes: $(wc -l < "$OUT/cgc_v102_genes.txt")"

while IFS=$'\t' read -r SAMPLE VCF; do
  [[ -z "${SAMPLE:-}" || "$SAMPLE" == \#* ]] && continue
  echo "[$SAMPLE] $VCF"
  grep -a -v '^#' "$VCF" | awk -F'\t' -v cgcf="$OUT/cgc_v102_genes.txt" -v q="$QUAL_MIN" -v s="$SUPPORT_MIN" -v lo="$SVLEN_MIN" -v hi="$SVLEN_MAX" '
    BEGIN{OFS="\t"; while((getline l < cgcf)>0) c[l]=1}
    $7!="PASS" || $6+0<q {next}
    {
      n=split($8,kv,";"); type=""; sup=0; len=0; imp=0; ann="";
      for(i=1;i<=n;i++){
        if(kv[i]=="IMPRECISE") imp=1;
        else if(kv[i] ~ /^SVTYPE=/)  type=substr(kv[i],8);
        else if(kv[i] ~ /^SUPPORT=/) sup=substr(kv[i],9)+0;
        else if(kv[i] ~ /^SVLEN=/)   len=substr(kv[i],7)+0;
        else if(kv[i] ~ /^ANN=/)     ann=substr(kv[i],5);
      }
      if(imp || sup<s || ann=="") next;
      if(len<0) len=-len;
      split(ann,a,",");                       # first ANN entry only
      split(a[1],f,"|");                      # f[2]=effect f[3]=impact f[4]=gene name(s)
      if(f[4]=="") next;
      if(type=="BND"){
        if(index(f[2],"transcript_ablation")==0) next;
        m=split(f[4],gg,"&"); for(k=1;k<=m;k++) if(gg[k] in c) bnd[++nb]=gg[k];
        next
      }
      if(type!="DEL" && type!="DUP" && type!="INS" && type!="INV") next;
      if(len<lo || len>hi) next;
      m=split(f[4],gg,"&");
      for(k=1;k<=m;k++) if((gg[k] in c) && !(gg[k] in seen)){ seen[gg[k]]=1; print type,gg[k] }
    }
    END{ for(i=1;i<=nb;i++) if(!(bnd[i] in seen)){ seen[bnd[i]]=1; print "BND",bnd[i] } }' \
    | sort -k1,1 -k2,2 > "$OUT/per_sample/$SAMPLE.cosmic_genes_by_type.tsv"
done < "$SAMPLES"

echo "sample,sv_type,gene" > "$OUT/S5_reproduced_long.csv"
while IFS=$'\t' read -r SAMPLE VCF; do
  [[ -z "${SAMPLE:-}" || "$SAMPLE" == \#* ]] && continue
  awk -F'\t' -v s="$SAMPLE" '{print s","$1","$2}' "$OUT/per_sample/$SAMPLE.cosmic_genes_by_type.tsv"
done < "$SAMPLES" >> "$OUT/S5_reproduced_long.csv"

cut -f1 "$SAMPLES" | grep -v '^#' | grep -v '^$' > "$OUT/sample_order.txt"
awk -F',' -v ORD="$OUT/sample_order.txt" '
  BEGIN{ while((getline l < ORD)>0) order[++no]=l }
  NR>1{ k=$2 SUBSEP $1; g[k]=(k in g)?g[k] ", " $3:$3; un[$1]++ }
  END{ split("BND DEL DUP INS INV",T," ");
       printf "SV_type"; for(i=1;i<=no;i++) printf "\t%s",order[i]; printf "\n";
       for(a=1;a<=5;a++){ printf "%s",T[a]; for(i=1;i<=no;i++){k=T[a] SUBSEP order[i]; printf "\t%s",(k in g)?g[k]:"None detected"} printf "\n" }
       printf "Genes_with_SV_n"; for(i=1;i<=no;i++) printf "\t%d",un[order[i]]+0; printf "\n" }' \
  "$OUT/S5_reproduced_long.csv" > "$OUT/S5_reproduced_wide.tsv"
echo "wrote $OUT/S5_reproduced_wide.tsv and $OUT/S5_reproduced_long.csv"

