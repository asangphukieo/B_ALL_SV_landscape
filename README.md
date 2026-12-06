# Cancer-gene screen of structural variants in paediatric B-ALL (ONT and OGM)

> to be used in manuscript "Integrated Genomic Profiling of B-cell Acute Lymphoblastic Leukemia using Low-Coverage Long-Read Oxford Nanopore Sequencing, Whole-Exome Sequencing and Optical Genome Mapping"

Code to reproduce Supplementary Tables S5 and S6 and Figures 4 and 5 of:

The scripts take structural-variant (SV) calls from Oxford Nanopore long reads (Sniffles2) and from
Bionano optical genome mapping (OGM), keep the genes in the COSMIC Cancer Gene Census v102, and
compare the two platforms.

## Samples

| Label | Group |
|---|---|
| AR001, AR002 | B-ALL, relapse |
| ANR003, ANR004 | B-ALL, non-relapse |
| BN005, BN006 | benign (ONT only) |

## Requirements

- bash, awk, grep, sort (any Linux or macOS)
- Python 3 (standard library only)
- COSMIC Cancer Gene Census v102 gene list — licensed, download it yourself

## Input

-  ONT : `*.sniffles2.ann.vcf` | Sniffles2 SV calls, annotated with SnpEff (hg38) 
-  OGM : `*_OGM_pass.vcf` | Bionano Solve 3.8.1 Rare Variant Pipeline, PASS calls 


## Run

```bash
bash run_all.sh example/samples_ont.tsv example/samples_ogm.tsv ref/cgc_v102_genes.txt results
```

Each script can also be run alone:

```bash
bash scripts/screen_ONT.sh samples_ont.tsv ref/cgc_v102_genes.txt [previous_long.csv] [outdir]
bash scripts/screen_OGM.sh samples_ogm.tsv ref/cgc_v102_genes.txt [previous_long.csv] [outdir]
```

## Filtering rules

**ONT (Table S5)** — [`scripts/screen_ONT.sh`](scripts/screen_ONT.sh)
- FILTER = PASS, QUAL ≥ 20, SUPPORT ≥ 2, not IMPRECISE
- DEL/DUP/INS/INV 1–100 kb; BND no size limit
- gene = gene of the first SnpEff annotation; a BND counts only if that annotation is `transcript_ablation`
- each gene listed once per sample, under the type of its first call

**OGM (Table S6)** — [`scripts/screen_OGM.sh`](scripts/screen_OGM.sh)
- FILTER = PASS
- CNV segments excluded from the SV table
- BND mate pairs counted once (`MATEID`)
- genes from `OVERLAPGENES` only
- Bionano writes inversion breakpoints as `SVTYPE=BND`, so the BND row includes them

**Figures 4 and 5** — [`scripts/summarize_fig4_fig5.py`](scripts/summarize_fig4_fig5.py)
- Fig. 4A: per sample, cancer genes found by ONT only / both / OGM only
- Fig. 4B: benign ONT genes (BN005 ∪ BN006) vs the union of genes found by both platforms in B-ALL
- Fig. 5: genes found by both platforms, coloured by ONT SV type; † = also in a benign sample

## Expected output

| | AR001 | AR002 | ANR003 | ANR004 | BN005 | BN006 |
|---|---|---|---|---|---|---|
| ONT cancer genes (S5) | 59 | 95 | 78 | 81 | 22 | 51 |
| OGM cancer genes (S6) | 32 | 19 | 23 | 28 | – | – |
| Fig. 4A ONT only / both / OGM only | 53/6/26 | 89/6/13 | 74/4/19 | 74/7/21 | | |

Fig. 4B: 54 benign only / 5 both / 11 B-ALL only (CSMD3, FAT3, GPHN, PBX1, PTPRD). Fig. 5: 16 genes, 23 tiles.

## VCF file containinig all SVs that pass the criteria are provided 
The ONT and OGM results are in folder — [`filtered_vcf`](filtered_vcf)


