# Cancer gene list

The screen uses the COSMIC Cancer Gene Census (CGC), release v102 (GRCh38): 758 gene symbols. COSMIC data are licensed, so the list is not included here.

1. Log in to COSMIC (https://cancer.sanger.ac.uk/cosmic/download) and download the Cancer Gene Census for v102, GRCh38 (`Cosmic_CancerGeneCensus_v102_GRCh38.tsv`).
2. Write the gene symbols, one per line, to `ref/cgc_v102_genes.txt`:

```bash
awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="GENE_SYMBOL") c=i; next} {print $c}' \
    Cosmic_CancerGeneCensus_v102_GRCh38.tsv | LC_ALL=C sort -u > ref/cgc_v102_genes.txt
wc -l ref/cgc_v102_genes.txt                # expect 758
LC_ALL=C sort -u ref/cgc_v102_genes.txt | sha256sum
# expect 93e984e860b3037a9c0055a7956ae23da15e40a3e0bcbc4aad616db77c65e638
```

If the count or checksum differs, results will differ from the paper.
