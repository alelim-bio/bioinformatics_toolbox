# GFF3 to BED

GFF3 coordinates are 1-based and closed (`start..end` includes both ends). BED is 0-based and half-open. Converting means subtracting 1 from the start and leaving the end unchanged; forgetting this shifts every feature by one base.

Genes only, with the `ID` attribute as the BED name and the strand kept:

```bash
awk -F'\t' 'BEGIN{OFS="\t"}
  $0 !~ /^#/ && $3 == "gene" {
    name = "."
    if (match($9, /(^|;)ID=[^;]+/)) { name = substr($9, RSTART, RLENGTH); sub(/^;?ID=/, "", name) }
    print $1, $4 - 1, $5, name, ".", $7
  }' annotation.gff3 | sort -k1,1 -k2,2n > genes.bed
```

Change `$3 == "gene"` to `"exon"`, `"CDS"` or `"mRNA"` for other feature types.

For exon-aware conversion of transcripts to BED12, use `gff3ToGenePred` followed by `genePredToBed` from the UCSC utilities, or AGAT's `agat_convert_sp_gff2bed.pl`; both handle multi-exon structure, which a one-line awk conversion does not.

[Back to snippets](../README.md)
