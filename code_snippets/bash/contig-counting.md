# Counting FASTA records

Count header lines, anchored to the start of the line so a `>` inside a description is not counted twice:

```bash
grep -c '^>' assembly.fasta
```

For gzipped files:

```bash
zgrep -c '^>' assembly.fasta.gz
```

`grep -c` already prints a count. Piping it into `wc -l` (as an earlier version of this page did) counts the lines of that output and always returns 1.

For counts plus length statistics (total length, N50, min/max) in one pass, [seqkit](https://bioinf.shenwei.me/seqkit/) is faster and handles FASTA and FASTQ, compressed or not:

```bash
seqkit stats -a assembly.fasta
```

[Back to snippets](../README.md)
