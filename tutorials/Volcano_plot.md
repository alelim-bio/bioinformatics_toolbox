# Volcano plots from DESeq2

Script: [`scripts/volcano_plot.py`](../scripts/volcano_plot.py)

![Volcano plot of simulated DESeq2 results](img/volcano_example.png)

*Simulated data.*

## Input

The CSV written by `write.csv(as.data.frame(res), "results_deseq2.csv")`: gene IDs in the first column, plus `log2FoldChange` and `padj` (DESeq2: Love, Huber & Anders, *Genome Biology* 2014, 15:550). Other column names can be passed with `--lfc-col` and `--padj-col`.

```bash
uv run scripts/volcano_plot.py results_deseq2.csv -o volcano.png \
    --alpha 0.05 --lfc 1 --label 15 --title "KO vs WT"
```

Output format follows the file extension (`.png`, `.pdf`, `.svg`).

## What the script does with edge cases

- **padj = NA.** DESeq2 sets padj to NA for genes removed by independent filtering and for count outliers. Those rows are dropped and counted; they were never tested.
- **padj = 0.** Very strong signals underflow to 0. They are plotted at the smallest non-zero padj so -log10 stays finite, and the count is printed.
- **Labels.** Up to `--label` genes are labelled, ranked by -log10(padj) × |log2FC|, skipping any label that would overlap one already placed.

## Use shrunken fold changes

Plot fold changes from `lfcShrink(dds, coef = "condition_KO_vs_WT", type = "apeglm")` (Zhu, Ibrahim & Love, *Bioinformatics* 2019, 35:2084-2092). Unshrunken estimates for genes with zero counts in one group reach |log2FC| of 20 to 30 and form diagonal streaks at the edges of the plot. The figure in the 2023 version of this page was dominated by that pattern, and its second threshold at |log2FC| = 20 (about a million-fold) selected little else.

## Thresholds

`--lfc` is on the log2 scale: `--lfc 1` means a 2-fold change. The 2023 script labelled its line at log2FC = 2 as "fold change 2"; it was 4-fold.

Filtering padj < 0.05 genes by |log2FC| after the fact does not control the FDR for the hypothesis |log2FC| > 1 (McCarthy & Smyth, *Bioinformatics* 2009, 25:765-771). When the fold-change cutoff matters for the claim, test against it directly with `results(dds, lfcThreshold = 1, altHypothesis = "greaterAbs")`, then plot those padj values with `--lfc 1`.

[Back to tutorials](README.md)
