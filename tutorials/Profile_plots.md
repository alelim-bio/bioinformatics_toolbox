# Metagene profiles

Script: [`scripts/metagene_profile.py`](../scripts/metagene_profile.py)

A metagene profile shows where along transcripts a set of sites falls (RNA modifications, RBP crosslinks, editing sites), pooled across transcripts of different lengths. Each site is assigned to the 5' UTR, CDS or 3' UTR and its position is rescaled within that region, so every transcript maps onto the same coordinate.

![Metagene profile of simulated sites enriched at the stop codon](img/metagene_example.png)

*Simulated sites, built to mimic the stop-codon enrichment reported for m6A (Meyer et al., Cell 2012, 149:1635-1646; Dominissini et al., Nature 2012, 485:201-206).*

```bash
uv run scripts/metagene_profile.py --sites sites.tsv --regions regions.tsv \
    -o scaled.tsv --plot metagene.png --widths median
```

`regions.tsv` holds `transcript_id, tx_length, cds_start, cds_end` (1-based, inclusive). `sites.tsv` holds `transcript_id, position`.

## Worked example

One 1,000 nt transcript with the CDS at 201-800:

| Region | Bases | Length |
|---|---|---|
| 5' UTR | 1-200 | 200 |
| CDS | 201-800 | 600 |
| 3' UTR | 801-1,000 | 200 |

Sites at 25, 30, 50, 150, 250, 500, 750, 850 and 925.

**Step 1: fraction within the region.** The script uses the midpoint of each base,

```
fraction = (position - region_start + 0.5) / region_length
```

so the last base of a region sits just below 1 instead of on the next region's boundary.

| Site | Region | Fraction |
|---|---|---|
| 25 | 5' UTR | (25 - 1 + 0.5) / 200 = 0.1225 |
| 150 | 5' UTR | (150 - 1 + 0.5) / 200 = 0.7475 |
| 250 | CDS | (250 - 201 + 0.5) / 600 = 0.0825 |
| 500 | CDS | (500 - 201 + 0.5) / 600 = 0.4992 |
| 750 | CDS | (750 - 201 + 0.5) / 600 = 0.9158 |
| 850 | 3' UTR | (850 - 801 + 0.5) / 200 = 0.2475 |
| 925 | 3' UTR | (925 - 801 + 0.5) / 200 = 0.6225 |

**Step 2: offset by region.** With equal widths, add 0 for the 5' UTR, 1 for the CDS and 2 for the 3' UTR. Site 500 becomes 1.4992 and site 925 becomes 2.6225. Every site on every transcript now lies in [0, 3).

**Step 3: pool and plot.** Bin all scaled positions with bin edges that fall exactly on 1 and 2, so no bin straddles a start or stop codon.

## Choices that change the picture

**Equal or median region widths.** Equal widths give each region a third of the x-axis even though a typical human 3' UTR is longer than the 5' UTR. `--widths median` sets each UTR's width to its median length divided by the median CDS length across the transcripts that carry sites, following MetaPlotR (Olarerin-George & Jaffrey, *Bioinformatics* 2017, 33:1563-1564). Use the same setting for every sample you compare.

**Histogram, not KDE.** A kernel density estimate smooths across the start and stop codons and past 0 and 3, which blurs exactly the boundary enrichment these plots are usually made to show. The script draws a density-normalised histogram with bins aligned to the region boundaries.

**Background.** Sites cluster where transcripts are long or highly expressed regardless of biology. Plot a matched background (all adenosines in a motif, or sites from an input or IgG control) on the same axes before reading enrichment into a peak.

[Back to tutorials](README.md)
