#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["matplotlib>=3.8", "numpy>=1.26", "pandas>=2.1"]
# ///
"""Metagene profile of transcript sites across 5' UTR, CDS and 3' UTR.

Each site is placed in its region and rescaled to that region's length, so
transcripts of different lengths share one coordinate: 5' UTR spans [0, w5),
CDS [w5, w5 + 1), 3' UTR [w5 + 1, w5 + 1 + w3). With ``--widths equal`` both
UTR widths are 1. With ``--widths median`` (the MetaPlotR convention) each UTR
width is its median length divided by the median CDS length across the
transcripts that carry sites, so the plot keeps the typical proportions.

Inputs (CSV or TSV with a header)
  --sites    transcript_id, position          (1-based transcript coordinate)
  --regions  transcript_id, tx_length, cds_start, cds_end   (1-based, inclusive)

Outputs: a TSV of scaled positions (-o) and a histogram (--plot).

Example
  uv run scripts/metagene_profile.py --sites m6a_sites.tsv --regions regions.tsv \\
      -o scaled.tsv --plot metagene.png --widths median
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

BAR = "#257de0"
TEXT = "#191919"
MUTED = "#666666"


def assign_region(position: int, cds_start: int, cds_end: int, tx_length: int):
    """Return (region, region_start, region_length) for a 1-based position.

    5' UTR = [1, cds_start - 1], CDS = [cds_start, cds_end], 3' UTR = [cds_end + 1, tx_length].
    """
    if not 1 <= position <= tx_length:
        raise ValueError(f"position {position} outside transcript of length {tx_length}")
    if position < cds_start:
        return "5UTR", 1, cds_start - 1
    if position <= cds_end:
        return "CDS", cds_start, cds_end - cds_start + 1
    return "3UTR", cds_end + 1, tx_length - cds_end


def relative_position(position: int, cds_start: int, cds_end: int, tx_length: int):
    """Return (region, fraction) with fraction in (0, 1).

    The nucleotide midpoint is used, (position - region_start + 0.5) / region_length,
    so the last base of a region never lands on the next region's boundary.
    """
    region, start, length = assign_region(position, cds_start, cds_end, tx_length)
    return region, (position - start + 0.5) / length


def region_widths(regions: pd.DataFrame, mode: str) -> dict[str, float]:
    if mode == "equal":
        return {"5UTR": 1.0, "CDS": 1.0, "3UTR": 1.0}
    utr5 = regions["cds_start"] - 1
    cds = regions["cds_end"] - regions["cds_start"] + 1
    utr3 = regions["tx_length"] - regions["cds_end"]
    cds_median = float(np.median(cds))
    return {
        "5UTR": float(np.median(utr5)) / cds_median,
        "CDS": 1.0,
        "3UTR": float(np.median(utr3)) / cds_median,
    }


def scale_sites(sites: pd.DataFrame, regions: pd.DataFrame, widths: dict[str, float]):
    """Add region, fraction and metagene coordinate columns to ``sites``."""
    merged = sites.merge(regions, on="transcript_id", how="inner")
    out = merged[["transcript_id", "position"]].copy()
    regions_and_fractions = [
        relative_position(r.position, r.cds_start, r.cds_end, r.tx_length)
        for r in merged.itertuples(index=False)
    ]
    out["region"] = [rf[0] for rf in regions_and_fractions]
    out["fraction"] = [rf[1] for rf in regions_and_fractions]
    offset = {"5UTR": 0.0, "CDS": widths["5UTR"], "3UTR": widths["5UTR"] + widths["CDS"]}
    out["metagene"] = [
        offset[region] + fraction * widths[region]
        for region, fraction in zip(out["region"], out["fraction"], strict=True)
    ]
    return out


def bin_edges(widths: dict[str, float], bins_per_cds: int) -> np.ndarray:
    """Bin edges that fall on the region boundaries, with equal bin width throughout."""
    edges = [0.0]
    for region in ("5UTR", "CDS", "3UTR"):
        n = max(1, round(widths[region] * bins_per_cds))
        start = edges[-1]
        edges.extend(np.linspace(start, start + widths[region], n + 1)[1:])
    return np.asarray(edges)


def plot(scaled: pd.DataFrame, widths: dict[str, float], bins_per_cds: int, title: str | None):
    fig, ax = plt.subplots(figsize=(6.5, 3.5), layout="constrained")
    edges = bin_edges(widths, bins_per_cds)
    ax.hist(scaled["metagene"], bins=edges, density=True, color=BAR, edgecolor="white", lw=0.5)

    boundaries = [0, widths["5UTR"], widths["5UTR"] + 1, edges[-1]]
    for b in boundaries[1:-1]:
        ax.axvline(b, color=MUTED, lw=0.8, ls=(0, (4, 3)))
    centers = [(boundaries[i] + boundaries[i + 1]) / 2 for i in range(3)]
    ax.set_xticks(boundaries[1:-1], ["start codon", "stop codon"], color=MUTED, fontsize=8)
    for x, name in zip(centers, ["5' UTR", "CDS", "3' UTR"], strict=True):
        ax.text(x, 1.01, name, transform=ax.get_xaxis_transform(), ha="center", color=TEXT)

    ax.set_xlim(0, edges[-1])
    ax.set_ylabel("Density", color=TEXT)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(colors=MUTED)
    n_tx = scaled["transcript_id"].nunique()
    subtitle = f"{len(scaled):,} sites on {n_tx:,} transcripts"
    ax.set_title(
        f"{title}\n{subtitle}" if title else subtitle, loc="left", fontsize=10, color=TEXT, pad=18
    )
    return fig


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--sites", type=Path, required=True)
    parser.add_argument("--regions", type=Path, required=True)
    parser.add_argument("-o", "--output", type=Path, help="TSV of scaled positions")
    parser.add_argument("--plot", type=Path, help="figure path (.png, .pdf, .svg)")
    parser.add_argument("--widths", choices=["equal", "median"], default="equal")
    parser.add_argument("--bins", type=int, default=30, help="bins across the CDS (default 30)")
    parser.add_argument("--title", default=None)
    args = parser.parse_args(argv)

    sep = lambda p: "\t" if p.suffix in {".tsv", ".txt", ".tab"} else ","  # noqa: E731
    sites = pd.read_csv(args.sites, sep=sep(args.sites))
    regions = pd.read_csv(args.regions, sep=sep(args.regions))
    sites.columns = ["transcript_id", "position", *sites.columns[2:]]
    regions.columns = ["transcript_id", "tx_length", "cds_start", "cds_end", *regions.columns[4:]]

    unmatched = (~sites["transcript_id"].isin(regions["transcript_id"])).sum()
    if unmatched:
        print(f"skipped {unmatched:,} site(s) on transcripts without regions", file=sys.stderr)

    used = regions[regions["transcript_id"].isin(sites["transcript_id"])]
    widths = region_widths(used, args.widths)
    scaled = scale_sites(sites, regions, widths)

    if args.output:
        scaled.to_csv(args.output, sep="\t", index=False)
    if args.plot:
        plot(scaled, widths, args.bins, args.title).savefig(args.plot, dpi=300)
    print(scaled["region"].value_counts().to_string(), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
