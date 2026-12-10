#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["matplotlib>=3.8", "numpy>=1.26", "pandas>=2.1"]
# ///
"""Volcano plot from a DESeq2 results table.

Reads the CSV written by ``write.csv(as.data.frame(res))``: gene IDs in the
first column, plus ``log2FoldChange`` and ``padj``. Rows with padj = NA
(DESeq2's independent filtering and Cook's outlier calls) are dropped and
counted.

Plot shrunken fold changes where you can (``lfcShrink(dds, coef=..., type="apeglm")``).
Unshrunken estimates for genes with zero counts in one group reach |log2FC| > 20
and spread the x-axis without carrying information.

Example
  uv run scripts/volcano_plot.py results_deseq2.csv -o volcano.png --label 15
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

COLORS = {"up": "#ec4647", "down": "#257de0", "ns": "#c4c4c4"}
TEXT = "#191919"
MUTED = "#666666"


def load_results(path: Path, lfc_col: str, padj_col: str) -> tuple[pd.DataFrame, int, int]:
    """Read DESeq2 results; return (table, n_na_dropped, n_padj_zero)."""
    df = pd.read_csv(path, index_col=0)
    missing = {lfc_col, padj_col} - set(df.columns)
    if missing:
        raise SystemExit(f"{path}: missing column(s) {sorted(missing)}; found {list(df.columns)}")
    n_na = int(df[[lfc_col, padj_col]].isna().any(axis=1).sum())
    df = df.dropna(subset=[lfc_col, padj_col]).copy()
    n_zero = int((df[padj_col] == 0).sum())
    if n_zero:
        # padj underflows to 0 for very strong signals; floor at the smallest
        # non-zero value so -log10 stays finite.
        floor = df.loc[df[padj_col] > 0, padj_col].min()
        df.loc[df[padj_col] == 0, padj_col] = floor if pd.notna(floor) else np.finfo(float).tiny
    return df, n_na, n_zero


def classify(lfc: pd.Series, padj: pd.Series, alpha: float, lfc_threshold: float) -> pd.Series:
    """Label each gene 'up', 'down' or 'ns'."""
    significant = padj < alpha
    status = pd.Series("ns", index=lfc.index)
    status[significant & (lfc >= lfc_threshold)] = "up"
    status[significant & (lfc <= -lfc_threshold)] = "down"
    return status


def plot(
    df: pd.DataFrame,
    status: pd.Series,
    lfc_col: str,
    padj_col: str,
    alpha: float,
    lfc_threshold: float,
    n_labels: int,
    title: str | None,
) -> plt.Figure:
    x = df[lfc_col]
    y = -np.log10(df[padj_col])
    fig, ax = plt.subplots(figsize=(6.5, 5), layout="constrained")

    counts = status.value_counts()
    for group, size, label in (
        ("ns", 6, "Not significant"),
        ("down", 10, "Down"),
        ("up", 10, "Up"),
    ):
        mask = status == group
        ax.scatter(
            x[mask],
            y[mask],
            s=size,
            color=COLORS[group],
            linewidths=0,
            alpha=0.6 if group == "ns" else 0.85,
            label=f"{label} ({counts.get(group, 0):,})",
            rasterized=True,
        )

    line = {"color": MUTED, "linewidth": 0.8, "linestyle": (0, (4, 3)), "zorder": 0}
    ax.axhline(-np.log10(alpha), **line)
    if lfc_threshold > 0:
        ax.axvline(lfc_threshold, **line)
        ax.axvline(-lfc_threshold, **line)

    if n_labels > 0:
        _label_top_genes(ax, fig, df[status != "ns"], x, y, n_labels)

    ax.set_xlabel("log$_2$ fold change", color=TEXT)
    ax.set_ylabel("$-$log$_{10}$ adjusted p-value", color=TEXT)
    subtitle = f"{len(df):,} genes · padj < {alpha:g}, |log$_2$FC| ≥ {lfc_threshold:g}"
    ax.set_title(f"{title}\n{subtitle}" if title else subtitle, color=TEXT, fontsize=10, loc="left")
    ax.spines[["top", "right"]].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color(MUTED)
    ax.tick_params(colors=MUTED)
    fig.legend(frameon=False, fontsize=8, loc="outside lower center", ncol=3, markerscale=1.5)
    return fig


def _label_top_genes(ax, fig, significant: pd.DataFrame, x, y, n_labels: int) -> None:
    """Label the strongest genes, ranked by -log10(padj) * |log2FC|, skipping overlaps."""
    score = (y[significant.index] * x[significant.index].abs()).sort_values(ascending=False)
    renderer = fig.canvas.get_renderer()
    placed = []
    for gene in score.index:
        if len(placed) == n_labels:
            break
        text = ax.annotate(
            str(gene),
            (x[gene], y[gene]),
            xytext=(3, 3),
            textcoords="offset points",
            fontsize=7,
            color=TEXT,
        )
        box = text.get_window_extent(renderer).expanded(1.05, 1.1)
        if any(box.overlaps(other) for other in placed):
            text.remove()
        else:
            placed.append(box)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("results", type=Path, help="DESeq2 results CSV")
    parser.add_argument("-o", "--output", type=Path, default=Path("volcano_plot.png"))
    parser.add_argument("--alpha", type=float, default=0.05, help="padj cutoff (default 0.05)")
    parser.add_argument(
        "--lfc", type=float, default=1.0, help="|log2FC| cutoff (default 1, i.e. 2-fold)"
    )
    parser.add_argument(
        "--label", type=int, default=10, help="label up to N top genes (0 to disable)"
    )
    parser.add_argument("--lfc-col", default="log2FoldChange")
    parser.add_argument("--padj-col", default="padj")
    parser.add_argument("--title", default=None, help="e.g. the contrast, 'KO vs WT'")
    args = parser.parse_args(argv)

    df, n_na, n_zero = load_results(args.results, args.lfc_col, args.padj_col)
    status = classify(df[args.lfc_col], df[args.padj_col], args.alpha, args.lfc)
    fig = plot(
        df, status, args.lfc_col, args.padj_col, args.alpha, args.lfc, args.label, args.title
    )
    fig.savefig(args.output, dpi=300)

    if n_na:
        print(f"dropped {n_na:,} gene(s) with log2FC or padj = NA", file=sys.stderr)
    if n_zero:
        print(
            f"{n_zero:,} gene(s) had padj = 0; plotted at the smallest non-zero padj",
            file=sys.stderr,
        )
    counts = status.value_counts()
    print(
        f"up {counts.get('up', 0):,}  down {counts.get('down', 0):,}  "
        f"ns {counts.get('ns', 0):,}  -> {args.output}"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
