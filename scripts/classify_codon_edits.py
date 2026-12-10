#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = []
# ///
"""Classify the coding consequence of single-base RNA edits on transcripts.

Built for A-to-I editing: reverse transcriptase reads inosine as G, so A-to-I
sites appear as A>G in transcript coordinates. Any other single-base change
(for example C>U editing) works with --ref/--alt.

Each site is evaluated on its own, the way VEP treats SNVs: the reference codon
is compared with the codon carrying only that edit. Sites that share a codon are
flagged in the ``sites_in_codon`` column so combined effects can be checked by
hand, since two edits seen in bulk data need not sit on the same molecule.

Inputs (CSV or TSV, header row optional)
  --fasta  transcript sequences, sense strand. The ID is the first word after '>'.
  --cds    transcript_id, cds_start, cds_end. 1-based, inclusive; cds_end
           includes the stop codon.
  --sites  transcript_id, position. 1-based transcript coordinate.

Output: TSV, one row per site on a transcript that has a CDS annotation.

Example
  uv run scripts/classify_codon_edits.py \\
      --fasta transcripts.fa --cds cds.csv --sites a_to_i_sites.tsv -o edits.tsv
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import sys
from collections import Counter, defaultdict
from collections.abc import Iterator
from pathlib import Path

# NCBI translation table 1, codons enumerated in TCAG order.
_BASES = "TCAG"
_AMINO = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON_TABLE = {
    a + b + c: _AMINO[16 * i + 4 * j + k]
    for i, a in enumerate(_BASES)
    for j, b in enumerate(_BASES)
    for k, c in enumerate(_BASES)
}

OUTPUT_COLUMNS = [
    "transcript_id",
    "position",
    "ref_base",
    "alt_base",
    "ref_ok",
    "region",
    "cds_position",
    "protein_position",
    "codon_position",
    "ref_codon",
    "alt_codon",
    "ref_aa",
    "alt_aa",
    "hgvs_p",
    "consequence",
    "sites_in_codon",
]


def translate_codon(codon: str) -> str:
    """Return the one-letter amino acid for a codon, 'X' if it is ambiguous."""
    return CODON_TABLE.get(codon.upper(), "X")


def read_fasta(path: Path) -> dict[str, str]:
    """Read a FASTA file into {id: sequence}, uppercased, with U written as T."""
    sequences: dict[str, list[str]] = {}
    current: list[str] | None = None
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                seq_id = line[1:].split(maxsplit=1)[0]
                current = sequences.setdefault(seq_id, [])
            elif current is not None:
                current.append(line.upper().replace("U", "T"))
    return {seq_id: "".join(chunks) for seq_id, chunks in sequences.items()}


def read_table(path: Path, n_int_cols: int) -> Iterator[list[str]]:
    """Yield rows of a CSV/TSV file, skipping a header row if one is present.

    A first row is treated as a header when its integer columns do not parse.
    """
    with open(path, newline="") as handle:
        first = handle.readline()
        delimiter = "\t" if "\t" in first else ","
        handle.seek(0)
        for i, row in enumerate(csv.reader(handle, delimiter=delimiter)):
            if not row or row[0].startswith("#"):
                continue
            row = [field.strip() for field in row]
            if i == 0:
                try:
                    [int(v) for v in row[1 : 1 + n_int_cols]]
                except ValueError:
                    continue
            yield row


def read_cds(path: Path) -> dict[str, tuple[int, int]]:
    return {row[0]: (int(row[1]), int(row[2])) for row in read_table(path, 2)}


def read_sites(path: Path) -> dict[str, list[int]]:
    sites: dict[str, list[int]] = defaultdict(list)
    for row in read_table(path, 1):
        sites[row[0]].append(int(row[1]))
    return {tid: sorted(set(positions)) for tid, positions in sites.items()}


def _consequence(ref_codon: str, alt_codon: str, protein_position: int) -> str:
    """Sequence Ontology term for a single-codon change."""
    if ref_codon == alt_codon:
        return "no_sequence_alteration"
    ref_aa, alt_aa = translate_codon(ref_codon), translate_codon(alt_codon)
    if "X" in (ref_aa, alt_aa):
        return "coding_sequence_variant"
    if protein_position == 1 and ref_codon == "ATG":
        return "start_lost"
    if ref_aa == "*" and alt_aa == "*":
        return "stop_retained_variant"
    if ref_aa == "*":
        return "stop_lost"
    if alt_aa == "*":
        return "stop_gained"
    if ref_aa == alt_aa:
        return "synonymous_variant"
    return "missense_variant"


def classify_site(
    sequence: str,
    cds_start: int,
    cds_end: int,
    position: int,
    ref: str = "A",
    alt: str = "G",
) -> dict[str, object]:
    """Describe the effect of changing ``position`` (1-based) to ``alt``.

    ``ref`` is the base the site is expected to carry; the base observed in
    ``sequence`` is reported and compared against it in ``ref_ok``.
    """
    observed = sequence[position - 1]
    row: dict[str, object] = {
        "position": position,
        "ref_base": observed,
        "alt_base": alt,
        "ref_ok": observed == ref,
        "region": "",
        "cds_position": "",
        "protein_position": "",
        "codon_position": "",
        "ref_codon": "",
        "alt_codon": "",
        "ref_aa": "",
        "alt_aa": "",
        "hgvs_p": "",
        "consequence": "",
    }
    if position < cds_start:
        row.update(region="5UTR", consequence="5_prime_UTR_variant")
        return row
    if position > cds_end:
        row.update(region="3UTR", consequence="3_prime_UTR_variant")
        return row

    cds_position = position - cds_start + 1
    codon_index = (cds_position - 1) // 3
    codon_position = (cds_position - 1) % 3 + 1
    codon_start = cds_start + 3 * codon_index  # 1-based
    row.update(
        region="CDS",
        cds_position=cds_position,
        protein_position=codon_index + 1,
        codon_position=codon_position,
    )
    if codon_start + 2 > cds_end or codon_start + 2 > len(sequence):
        row["consequence"] = "incomplete_terminal_codon_variant"
        return row

    ref_codon = sequence[codon_start - 1 : codon_start + 2]
    alt_codon = ref_codon[: codon_position - 1] + alt + ref_codon[codon_position:]
    ref_aa, alt_aa = translate_codon(ref_codon), translate_codon(alt_codon)
    suffix = "=" if ref_aa == alt_aa else alt_aa
    row.update(
        ref_codon=ref_codon,
        alt_codon=alt_codon,
        ref_aa=ref_aa,
        alt_aa=alt_aa,
        hgvs_p=f"p.{ref_aa}{codon_index + 1}{suffix}",
        consequence=_consequence(ref_codon, alt_codon, codon_index + 1),
    )
    return row


def classify_transcript(
    transcript_id: str,
    sequence: str,
    cds_start: int,
    cds_end: int,
    positions: list[int],
    ref: str = "A",
    alt: str = "G",
) -> list[dict[str, object]]:
    rows = []
    for position in positions:
        row = classify_site(sequence, cds_start, cds_end, position, ref, alt)
        row["transcript_id"] = transcript_id
        rows.append(row)
    per_codon = Counter(r["protein_position"] for r in rows if r["region"] == "CDS")
    for row in rows:
        row["sites_in_codon"] = per_codon[row["protein_position"]] if row["region"] == "CDS" else ""
    return rows


def run(
    fasta: Path, cds: Path, sites: Path, ref: str = "A", alt: str = "G"
) -> tuple[list[dict[str, object]], Counter]:
    sequences = read_fasta(fasta)
    cds_positions = read_cds(cds)
    site_positions = read_sites(sites)
    skipped: Counter = Counter()
    rows: list[dict[str, object]] = []
    for transcript_id, positions in site_positions.items():
        if transcript_id not in sequences:
            skipped["transcript not in FASTA"] += len(positions)
            continue
        if transcript_id not in cds_positions:
            skipped["no CDS annotation"] += len(positions)
            continue
        sequence = sequences[transcript_id]
        cds_start, cds_end = cds_positions[transcript_id]
        if not 1 <= cds_start <= cds_end <= len(sequence):
            skipped["CDS outside transcript"] += len(positions)
            continue
        in_range = [p for p in positions if 1 <= p <= len(sequence)]
        skipped["position outside transcript"] += len(positions) - len(in_range)
        rows.extend(
            classify_transcript(transcript_id, sequence, cds_start, cds_end, in_range, ref, alt)
        )
    return rows, skipped


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--fasta", type=Path, required=True, help="transcript FASTA")
    parser.add_argument("--cds", type=Path, required=True, help="transcript_id,cds_start,cds_end")
    parser.add_argument("--sites", type=Path, required=True, help="transcript_id,position")
    parser.add_argument("-o", "--output", type=Path, default=None, help="output TSV (stdout)")
    parser.add_argument("--ref", default="A", help="expected base at each site (default A)")
    parser.add_argument("--alt", default="G", help="base after editing (default G)")
    args = parser.parse_args(argv)

    rows, skipped = run(args.fasta, args.cds, args.sites, args.ref.upper(), args.alt.upper())

    with (
        open(args.output, "w", newline="") if args.output else contextlib.nullcontext(sys.stdout)
    ) as out:
        writer = csv.DictWriter(out, fieldnames=OUTPUT_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    for reason, n in skipped.items():
        if n:
            print(f"skipped {n} site(s): {reason}", file=sys.stderr)
    mismatched = sum(not r["ref_ok"] for r in rows)
    if mismatched:
        print(
            f"warning: {mismatched}/{len(rows)} site(s) do not carry {args.ref.upper()} in the "
            "FASTA. Check 0- vs 1-based coordinates and that sequences are sense strand.",
            file=sys.stderr,
        )
    print(dict(Counter(r["consequence"] for r in rows)), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
