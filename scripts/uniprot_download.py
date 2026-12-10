#!/usr/bin/env python3
# /// script
# requires-python = ">=3.10"
# dependencies = ["requests>=2.31"]
# ///
"""Download every UniProtKB entry matching a query, following cursor pagination.

The REST search endpoint returns at most 500 entries per page and gives the
next page's URL in the ``Link`` header (https://www.uniprot.org/help/pagination).
This script follows those links, retries transient errors, and writes one
file. Output is gzip-compressed when the name ends in .gz.

Example: Viridiplantae (taxon 33090) entries created on or after 2007-07-24
  uv run scripts/uniprot_download.py \\
      --query 'taxonomy_id:33090 AND date_created:[2007-07-24 TO *]' \\
      --format fasta -o viridiplantae.fasta.gz
"""

from __future__ import annotations

import argparse
import gzip
import re
import sys
from collections.abc import Iterator
from pathlib import Path

import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
PAGE_SIZE = 500  # API maximum
_NEXT_LINK = re.compile(r'<([^>]+)>;\s*rel="next"')


def next_link(headers) -> str | None:
    """Return the URL of the next page from a ``Link`` header, if any."""
    match = _NEXT_LINK.search(headers.get("Link", ""))
    return match.group(1) if match else None


def make_session() -> requests.Session:
    retries = Retry(
        total=5,
        backoff_factor=1.0,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=("GET",),
    )
    session = requests.Session()
    session.mount("https://", HTTPAdapter(max_retries=retries))
    return session


def iter_pages(
    session, query: str, fmt: str, fields: str | None = None
) -> Iterator[tuple[str, int]]:
    """Yield (page_text, total_results) for each page of a search."""
    params = {"query": query, "format": fmt, "size": PAGE_SIZE}
    if fields:
        params["fields"] = fields
    response = session.get(SEARCH_URL, params=params, timeout=120)
    while True:
        response.raise_for_status()
        total = int(response.headers.get("x-total-results", 0))
        yield response.text, total
        url = next_link(response.headers)
        if url is None:
            return
        response = session.get(url, timeout=120)


def download(session, query: str, fmt: str, out, fields: str | None = None, progress=True) -> int:
    """Write all pages to ``out``; return the number of entries written."""
    written = 0
    for page_number, (text, total) in enumerate(iter_pages(session, query, fmt, fields)):
        if fmt == "tsv" and page_number > 0:
            # Every TSV page repeats the header row.
            text = text.split("\n", 1)[1] if "\n" in text else ""
        out.write(text)
        if fmt == "fasta":
            written += text.count("\n>") + text.startswith(">")
        else:
            lines = [ln for ln in text.splitlines() if ln]
            written += len(lines) - (1 if fmt == "tsv" and page_number == 0 else 0)
        if progress:
            print(f"\r{written:,} / {total:,}", end="", file=sys.stderr, flush=True)
    if progress:
        print(file=sys.stderr)
    return written


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--query", required=True, help="UniProt query syntax")
    parser.add_argument("--format", choices=["fasta", "tsv", "list"], default="fasta")
    parser.add_argument("--fields", help="TSV columns, e.g. accession,organism_name,length")
    parser.add_argument("--reviewed", action="store_true", help="Swiss-Prot entries only")
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args(argv)

    query = f"({args.query}) AND reviewed:true" if args.reviewed else args.query
    opener = gzip.open if args.output.suffix == ".gz" else open
    with make_session() as session, opener(args.output, "wt") as out:
        n = download(session, query, args.format, out, args.fields)
    print(f"{n:,} entries -> {args.output}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
