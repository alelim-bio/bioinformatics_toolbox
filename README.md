# Bioinformatics Toolbox

[![CI](https://github.com/alelim-bio/bioinformatics_toolbox/actions/workflows/ci.yml/badge.svg)](https://github.com/alelim-bio/bioinformatics_toolbox/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Standalone scripts and short tutorials for tasks I run into repeatedly: the coding effect of RNA editing sites, metagene profiles of transcript features, volcano plots from DESeq2, bulk UniProt downloads, and shell one-liners.

[Leer en español](README.es.md)

## Scripts

| Script | What it does | Tutorial |
|---|---|---|
| [`classify_codon_edits.py`](scripts/classify_codon_edits.py) | Codon, amino-acid and Sequence Ontology consequence of A-to-I (or any single-base) edits on transcripts | [RNA editing consequences](tutorials/Variant_classification.md) |
| [`metagene_profile.py`](scripts/metagene_profile.py) | Places transcript sites on a 5' UTR / CDS / 3' UTR metagene and plots their density | [Metagene profiles](tutorials/Profile_plots.md) |
| [`volcano_plot.py`](scripts/volcano_plot.py) | Volcano plot from a DESeq2 results table | [Volcano plots](tutorials/Volcano_plot.md) |
| [`uniprot_download.py`](scripts/uniprot_download.py) | Downloads every UniProtKB entry matching a query via the REST API's cursor pagination | [UniProt downloads](tutorials/uniprot_pagination.md) |

Each script declares its own dependencies inline ([PEP 723](https://peps.python.org/pep-0723/)), so with [uv](https://docs.astral.sh/uv/) one command runs it in an isolated environment:

```bash
uv run scripts/volcano_plot.py results_deseq2.csv -o volcano.png --title "KO vs WT"
```

Run any script with `--help` for its inputs. Without uv, `pip install matplotlib numpy pandas requests` covers all four.

## Snippets

Shell one-liners live in [`code_snippets/`](code_snippets/README.md): counting FASTA records, GFF3 to BED conversion, and SLURM headers for the clusters I have used.

## Development

```bash
uv sync            # create .venv from uv.lock
uv run pytest      # tests in tests/
uv run ruff check . && uv run ruff format --check .
```

CI runs the same checks on Python 3.10 and 3.13, plus an offline check that every relative link in the Markdown resolves.

## License

[MIT](LICENSE). Use, modify and redistribute freely, including commercially, provided the copyright notice is kept.
