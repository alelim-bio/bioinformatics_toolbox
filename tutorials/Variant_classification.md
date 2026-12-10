# Coding consequences of RNA editing sites

Script: [`scripts/classify_codon_edits.py`](../scripts/classify_codon_edits.py)

Reverse transcriptase reads inosine as guanosine, so A-to-I edits show up as A>G mismatches in RNA-seq. Most A-to-I editing in human falls in Alu repeats in introns and UTRs; recoding sites in CDS are a small minority (Bazak et al., *Genome Research* 2014, 24:365-376). This script takes edit sites in transcript coordinates and reports, for each, the region it falls in and, inside the CDS, the codon and amino-acid change.

## Inputs

| Flag | Content | Coordinates |
|---|---|---|
| `--fasta` | Transcript sequences, sense strand. ID = first word after `>` | |
| `--cds` | `transcript_id, cds_start, cds_end` (CSV or TSV) | 1-based, inclusive, stop codon included |
| `--sites` | `transcript_id, position` (CSV or TSV) | 1-based transcript position |

```bash
uv run scripts/classify_codon_edits.py \
    --fasta transcripts.fa --cds cds.csv --sites a_to_i_sites.tsv -o edits.tsv
```

For C-to-U editing use `--ref C --alt T`.

## How a site is classified

For a site at transcript position `p` inside the CDS:

```
cds_position     = p - cds_start + 1
protein_position = (cds_position - 1) // 3 + 1
codon_position   = (cds_position - 1) % 3 + 1
```

The reference codon is read from the FASTA, the edited codon has only this site changed, and both are translated with the standard genetic code. The consequence uses [Sequence Ontology](http://www.sequenceontology.org/) terms (Eilbeck et al., *Genome Biology* 2005, 6:R44), the same vocabulary as VEP (McLaren et al., *Genome Biology* 2016, 17:122):

| Change | Consequence |
|---|---|
| Same amino acid | `synonymous_variant` |
| Different amino acid | `missense_variant` |
| Stop codon to amino acid (TAG>TGG, TGA>TGG) | `stop_lost` |
| Stop to stop (TAA>TAG, TAA>TGA) | `stop_retained_variant` |
| First codon ATG changed | `start_lost` |
| Outside the CDS | `5_prime_UTR_variant` / `3_prime_UTR_variant` |

A>G cannot create a stop codon, so `stop_gained` only appears with other `--ref/--alt` pairs.

## Two checks the output makes for you

**Reference base.** `ref_ok` is `False` when the FASTA does not carry the expected base (`A` by default) at the site, and the script prints how many sites fail. A large fraction almost always means 0-based positions were passed as 1-based, or genomic minus-strand sites were not converted to transcript coordinates.

**Sites sharing a codon.** Each site is scored on its own, as VEP does for SNVs, because two edits detected in bulk data need not sit on the same RNA molecule. `sites_in_codon` > 1 marks codons where the combined change could differ from the single-site calls.

## Output columns

`transcript_id, position, ref_base, alt_base, ref_ok, region, cds_position, protein_position, codon_position, ref_codon, alt_codon, ref_aa, alt_aa, hgvs_p, consequence, sites_in_codon`

`hgvs_p` uses one-letter HGVS protein notation, for example `p.K12E` or `p.K12=` for synonymous.

## Changes from the 2023 version

The earlier script reported the middle base of each altered codon as the edit position (an edit at the third base of a codon was reported one base upstream), collapsed several edits in one codon into a single row, read fixed file names, and repeated the full protein sequence in every row. Those are fixed, and the tests in [`tests/test_classify_codon_edits.py`](../tests/test_classify_codon_edits.py) pin the behaviour.

[Back to tutorials](README.md)
