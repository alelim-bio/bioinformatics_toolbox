# Downloading large sets of UniProt sequences

Script: [`scripts/uniprot_download.py`](../scripts/uniprot_download.py)

## From the command line

The UniProt REST API returns search results in pages of up to 500 entries, with the URL of the next page in the `Link` response header ([UniProt help: pagination](https://www.uniprot.org/help/pagination)). The script follows those links, retries on rate limits and server errors, and writes one file:

```bash
# All Viridiplantae (NCBI taxon 33090) entries created on or after 2007-07-24
uv run scripts/uniprot_download.py \
    --query 'taxonomy_id:33090 AND date_created:[2007-07-24 TO *]' \
    --format fasta -o viridiplantae.fasta.gz

# Reviewed (Swiss-Prot) entries only, as a table
uv run scripts/uniprot_download.py --query 'taxonomy_id:33090' --reviewed \
    --format tsv --fields accession,protein_name,organism_name,length -o plants.tsv
```

Output ending in `.gz` is gzip-compressed. The `stream` endpoint returns everything in one response and is simpler for small result sets, but an interrupted download has to start over; pagination is the safer choice for millions of entries.

## Building the query on the website

The query string is easiest to build with the website's advanced search and then copy.

1. Open [uniprot.org](https://www.uniprot.org/).

   ![Uniprot website](https://user-images.githubusercontent.com/25623762/228076219-69aec009-43dc-4bac-b72f-8107835e2164.png)

2. Use advanced search to filter, for example taxonomy Viridiplantae and date of creation from 2007-07-24.

   ![Uniprot advanced search](https://user-images.githubusercontent.com/25623762/228077950-66d9ce2d-dde7-4602-a293-bd413e42a406.png)

3. Refine further in the results view, for example reviewed or unreviewed entries.

   ![Uniprot filter options](https://user-images.githubusercontent.com/25623762/228078224-5cbd1c77-be86-4765-bb02-57fc021360a6.png)

4. Under Download, "Generate URL for API" shows the query string. Pass the `query=` part to `--query`.

   ![Uniprot download options](https://user-images.githubusercontent.com/25623762/228078840-4e2b64dc-1d96-408b-b736-8d55ad6c2f89.png)

[Back to tutorials](README.md)
