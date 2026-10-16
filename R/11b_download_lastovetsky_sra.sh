#!/usr/bin/env bash
# Download forward reads (16S V4, 515F-806R) for all spores in Lastovetsky et al. 2024 New Phytol (SRA PRJNA986508)
# from ENA. Output: ./data/raw/lastovetsky2024_sra/ (gitignored). Run from repo root.
set -euo pipefail
D=./data/raw/lastovetsky2024_sra; mkdir -p $D
curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA986508&result=read_run&fields=run_accession,sample_alias,sample_title,library_name,read_count,fastq_ftp&format=tsv" -o $D/runs.tsv
tail -n +2 $D/runs.tsv | cut -f6 | tr ';' '\n' | grep "_1.fastq.gz" | sed 's#^#https://#' > $D/r1_urls.txt
(cd $D && xargs -P 8 -n 1 curl -s -O --retry 3 < r1_urls.txt)
