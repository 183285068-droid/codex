#!/bin/bash
set -eu
cd "$(dirname "$0")"
mkdir -p data
export OPENBLAS_NUM_THREADS=2
getfile(){
 if [ ! -s "data/$2" ]; then curl -fsSL --retry 3 "$1" -o "data/$2"; fi
}
hub=https://gdc.xenahubs.net/download
getfile "$hub/TCGA-LIHC.star_counts.tsv.gz" counts.gz
for k in survival clinical; do getfile "$hub/TCGA-LIHC.$k.tsv.gz" "$k.tsv.gz"; done
getfile "$hub/gencode.v36.annotation.gtf.gene.probemap" map
for k in metadata.updated scRNAseq.S71915.count; do getfile "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE149nnn/GSE149614/suppl/GSE149614_HCC.$k.txt.gz" "$k.gz";done
sha256sum -c SHA256SUMS
for s in prep bulk estimate composition survival plot; do python "$s.py"; done
python overlap.py > common_cohort.txt
