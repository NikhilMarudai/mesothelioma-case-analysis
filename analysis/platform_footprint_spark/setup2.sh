#!/usr/bin/env bash
set -euo pipefail
B=~/data/platform-footprint; cd $B/ref
curl -sSfL -o hg38.analysisSet.fa.gz https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/analysisSet/hg38.analysisSet.fa.gz
echo GENOME OK; zcat hg38.analysisSet.fa.gz > hg38.fa; zcat ~/data/mesothelioma/ref/gencode.v23.annotation.gtf.gz > v23.gtf
mkdir -p star; ~/code/platform-footprint/env/bin/STAR --runMode genomeGenerate --runThreadN 16 --genomeDir star --genomeFastaFiles hg38.fa --sjdbGTFfile v23.gtf --sjdbOverhang 100 > ../logs/index.log 2>&1 && echo INDEX OK
echo SETUPDONE
