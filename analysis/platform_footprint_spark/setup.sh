#!/usr/bin/env bash
set -euo pipefail
B=~/data/platform-footprint
~/.local/bin/micromamba create -y -p ~/code/platform-footprint/env -c conda-forge -c bioconda python=3.12 star samtools bedtools pysam numpy pandas scipy bedops > $B/logs/env.log 2>&1 && echo ENV OK
cd $B/ref
[ -s GRCh38.primary_assembly.genome.fa.gz ] || curl -sSfL -o GRCh38.primary_assembly.genome.fa.gz https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_23/GRCh38.primary_assembly.genome.fa.gz
echo GENOME OK; gunzip -kf GRCh38.primary_assembly.genome.fa.gz; zcat ~/data/mesothelioma/ref/gencode.v23.annotation.gtf.gz > v23.gtf
mkdir -p star; ~/code/platform-footprint/env/bin/STAR --runMode genomeGenerate --runThreadN 16 --genomeDir star --genomeFastaFiles GRCh38.primary_assembly.genome.fa --sjdbGTFfile v23.gtf --sjdbOverhang 100 > ../logs/index.log 2>&1 && echo INDEX OK
echo SETUPDONE
