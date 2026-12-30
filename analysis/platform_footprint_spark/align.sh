#!/usr/bin/env bash
# read-level metrics: STAR (GENCODE v23, hg38) on the first 10 M pairs of each library, then 4 M uniquely mapped pairs are profiled and all are counted per exon. Three workers, one lock per library.
cd ~/data/platform-footprint; export E=~/code/platform-footprint/env/bin T=~/data/open-patients/.tools-sra/bin O=~/data/open-patients; mkdir -p out/read fqc; rm -rf work/star_*
go(){ n=$1; a=$2; b=$3; [ -s out/read/$n.json ] && return; W=work/star_$n; mkdir $W 2>/dev/null || return
  $E/STAR --runThreadN 6 --genomeDir ref/star --readFilesIn $a $b --outSAMtype BAM Unsorted --outFileNamePrefix $W/ --outFilterMultimapNmax 20 --outSAMattributes NH HI AS nM --twopassMode None --alignIntronMax 500000 --alignMatesGapMax 500000 --genomeLoad LoadAndKeep > logs/star_$n.log 2>&1 || { echo "STARFAIL $n"; return; }
  cp $W/Log.final.out out/read/$n.star.txt; $E/python ~/code/platform-footprint/readlevel.py run $W/Aligned.out.bam out/read/$n.json >> logs/readlevel.log 2>&1 && echo "OK $n $(date +%T)" || echo "RLFAIL $n"; rm -rf $W; }
gz(){ [ -s out/read/$1.json ] && return; for m in 1 2; do zcat ${@:$((m+1)):1} | head -40000000 > fqc/$1_$m.fastq; done; go $1 fqc/$1_1.fastq fqc/$1_2.fastq; rm -f fqc/$1_*; }
sr(){ [ -s out/read/$1.json ] && return; $T/fastq-dump -X 10000000 --split-files --skip-technical -O fqc $2 > logs/$1.dump 2>&1; r=$(basename $2 .sra); go $1 fqc/${r}_1.fastq fqc/${r}_2.fastq; rm -f fqc/${r}_*; }
pr(){ go $1 fq/$1_1.fastq fq/$1_2.fastq && rm -f fq/$1_*; }
export -f go gz sr pr
{ echo "gz case $HOME/data/mesothelioma/raw/RNA_CASE_S25.R1.fastq.gz $HOME/data/mesothelioma/raw/RNA_CASE_S25.R2.fastq.gz"
  echo "gz pancreatic $O/popvax-yash-TN25-112103/R1.fastq.gz $O/popvax-yash-TN25-112103/R2.fastq.gz"; echo "gz rectal $O/youngcrc-caris-primary/R1.fastq.gz $O/youngcrc-caris-primary/R2.fastq.gz"
  for r in SRR30758321 SRR30758319 SRR30758317; do echo "sr prostate_$r $O/PRJNA1163704-prostate/$r.sra"; done
  for r in SRR13448218 SRR13448220 SRR13448222 SRR13448224 SRR13448227 SRR13448229 SRR13448233 SRR13448235; do echo "sr thyroid_$r $O/PRJNA692614-thyroid/$r.sra"; done
  for r in $(cat align.txt); do echo "pr $r"; done; } | xargs -P 4 -I{} bash -c "{}"
$E/STAR --genomeLoad Remove --genomeDir ref/star > /dev/null 2>&1; echo ALIGNDONE $(ls out/read/*.json | wc -l)
