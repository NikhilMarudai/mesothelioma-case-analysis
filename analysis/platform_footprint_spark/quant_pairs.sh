#!/usr/bin/env bash
# public paired libraries (PRJNA1073545): first 10 M read pairs -> Salmon with the index and flags used for the patient; FASTQ kept only for the read-level subset.
# One queue only, and one lock per run: two queues sharing work/<run> corrupted each other on the first attempt.
cd ~/data/platform-footprint; export T=~/data/open-patients/.tools-sra/bin S=~/code/mesothelioma/env/bin/salmon REF=~/data/mesothelioma/ref
mkdir -p quant fq work logs
one(){ r=$1; [ -s quant/$r/quant.sf ] && exit 0; mkdir work/$r.lock 2>/dev/null || exit 0; n=0
  for a in 1 2 3; do rm -rf work/$r; mkdir -p work/$r
    $T/fastq-dump -X 10000000 --split-files --skip-technical -O work/$r https://sra-pub-run-odp.s3.amazonaws.com/sra/$r/$r > logs/$r.dump 2>&1 && [ -s work/$r/${r}_2.fastq ] && { n=1; break; }; sleep 10; done
  [ $n = 1 ] && { $S quant -p 5 -i $REF/salmon_v23 -l A -1 work/$r/${r}_1.fastq -2 work/$r/${r}_2.fastq --validateMappings --gcBias --seqBias -o work/$r/q > logs/$r.salmon 2>&1 && mv work/$r/q quant/$r && echo "OK $r $(date +%T)" || echo "QUANTFAIL $r"; } || echo "DUMPFAIL $r"
  if grep -qx $r align.txt; then mv work/$r/*.fastq fq/; fi; rm -rf work/$r work/$r.lock; }
export -f one; rm -rf work/*.lock; for pass in 1 2 3; do cat align.txt runs.txt | awk '!s[$1]++' | xargs -P 16 -I{} bash -c "one {}"; done; echo PAIRSDONE $(ls quant | wc -l)
