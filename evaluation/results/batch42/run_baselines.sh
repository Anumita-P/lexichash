#!/bin/bash
# real-read baselines: official minimap2 2.31 and Mash 2.3 on the 12 E. coli real-read sets, as sequenced (mixed) and forward copy (fwd)
D=/mnt/user-data/uploads/lexichash/real_reads_out; MM=/tmp/relchk/minimap2-2.31_x64-linux/minimap2; MS=/tmp/relchk/mash-Linux64-v2.3/mash
OUT=/home/claude/b42/runs; cd /home/claude/lexichash
for name in "$@"; do
  for v in mixed fwd; do
    if [ $v = mixed ]; then R=$D/${name}_reads.fasta; G=$D/${name}.txt; else R=$D/${name}_fwd_reads.fasta; G=$D/${name}_fwd.txt; fi
    [ -s $OUT/mm2_${name}_$v.csv ] || python3 evaluation/baseline_minimap2.py run --minimap2 $MM --fasta $R --gt $G --name ${name}_$v --threads 1 --out $OUT/mm2_${name}_$v.csv > $OUT/log_mm2_${name}_$v.txt 2>&1
    [ -s $OUT/mash_${name}_$v.csv ] || python3 evaluation/baseline_mash.py --mash $MS --fasta $R --gt $G --name ${name}_$v --threads 1 --out $OUT/mash_${name}_$v.csv > $OUT/log_mash_${name}_$v.txt 2>&1
    echo "$name $v done $(date +%T)"
  done
done
