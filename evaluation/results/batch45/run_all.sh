#!/bin/bash
cd /home/claude/b45
W=/home/claude/lexichash/evaluation/retrieval_workload.py
run(){ python3 $W --bin /home/claude/b41/lh_sa --keyscore ./keyscore "$@" --out /home/claude/b45/out >> run_$PART.log 2>&1 || echo "FAIL $*" >> run_$PART.log; }
if [ "$PART" = a ]; then
  for f in $(ls /tmp/bl/gt/*.txt | sort | sed -n '1,21p'); do s=$(basename $f .txt); [ -s out/$s.json ] && continue
    run --fasta /home/claude/work/sjs/repo/filtered_fasta/${s}_reads.fasta --gt $f --name $s --kind CLR --rc 0 \
      --stored /home/claude/lexichash/evaluation/results/nctc41_aqua/runs/$s.csv --stored-setting no_rc; done
  run --fasta pf_reads.fasta --gt /home/claude/lexichash/LexicHash-main/data/p_falciparum/ground_truth.txt --name Pfalciparum_real --kind CLR_Pf --rc 1
else
  for f in $(ls /tmp/bl/gt/*.txt | sort | sed -n '22,41p'); do s=$(basename $f .txt); [ -s out/$s.json ] && continue
    run --fasta /home/claude/work/sjs/repo/filtered_fasta/${s}_reads.fasta --gt $f --name $s --kind CLR --rc 0 \
      --stored /home/claude/lexichash/evaluation/results/nctc41_aqua/runs/$s.csv --stored-setting no_rc; done
  for s in ecoli_hifi_w1 ecoli_hifi_w2 ecoli_hifi_w3 ecoli_hifi_h_w1 ecoli_hifi_h_w2 ecoli_hifi_h_w3 ecoli_ont_w1 ecoli_ont_w2 ecoli_ont_w3 ecoli_ont_h_w1 ecoli_ont_h_w2 ecoli_ont_h_w3; do
    [ -s out/$s.json ] && continue
    k=HiFi; case $s in *ont*) k=Nanopore;; esac
    run --fasta /mnt/user-data/uploads/lexichash/real_reads_out/${s}_reads.fasta --gt /mnt/user-data/uploads/lexichash/real_reads_out/$s.txt \
      --name $s --kind $k --rc 1 --stored /home/claude/aqua_pull_1209/lh_results/real_reads/${s}_mixed.csv --stored-setting rc_strand_aware; done
fi
echo ALLDONE >> run_$PART.log
