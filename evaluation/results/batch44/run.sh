#!/bin/bash
U=/tmp/LexicHash_upstream; F=/home/claude/work/sjs/repo/filtered_fasta/NCTC2218_reads.fasta
cd $U
for rc in rc norc; do
  flag=""; [ $rc = norc ] && flag="--no_rc"
  python3 run_module.py --out /tmp/repro2218/lh_$rc --fasta $F --method lexichash --n_hash 100 $flag --n_cpu 1 > /tmp/repro2218/lh_$rc.log 2>&1
  python3 run_module.py --out /tmp/repro2218/mh_$rc --fasta $F --method minhash --k 12 --n_hash 100 $flag --n_cpu 1 > /tmp/repro2218/mh_$rc.log 2>&1
  echo "$rc done $(date +%T)"
done
