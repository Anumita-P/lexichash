# Self-test of the simulated-read reverse-complement pipeline (not a result for the paper)

One 1.5 Mb RANDOM genome (no repeats, no GC structure; seed 7), PBSIM3 with `ERRHMM-SEQUEL.model`, depth 4, simulation seed 1:
493 reads (mean 12.2 kb), 49.9% on the minus strand, 1,259 true pairs at theta >= 0.2, 49.4% of them opposite-strand.
Scorer ablation: 3 scorer seeds, 500 masks, alpha 5, `evaluation/scorer_ablation.py`; summary made by `evaluation/summarize_sim_rc.py`.

What it shows: the pipeline works end to end, the strand labels agree with the independent k-mer estimate of
`evaluation/strand_composition.py` (100% on decided pairs), and `rc_strand_aware` gives identical scores on the mixed reads and on the
same reads turned to one strand (as it must). Because the genome is random, the numbers say nothing about real genomes: do not cite them.
Real genomes are run with `hpc/submit_simulate.sh` (see `hpc/README.md`, part D).
