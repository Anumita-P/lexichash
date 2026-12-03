# E. coli runtime benchmark on Aqua (resolve item 2)

`runtime_summary.md` is the output of `evaluation/ecoli_runtime_benchmark.py summary`, copied from Aqua on 3 Dec 2026.
Set-up: SRR11434956 (PacBio RS II) filtered to average error rate below 0.3 (196,049 reads, 126,923 kept; the paper has 144,238 and 113,378),
nested random subsets (seed 1), 100 masks, alpha 5, C++ min_k 16 / max_k 32, one CPU per run unless stated, whole Aqua node (40 cores, 180 GB) per
job, CPU time and peak memory from the kernel's accounting of the child process. The 126,923 request gave 126,620 reads of at least 32 bases.
The Python package was also run with 4, 8, 16 and 40 processes (`py_lexichash_tN`, `hpc/README.md` part B). Not yet run: the Python MinHash baseline.
The C++ 90,000-read run has wall time 71.7 min against 59.9 CPU-min (all other sizes: wall within 1.2 min of CPU); likely a busy node. Do not use that wall time.
Memory is whole-process peak resident size and cannot be compared with the paper's 515.7 MB (the Python run needs 492 MB at 10,000 reads here).
