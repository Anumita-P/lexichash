# Running the remaining LexicHash experiments on the HPCE Aqua cluster

Everything here is plain bash that submits PBS jobs with `qsub`. **Nothing was run on Aqua itself**: the scripts were
tested locally with a stand-in for `qsub` (`hpc/tests/test_hpc_scripts.sh`). The queue names, PBS flavour, module names and
node size of Aqua could not be checked from outside, so they are collected in ONE file, `hpc/site.env`, that you edit once.

## What gets run

| Workflow | Question it answers | Jobs |
|---|---|---|
| A. `submit_nctc.sh` | Do the scorer results hold on the other 40 NCTC data sets (resolve item 11)? | 1 job per data set, 8 cores, 3 seeds |
| B. `submit_ecoli.sh` | Runtime and memory against the paper (resolve item 2) | 1 prepare job, then 1 job per (method, size), one CPU on a whole node (`cpp_tN` = C++ with N threads, wall-time scaling) |
| C. `job_cmd.sh` | Anything else: more seeds for P. falciparum or the NCTC1080 reverse-complement runs, mask strategies and multi-scale on other data sets | any command |

## Before the first job (10 minutes)

1. Log in (needs the VPN or the campus network): `ssh be22b004@aqua.iitm.ac.in -p 40826`
2. Cluster settings: `hpc/site.env` is already set for Aqua (checked on 2 Dec 2026): PBS Pro 19.2.5 (`PBS_FLAVOUR=pbspro`, resources written as `select=1:ncpus=N:mem=M`), nodes of 40 cores and about 190 GB (`NODE_CORES=40`), queues `small8`, `small20`, `small40` chosen automatically from the number of cores asked for (`PBS_QUEUE_MAP`; set `PBS_QUEUE=<name>` to force one queue; `workq` is stopped). Only change `PBS_EXTRA` if the cluster asks for an account (`-A ...`). On the login shell `qstat` is an alias for `qstat -anu be22b004`: write `\qstat -q` (backslash) to use other options.
   - `MODULES`: already set from `module avail` on Aqua (2 Dec 2026): `gcc13.3.0 anaconda3_2024.10` (g++ with C++17/OpenMP; python 3.12 with numpy, pandas, scipy, scikit-learn, matplotlib). `MODULES=" "` in the environment turns module loading off.
   - walltimes: lower them if the queue has a shorter limit
3. Get the code and set up (login node, light work only):
   ```
   cd ~ && git clone https://github.com/Anumita-P/lexichash.git lexichash && cd lexichash && git checkout hpc-scripts
   nano hpc/site.env
   bash hpc/setup_env.sh      # python venv, packages, sparse clone of the 41 NCTC data sets (1 GB), checks g++ and zlib
   quota
   ```
   Expect `reads: 41 fasta, ground truths: 41`. The E. coli data need about 5 GB, so check `quota` first.
4. Look at what `qsub` will receive without submitting anything: `DRY_RUN=1 bash hpc/submit_nctc.sh --limit 1`.

### No internet on the login node
Do the downloads on your laptop and copy them: `tar czf sjs.tar.gz --exclude=.git sjs` on the laptop (the fasta files compress about 4x), `scp -P 40826 sjs.tar.gz be22b004@aqua.iitm.ac.in:` and `tar xzf sjs.tar.gz` on Aqua (the sparse clone), and
`scp -P 40826 SRR11434956_subreads.fastq.gz be22b004@aqua.iitm.ac.in:ecoli_data/` (create the folder first). For python
packages: on a machine with the same Python version run `pip download -r hpc/requirements.txt -d wheels`, copy `wheels/`, then
`pip install --no-index --find-links wheels -r hpc/requirements.txt` inside the venv.

## A. NCTC data sets
```
# first a small test: one data set, check the result, then everything
bash hpc/submit_nctc.sh --only "NCTC1080" --seeds "1"
qstat -an                                   # state of your jobs; qdel JOBID cancels one
bash hpc/submit_nctc.sh                     # all 41 (data sets with results are skipped, so it is safe to repeat)
bash hpc/submit.sh job_nctc_summary.sh nctc_summary 1 00:30:00 ALPHAS=5     # when the jobs are done
```
Options: `--evals "scorer mask multiscale minhash"` (default `scorer`; `minhash` is the MinHash baseline of `evaluation/minhash_baseline.py`, k = 10 12 14 16 20 times seeds 1-3, about 10-15 minutes per data set on 8 cores, results in `~/lh_results/minhash_nctc/`; multi-scale needs about 7 minutes per seed per data set on 2
cores), `--seeds "1 2 3"`, `--alphas "5"`, `--n-hash 500`, `--cpus 8`, `--walltime 04:00:00`, `--force`, `--limit N`.
Results: `~/lh_results/multi_nctc/multi_dataset_summary.md` (tables), `multi_dataset_long.csv`, `multi_dataset_auprc.png`, and the
per-data-set files in `runs/`. Logs: `~/lh_logs/nctc_<name>.out` and `.err`.

## B. E. coli runtime benchmark
```
bash hpc/submit_ecoli.sh                                  # prepare + C++ and Python LexicHash, 7 sizes
bash hpc/submit_ecoli.sh --methods py_minhash --sizes "10000 30000 50000"   # the paper's baseline, small sizes first
bash hpc/submit_ecoli.sh --methods "cpp_t4 cpp_t8 cpp_t16 cpp_t40" --sizes 126923 --skip-prepare   # C++ thread scaling of the wall time
bash hpc/submit_ecoli.sh --methods "py_lexichash_t4 py_lexichash_t8 py_lexichash_t16 py_lexichash_t40" --sizes 126923 --skip-prepare   # the same for the original Python package (multiprocessing.Pool)
bash hpc/submit.sh job_ecoli_summary.sh ec_summary 1 00:30:00             # when they are done
```
- The prepare job downloads the FASTQ if it is not in `~/ecoli_data/`. Checked on 2 Dec 2026: the Aqua login node cannot reach the ENA server
  (connection timed out; GitHub was also unreachable at that time), so download it on a laptop and copy it:
  `scp -P 40826 SRR11434956_subreads.fastq.gz be22b004@aqua.iitm.ac.in:ecoli_data/` (2.3 GB, about 20 minutes). It keeps the reads with average error rate below 0.3 and prints the count next to the paper's 113,378 (the ENA file
  has 196,049 reads and 126,923 remain, so the counts differ from the paper; this is already known).
- Each (method, size) is its own job on a whole node (`--exclusive`, or `--shared` for one core) so that nothing else runs next to it;
  a whole-node job asks for 180 GB (`ECOLI_EXCL_MEM`), so a large size cannot be killed by a memory limit.
- Aqua limits the jobs per user (about 20 queued plus running): when `qsub` refuses, the script stops quietly and says so. Run the same
  command again later; finished runs are skipped and runs that are still queued or running are not submitted twice
  (their job ids are in `~/lh_logs/ecoli_jobs/`).
  The program itself uses one CPU, like the paper's single-CPU numbers. Timing is CPU time (user + system) and peak memory of the child
  process; the node name is recorded in each row.
- The Python MinHash baseline is quadratic: allow `WALL_ECOLI_PYMH` (72 h by default). If the queue limit is shorter, run only the small sizes and
  say so in the paper.
- Results: `~/ecoli_data/runtime_summary.md`, `runtime_scaling.png`, one csv per job in `~/ecoli_data/results/`. Your laptop numbers can be added
  to the same table by copying `runtime_results.csv` there.
- **Do not let the laptop sleep during a laptop run** (the earlier laptop row with a 51-hour wall time); on the cluster this cannot happen.

## C. Anything else
```
# P. falciparum, 8 seeds, reverse complements for all seeds (the existing run has only 2 seeds)
bash hpc/submit.sh job_cmd.sh pf_8seeds 8 06:00:00 LH_CMD='python3 evaluation/scorer_ablation.py --cpp-bin "$LH_BIN" \
  --fasta LexicHash-main/data/p_falciparum/reads.fasta.gz --gt LexicHash-main/data/p_falciparum/ground_truth.txt \
  --n-hash 200 --seeds 1 2 3 4 5 6 7 8 --rc-seeds 1 2 3 4 5 6 7 8 --alphas 2 5 10 --no-all-pairs \
  --out $HOME/lh_results/scorer_ablation_Pfalciparum_8seeds'

# NCTC1080 with reverse complements for 5 seeds (the existing run has 1)
bash hpc/submit.sh job_cmd.sh n1080_rc 8 12:00:00 LH_CMD='python3 evaluation/scorer_ablation.py --cpp-bin "$LH_BIN" \
  --fasta LexicHash-main/data/NCTC1080/NCTC1080_reads.fasta.gz --gt LexicHash-main/data/NCTC1080/NCTC1080_daligner_ground_truth.txt \
  --seeds 1 2 3 4 5 --rc-seeds 1 2 3 4 5 --alphas 5 --out $HOME/lh_results/scorer_ablation_NCTC1080_rc5'
```
`job_cmd.sh` builds the binary on the node (`$LH_BIN`) and runs your command line from the repository root. Make the
core count in the submit line (`8`) match the work: the C++ program and `multiscale_eval.py` use as many threads as requested.

## D. Simulated reads for the reverse-complement test (PBSIM3)
The 41 NCTC sets are single-strand, so the reverse-complement settings need data with known strands: reads are simulated from reference
genomes (both strands, exact truth from positions; `evaluation/simulate_reads.py`). For every (genome, simulation seed) one job simulates the reads,
also writes the same reads turned to the reference strand (single-strand control), and runs `scorer_ablation.py` on both.
```
# on the Mac: PBSIM3 source and the reference genomes (the login node cannot reach GitHub or NCBI)
git clone https://github.com/yukiteruono/pbsim3
scp -P 40826 -r pbsim3 be22b004@aqua.iitm.ac.in:
ssh -p 40826 be22b004@aqua.iitm.ac.in mkdir -p sim_genomes
scp -P 40826 ecoli.fa pfalciparum.fa ... be22b004@aqua.iitm.ac.in:sim_genomes/      # *.fa, *.fasta or *.fna; file name = data set name
# on Aqua (login node):
bash hpc/build_pbsim.sh                                  # compiles ~/pbsim3 into ~/pbsim_bin/pbsim (a few seconds)
DRY_RUN=1 bash hpc/submit_simulate.sh                    # shows the jobs: one per genome x simulation seed 1 2 3
bash hpc/submit_simulate.sh                              # depth 3, 3 scorer seeds, 500 masks, alpha 5 (see --help in the file header)
# when finished (about 30-60 min per job for 1,500-2,000 reads):
python3 evaluation/summarize_sim_rc.py --sim-dir ~/lh_results/sim_rc --out ~/lh_results/sim_rc_summary
```
Results go to `~/lh_results/sim_rc/` (small files only; the simulated FASTA files stay in scratch and are reproducible from genome + seed). Re-running
the same command skips finished pairs. `--method sample --sample real.fastq` takes read lengths and qualities from a real read file instead of the
SEQUEL error model. Test locally: `PBSIM=<exe> PBSIM_DATA=<pbsim3/data> SJS_DIR=... LH_PREBUILT=... bash hpc/tests/test_hpc_scripts.sh`.

## E. Depth 1 and larger candidate pools (batch 30)
```bash
# simulations at depth 1 for every genome in ~/sim_genomes, pools at alpha 5, 10 and 20, into ~/lh_results/sim_rc_depth1
DRY_RUN=1 bash hpc/submit_simulate.sh --depth 1 --alphas "5 10 20" --out-dir sim_rc_depth1 --walltime 12:00:00
bash hpc/submit_simulate.sh --depth 1 --alphas "5 10 20" --out-dir sim_rc_depth1 --walltime 12:00:00
```
`--out-dir` keeps these results apart from `sim_rc` (depth 3); finished (genome, seed) pairs in that folder are skipped.

## F. Real-read sets (made on the Mac with evaluation/prepare_long_reads.py)
```bash
# copy the folder of sets from the Mac first: scp -P 40826 -r ~/lexichash/real_reads_out be22b004@aqua.iitm.ac.in:~/
DRY_RUN=1 bash hpc/submit_real.sh --sets-dir ~/real_reads_out --alphas "5 10 20"
bash hpc/submit_real.sh --sets-dir ~/real_reads_out --alphas "5 10 20"
```
One job per set (`NAME_reads.fasta` + `NAME.txt` and the `_fwd` copies); results in `~/lh_results/real_reads`; `--only "PREFIX ..."` limits the sets.
Test locally: `LH_PREBUILT=<binary> REAL_SET_DIR=<folder> REAL_SET=<NAME> bash hpc/tests/test_real_and_outdir.sh`.

## G. Seed-paper experiments (batch 31; plan and decision rules in `evaluation/PLAN_batch31.md`)
```bash
git checkout seed-paper-experiments && git pull origin seed-paper-experiments     # or main, after the merge
# 1. a few-minute check of the whole chain (150 reads, 50 masks): every task, tiny size
DRY_RUN=1 bash hpc/submit_batch31.sh --task e1
bash hpc/submit_batch31.sh --task e1 --small --seeds "1"
# 2. the real runs (results in ~/lh_results/batch31/<task>/)
bash hpc/submit_batch31.sh --task e1                                    # pair-level error curves, 1 job
bash hpc/submit_batch31.sh --task e2   --genome ~/sim_genomes/ecoli.fa  # error type at fixed total error, 3 jobs (one per simulation seed)
bash hpc/submit_batch31.sh --task e3sim --genome ~/sim_genomes/ecoli.fa # homopolymer share q, 3 jobs
bash hpc/submit_batch31.sh --task e3nctc                                # raw / hpc / cap2 on the 41 NCTC sets, 41 jobs (rerun if the per-user job limit stops it)
bash hpc/submit_batch31.sh --task e3real --sets-dir ~/real_reads_out    # HiFi and Nanopore sets (the _fwd copy of each)
bash hpc/submit_batch31.sh --task e4nctc                                # edit-tolerant match on the NCTC sets
bash hpc/submit_batch31.sh --task e4sim --genome ~/sim_genomes/ecoli.fa # edit-tolerant match on simulated sets, 3 jobs
# 3. when finished: tables from the per-job files, then pack and copy home (see below)
python3 evaluation/reduction_study.py summary --out-dir ~/lh_results/batch31/e3        # also for e2, nctc, real
python3 evaluation/pair_error_curves.py summary --out ~/lh_results/batch31/e1/pair_curves
bash hpc/collect.sh
```
Without `--genome` the simulated sets use a random 1.2 Mb genome (no repeats); with it, 1.2 Mb windows of that genome. `--only "NAME ..."` limits the NCTC
and real-read tasks, `--sims "1 2"` the simulation seeds, `--modes "raw hpc"` the reductions, `--small` runs the tiny version of any task.
Read FASTA files stay in scratch (they are reproducible from the seeds). Test locally: `LH_PREBUILT=<binary> bash hpc/tests/test_batch31.sh`.

## H. The LexicHash authors' original MinHash (batch 34; for the baseline table)
```bash
# on the Mac: copy the untouched upstream code (commit 39eb919) once
bash tools/push_to_aqua.sh --copy ~/lexichash/LexicHash_upstream_39eb919.tgz
# on Aqua
cd ~ && tar xzf LexicHash_upstream_39eb919.tgz && (cd LexicHash_upstream && git rev-parse --short HEAD)    # must print 39eb919 (Aqua git is too old for -C)
cd ~/lexichash
DRY_RUN=1 bash hpc/submit_orig.sh          # 4 jobs of about 10 data sets, 20 cores each
bash hpc/submit_orig.sh
```
Each job runs MinHash with 100 hash functions for k = 7..16 (the range of the LexicHash paper) on its data sets; results in
`~/lh_results/original/<data set>.csv`. A rerun skips finished (method, hashes, k) rows. About 27 CPU-hours in all.

## Getting the results home
```
bash hpc/collect.sh                         # on the cluster: packs csv/md/png (no FASTA) into ~/lh_results_<date>.tar.gz
scp -P 40826 be22b004@aqua.iitm.ac.in:lh_results_*.tar.gz .      # on your laptop, over the VPN
```
Scratch files of finished jobs are deleted after 7 days by the cluster; the scripts keep results in `~/lh_results` and `~/ecoli_data`,
which are not auto-deleted, but clean up large files (`~/ecoli_data/*.fasta`, `*.fastq.gz`) when you are done.

## Files
`site.env` settings · `submit.sh` generic submitter · `common.sh`, `lib.sh` shared job set-up · `setup_env.sh` one-time set-up ·
`submit_nctc.sh`, `job_nctc.sh`, `job_nctc_summary.sh` · `submit_ecoli.sh`, `job_ecoli_prepare.sh`, `job_ecoli_run.sh`,
`job_ecoli_summary.sh` · `submit_simulate.sh`, `job_simulate.sh`, `build_pbsim.sh` · `submit_batch31.sh`, `job_batch31.sh` · `job_cmd.sh` · `collect.sh` · `tests/test_hpc_scripts.sh`, `tests/fake_qsub.sh`.

## Known limits
- Untested on Aqua itself: directive syntax, module names, whether compute nodes can reach the internet, and the real queue limits.
  The first thing to do is the one-data-set test in A.
- The jobs compile `mycode/lexic_hash.cpp` on the compute node with `-march=native`; if a node lacks OpenMP or zlib headers the job
  stops with the compiler message in `~/lh_logs/<job>.err`.
- `-v` variable values go through a small file in `~/lh_logs`, so spaces and commas in `LH_CMD` are safe; file names with spaces in paths are not.
