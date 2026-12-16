"""Stage 2 input: per-key step-1 tables (real MAXY, clusters) for the non-NCTC runs, which step 1 did not save. Same code as
step 1 (step1_noref.analyse_one); the benchmark-truth column is left empty (not used by Stage 2). Checked per run against the
committed step-1 padding counts.

  python3 stage2_keytables.py
"""
import csv, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import step1_noref as S1n  # noqa: E402
import stage1_edges as S  # noqa: E402

OUT = "/home/claude/ov/step1/keys"
RES = S.RES
REF = {"sim": "step4_sim_step1metrics.csv", "ecoli": "step4_ecoli_step1metrics.csv", "malaria": "step5_malaria_step1metrics.csv"}
ref = {}
for c, fn in REF.items():
    for r in csv.DictReader(open(os.path.join(RES, fn))):
        if r["gap"] == "500":
            ref[(r["dataset"], int(r["seed"]))] = r
for label, cohort, _k, _src, fa, d, s in S.runs():
    if cohort == "nctc":
        continue
    path = os.path.join(OUT, "%s_s%d.csv.gz" % (label, s))
    rows, key_tables, _tri = S1n.analyse_one(label, s, d, set(), 0.0)
    r500 = [r for r in rows if r["gap"] == 500][0]
    R0 = ref[(label, s)]
    ok = all(str(r500[k]) == R0[k] for k in ("P3_pool_keys_real_below_c", "pool_size", "value_mismatch"))
    if not ok:
        raise RuntimeError("%s s%d: step-1 values differ" % (label, s))
    S1n.write_gz(path, key_tables)
    print(label, s, "ok", flush=True)
