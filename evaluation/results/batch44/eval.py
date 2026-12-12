import sys, glob, numpy as np
sys.path.insert(0,'/tmp/LexicHash_upstream')
from LexicHash.utils import metric_utils as M
from sklearn.metrics import average_precision_score, roc_auc_score
F='/home/claude/work/sjs/repo/filtered_fasta/NCTC2218_reads.fasta'
lens=[];cur=0
for line in open(F):
    if line.startswith('>'):
        if cur: lens.append(cur)
        cur=0
    else: cur+=len(line.strip())
lens.append(cur); lens=np.array(lens); n=len(lens)
gt_path='/tmp/bl/gt/NCTC2218.txt'
for run in sys.argv[1:]:
    aln=glob.glob(f'/tmp/repro2218/{run}/aln_*.tsv')
    if not aln: print(run,'missing'); continue
    rc = run.endswith('_rc')
    pred=M.get_pred_df(aln[0], one_idx=run.startswith('lh'))
    for th in (0.2,0.3):
        gt=M.get_gt_df(gt_path, lens, min_theta=th)
        for mode in (True, False):
            ov=M.get_overlaps(gt,[pred],n,rc=mode)
            y=ov[:,0]>0; s=ov[:,1]
            print(f'{run:8s} theta>{th} eval_rc={mode!s:5s} pairs={len(y)} true={y.sum()} AUPRC={average_precision_score(y,s):.3f} AUROC={roc_auc_score(y,s):.3f}')
