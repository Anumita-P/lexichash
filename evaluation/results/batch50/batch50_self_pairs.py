# Batch 50: self lines and both-strand truth pairs (P. falciparum). Cells as run on 13 Dec 2026.
# Needs pf_groups_analysis.py (setup_base, load_ref_paf) and the batch-49 PAF at {W}/ref/reads_vs_3d7.paf.
import itertools, collections, os
import numpy as np, pandas as pd
from scipy.stats import spearmanr
exec(open('evaluation/pf_groups/pf_groups_analysis.py').read())
base = setup_base(); globals().update(base)          # reads, L, n, idx, GT, W, ...
RP = load_ref_paf(f'{W}/ref/reads_vs_3d7.paf', idx)

def inv_info(i, min_ov=500):
    """Largest opposite-strand pair of alignments of read i on one chromosome overlapping > min_ov bp."""
    al = RP.get(i, []); best = None
    for a, b in itertools.combinations(al, 2):
        if a['chrom'] == b['chrom'] and a['strand'] != b['strand']:
            ov = min(a['te'], b['te']) - max(a['ts'], b['ts'])
            if ov > min_ov and (best is None or ov > best[0]):
                lo_, hi_ = (a, b) if a['qs'] < b['qs'] else (b, a)
                best = (ov, lo_['qe'], hi_['qs'])
    return best

INV = [inv_info(i) for i in range(n)]; dup = np.array([x is not None for x in INV])
anyopp = np.array([inv_info(i, 0) is not None for i in range(n)])

G = pd.read_csv(GT, sep=r'\s+', header=None, names=['i', 'j', 'a', 's'])
G['self'] = G.i == G.j
G['theta'] = G.a / (L[G.i.values] + L[G.j.values] - G.a)
SL = G[G.self]
print('self lines', len(SL), 'reads', SL.i.nunique(), dict(SL.s.value_counts()))
print('self length median', SL.a.median(), 'a/L median', np.median(SL.a / L[SL.i.values]))
selfreads = set(SL.i)
nod = [i for i in selfreads if not dup[i]]
print('self-line reads without duplicate', len(nod), 'unmapped', sum(i not in RP for i in nod), 'opp<=500', sum(anyopp[i] for i in nod))
pairs_ = [(INV[i][0], SL[SL.i == i].a.max()) for i in np.flatnonzero(dup) if i in selfreads]
print('Spearman span vs self length', spearmanr(*zip(*pairs_)).correlation, 'median ratio', np.median([b / a for a, b in pairs_]))

NS = G[~G.self].copy(); NS['lo'] = NS[['i', 'j']].min(axis=1); NS['hi'] = NS[['i', 'j']].max(axis=1)
T2 = NS[NS.theta >= 0.2]
strands = T2.groupby(['lo', 'hi']).s.nunique()
for name, ix in (('both', strands[strands == 2].index), ('single', strands[strands == 1].index)):
    a = np.array([dup[lo] for lo, hi in ix]); b = np.array([dup[hi] for lo, hi in ix])
    print(name, len(ix), 'any dup', np.mean(a | b), 'both dup', np.mean(a & b))
print('random: any', 1 - (1 - dup.mean())**2, 'both', dup.mean()**2)

ST = SL[SL.theta >= 0.2]
self_keys = set(zip(ST.i, ST.s))
print('self truth keys', len(self_keys), 'share of all positives', len(self_keys) / (len(self_keys) + 3568))

partners_any = collections.Counter(); partners_t = collections.Counter()
for lo, hi in set(zip(NS.lo, NS.hi)): partners_any[lo] += 1; partners_any[hi] += 1
for lo, hi in set(zip(T2.lo, T2.hi)): partners_t[lo] += 1; partners_t[hi] += 1
selfcnt = SL.groupby('i').size()
D = pd.DataFrame(dict(dup=dup, length=L, partners_any=[partners_any[i] for i in range(n)],
                      partners_truth=[partners_t[i] for i in range(n)],
                      self_lines=[int(selfcnt.get(i, 0)) for i in range(n)]))
print(D.groupby('dup').median()); print(D.groupby('dup').mean())
D.to_csv('read_table.csv', index_label='read')
