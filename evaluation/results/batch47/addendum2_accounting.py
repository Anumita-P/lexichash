# Batch 47 Addendum 2: sightings in seed-1 large groups that no null replicate forms, by label and junction share.
# Run after the batch-50 setup (setup_base, RP, INV) in batch50/batch50_self_pairs.py.
Gr, *_ = level_groups(S, n)
gdf = pd.read_csv('evaluation/results/batch46/groups.csv')   # same row order as Gr
nulls = []
for rep in (1, 2, 3):
    Ss = np.zeros((2 * n, M), np.uint64)
    for r, line in enumerate(open(f'{W}/b47/sk{rep}/sketches.txt')):
        Ss[r] = np.array(line.split(':', 1)[1].split(), dtype=np.uint64)
    Gs, *_ = level_groups(Ss, n); nulls.append({(x[0], x[1]) for x in Gs})
inany = np.array([(g[0], g[1]) in (nulls[0] | nulls[1] | nulls[2]) for g in Gr])

def near_j(i, q, w=300):
    x = INV[i]; return x is not None and min(x[1], x[2]) - w <= q <= max(x[1], x[2]) + w

js = np.array([np.mean([near_j(int(r % n), (int(POS[r, k]) + 7) if r < n else (L[int(r % n)] - int(POS[r, k]) - 8))
                        for r in mem]) for k, v, mem in Gr])
junc = js >= 0.5
gsz = gdf.sightings.values
acc = pd.DataFrame(dict(label=gdf.label.values, junction=junc, absent=~inany, s=gsz))
t = acc[acc.absent].groupby(['junction', 'label']).s.agg(['count', 'sum'])
t['share_of_absent'] = (t['sum'] / gsz[~inany].sum()).round(3)
t.to_csv('b47_absent_from_null_accounting.csv')
