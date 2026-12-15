"""Audit QC-passing metadata; select one line and one batch per biological donor.
Selection is based on cell availability only, never on allelic ratios or TF effects.
"""
from common import *
m=read(C['metadata'], dtype=str); print('Metadata columns:', list(m.columns))
cols=C['metadata_columns']; require_columns(m,[cols[k] for k in ('cell','line','day','batch')],'metadata')
m=m.rename(columns={v:k for k,v in cols.items() if v is not None})
m=m[['cell','line','day','batch']+(['pseudotime'] if 'pseudotime' in m else [])].copy()
m['day']=pd.to_numeric(m.day.str.replace(r'^day\s*','',regex=True,case=False),errors='raise').astype(int)
assert m.day.isin([0,1,2,3]).all() and not m[['cell','line','batch']].isna().any().any()
unique(m,['cell'],'metadata')
write(m.groupby(['line','batch','day']).size().rename('n_cells').reset_index(),'results/qc/line_batch_day_counts.tsv')
if not Path(C['line_map']).exists():
    write(pd.DataFrame({'line':sorted(m.line.unique()),'donor_id':''}),'results/qc/line_map_to_review.tsv')
    stop('Review line_map_to_review.tsv; fill biological donor IDs and save as '+C['line_map'])
lm=read(C['line_map'],dtype=str); require_columns(lm,['line','donor_id'],'line_map'); unique(lm,['line'],'line_map')
if lm.donor_id.isna().any(): stop('Blank donor IDs in line map')
m=m.merge(lm[['line','donor_id']],on='line',how='inner',validate='many_to_one')

# Restrict trajectory selection to lines with available ASE.
if Path(C['ase_manifest']).exists():
    ase_man = read(C['ase_manifest'], dtype=str)
    available_lines = set(
        ase_man.dropna(
            subset=['alt_file', 'total_file']
        )['line']
    )

    m = m[m['line'].isin(available_lines)].copy()
    
# Choose the best line/batch trajectory with baseline and enough days; avoid mixing experiments.
a=m.groupby(['donor_id','line','batch','day']).size().rename('n').reset_index(); a=a[a.n>=Q['min_cells']]
s=a.groupby(['donor_id','line','batch']).agg(n_days=('day','nunique'),baseline=('day',lambda z:0 in set(z)),cells=('n','sum')).reset_index()
s=s[s.baseline & (s.n_days>=Q['min_timepoints'])].sort_values(['donor_id','n_days','cells','line','batch'],ascending=[True,False,False,True,True])
s=s.drop_duplicates('donor_id'); m=m.merge(s[['donor_id','line','batch']],on=['donor_id','line','batch'])
m=m.merge(a[['donor_id','line','batch','day']],on=['donor_id','line','batch','day']); m['sample_id']=m.donor_id+'__D'+m.day.astype(str)
if m.empty: stop('No qualifying trajectories')
write(m,'intermediate/cells.tsv'); write(s,'results/qc/selected_lines.tsv')
samp=m.groupby(['donor_id','line','batch','day','sample_id']).size().rename('n_cells').reset_index()
if 'pseudotime' in m:
    m['pseudotime']=pd.to_numeric(m.pseudotime,errors='coerce'); samp=samp.merge(m.groupby('sample_id').pseudotime.mean().reset_index(),on='sample_id')
write(samp,'intermediate/samples.tsv'); write(samp.pivot(index='donor_id',columns='day',values='n_cells').reset_index(),'results/qc/donor_day_matrix.tsv')
print(f'{samp.donor_id.nunique()} donors, {len(samp)} donor-days, {len(m)} cells')
