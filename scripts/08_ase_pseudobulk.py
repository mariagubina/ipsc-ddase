"""Read donor matrices in either orientation; match cells by ID, never by order.
Process one donor at a time; original QC metadata is the cell inclusion list.
"""
from common import *
import itertools
cells=read('intermediate/cells.tsv',dtype={'cell':str,'line':str,'donor_id':str}); selected=cells[['line','donor_id']].drop_duplicates()
if not Path(C['ase_manifest']).exists():
    paths=[str(p) for p in Path(C['ase_dir']).rglob('*') if p.is_file() and not p.name.startswith('.')]
    # File naming is not assumed to be authoritative. Propose matches for review.
    rows=[]
    for r in selected.itertuples():
        matches=[p for p in paths if re.search(r'(?<![A-Za-z0-9])'+re.escape(r.line)+r'(?![A-Za-z0-9])',p)]
        alt=[p for p in matches if re.search(r'(^|[_.-])alt(?:ernative)?([_.-]|$)',Path(p).name,re.I)]
        total=[p for p in matches if re.search(r'(^|[_.-])total([_.-]|$)',Path(p).name,re.I)]
        rows.append([r.line,alt[0] if len(alt)==1 else '',total[0] if len(total)==1 else ''])
    write(pd.DataFrame(rows,columns=['line','alt_file','total_file']),'results/qc/ase_manifest_to_review.tsv')
    stop('Review proposed ASE file pairs against results/qc/ase_files.txt; save as '+C['ase_manifest'])
man=read(C['ase_manifest'],dtype=str); require_columns(man,['line','alt_file','total_file'],'ASE manifest'); unique(man,['line'],'ASE manifest')
man=man.dropna(subset=['alt_file','total_file']).merge(selected,on='line',validate='one_to_one');
if man.empty: stop('No matched ASE file pairs')

def load_matrix(path, wanted):
    # Inspect the delimiter and identifiers before reading; data are nonnegative integers.
    with open_text(path) as f: header=f.readline(); sep='\t' if '\t' in header else ','
    x=pd.read_csv(path,sep=sep,index_col=0,compression='infer'); x.index=x.index.map(str); x.columns=x.columns.map(str)
    if not x.index.is_unique or not x.columns.is_unique: raise ValueError(f'{path}: duplicate matrix IDs')
    row_hits=len(set(x.index)&wanted); col_hits=len(set(x.columns)&wanted)
    if row_hits and col_hits: raise ValueError(f'{path}: ambiguous orientation')
    if row_hits: x=x.T
    if not (set(x.columns)&wanted): raise ValueError(f'{path}: no matched cell IDs; inspect metadata')
    x=x.loc[:,[c for c in x.columns if c in wanted]]
    v=[variant(i) for i in x.index]; valid=[i is not None and autosome(i.split('_')[0]) for i in v]
    if not any(valid): raise ValueError(f'{path}: no recognized variant IDs')
    x=x.loc[valid].copy(); x.index=[i for i,k in zip(v,valid) if k]
    if not x.index.is_unique: raise ValueError(f'{path}: duplicate normalized variants')
    # Validate observed counts while preserving missing values.
    a = x.to_numpy(dtype=float)
    observed = a[~np.isnan(a)]

    if (
        not np.isfinite(observed).all()
        or (observed < 0).any()
        or (observed != np.floor(observed)).any()
    ):
        raise ValueError(f'{path}: invalid allele counts')

    return x

outputs=[]; audit=[]
for i, r in enumerate(man.itertuples(), start=1):
    print(
        f'[{i}/{len(man)}] Processing {r.line}',
        flush=True
    )
    m=cells[cells.line==r.line]; wanted=set(m.cell)
    alt=load_matrix(r.alt_file,wanted); total=load_matrix(r.total_file,wanted)
    # Refuse mismatches instead of treating absent counts as zeros.
    if set(alt.index)!=set(total.index) or set(alt.columns)!=set(total.columns): 
        raise ValueError(f'{r.line}: ALT/TOTAL axes differ')
    total = total.loc[alt.index, alt.columns]

    # ALT and TOTAL must have identical missingness patterns.
    if not np.array_equal(
        alt.isna().to_numpy(),
        total.isna().to_numpy()
    ):
        raise ValueError(
            f'{r.line}: ALT/TOTAL missingness patterns differ'
        )

    # Jointly missing entries contribute no observed reads.
    alt = alt.fillna(0).astype('int64')
    total = total.fillna(0).astype('int64')

    if (alt.to_numpy() > total.to_numpy()).any():
        raise ValueError(f'{r.line}: ALT > TOTAL')
    for day,sub in m.groupby('day'):
        ids=[i for i in sub.cell if i in alt.columns]; audit.append([r.donor_id,day,len(sub),len(ids)])
        if len(ids)<Q['min_cells']: continue
        a=alt[ids].sum(axis=1); n=total[ids].sum(axis=1); support=(total[ids]>0).sum(axis=1)
        z=pd.DataFrame({'variant_id':a.index,'alt_reads':a.values,'total_reads':n.values,'n_covering_cells':support.values})
        z=z[z.total_reads>=Q['min_depth']].copy(); z['ref_reads']=z.total_reads-z.alt_reads; z['donor_id']=r.donor_id; z['day']=day; z['sample_id']=sub.sample_id.iloc[0]; outputs.append(z)
write(pd.DataFrame(audit,columns=['donor_id','day','metadata_cells','ase_cells']),'results/qc/ase_cell_overlap.tsv')
if not outputs: stop('No pseudobulk ASE observations passed QC')
pb=pd.concat(outputs,ignore_index=True); unique(pb,['donor_id','day','variant_id'],'ASE pseudobulk'); write(pb,'intermediate/ase_pb.tsv')
print('ASE pseudobulk rows:',len(pb))
