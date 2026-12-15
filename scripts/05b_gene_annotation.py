"""Build strand-aware promoter and exonic BED files from Ensembl release 75.
Gene-level TSS is the outermost annotated TSS, one per gene; no enhancer assignment.
"""
from common import *
import subprocess
records=[]; exons=[]
with open_text(C['gtf']) as f:
    for line in f:
        if line.startswith('#'): continue
        c,_,kind,start,end,_,strand,_,attrs=line.rstrip('\n').split('\t')
        c=chrom(c)
        if not autosome(c) or kind not in ('gene','exon'): continue
        attr=dict(re.findall(r'(\w+) "([^"]*)";',attrs)); gene=attr.get('gene_id'); symbol=attr.get('gene_name',gene)
        if not gene or attr.get('gene_biotype',attr.get('gene_type'))!='protein_coding': continue
        if Q['exclude_hla'] and symbol.startswith('HLA-'): continue
        a,b=int(start),int(end)
        if kind=='gene':
            tss=a if strand=='+' else b
            lo,hi=(tss-Q['promoter_upstream'],tss+Q['promoter_downstream']) if strand=='+' else (tss-Q['promoter_downstream'],tss+Q['promoter_upstream'])
            records.append([c,max(0,lo-1),hi,gene,symbol,strand,tss])
        else: exons.append([c,a-1,b,gene])
if not records or not exons: stop('No protein-coding annotation records')
g=pd.DataFrame(records,columns=['chrom','start','end','gene_id','symbol','strand','tss']); unique(g,['gene_id'],'GTF genes')
write(g,'intermediate/genes.tsv')
g.iloc[:,:4].to_csv('intermediate/promoters.bed',sep='\t',header=False,index=False)
pd.DataFrame(exons).drop_duplicates().to_csv('intermediate/exons.bed',sep='\t',header=False,index=False)
# Match chromosome naming before bedtools; intersect clipped regions, not whole promoters.
p=pd.read_csv('intermediate/atac_hg19.bed',sep='\t',header=None,usecols=[0,1,2]); p[0]=p[0].map(chrom)
p.to_csv('intermediate/atac_numeric.bed',sep='\t',header=False,index=False)
with open('intermediate/accessible_promoters.bed','w') as f:
    subprocess.run(['bedtools','intersect','-a','intermediate/promoters.bed','-b','intermediate/atac_numeric.bed'],stdout=f,check=True)
if Path('intermediate/accessible_promoters.bed').stat().st_size==0: stop('No accessible promoters: check genome build and chromosome names')
