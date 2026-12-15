"""Assign phased heterozygous promoter SNPs and exonic reporters to genes."""
from common import *
import subprocess
g=read('intermediate/v3/xie/phased_hets.tsv',dtype={'chrom':str,'donor_id':str}); genes=read('intermediate/genes.tsv')
def overlap(df,bed,out):
    v=df[['chrom','pos','variant_id']].drop_duplicates().copy(); v.insert(1,'start',v.pos-1)
    v.to_csv('intermediate/v3/xie/query_variants.bed',sep='\t',index=False,header=False)
    p=subprocess.run(['bedtools','intersect','-a','intermediate/v3/xie/query_variants.bed','-b',bed,'-wa','-wb'],capture_output=True,text=True,check=True)
    from io import StringIO
    if not p.stdout: stop(f'No overlaps with {bed}')
    x=pd.read_csv(StringIO(p.stdout),sep='\t',header=None,usecols=[3,7]); x.columns=['variant_id','gene_id']; x=x.drop_duplicates(); write(x,out); return x
reg=g[g.is_reg]; rep=g[g.is_report]; regmap=overlap(reg,'intermediate/v3/xie/Xie_temporal.bed','intermediate/v3/xie/reg_map.tsv'); repmap=overlap(rep,'intermediate/exons.bed','intermediate/v3/xie/reporter_map.tsv')
# Ambiguous exonic reporters are excluded rather than attributing one read to multiple genes.
repmap=repmap[~repmap.duplicated('variant_id',keep=False)]; write(repmap,'intermediate/v3/xie/reporter_map.tsv')
a=reg.groupby('variant_id').agg(n_het=('donor_id','nunique'),rsid=('rsid','first'),chrom=('chrom','first'),pos=('pos','first'),ref=('ref','first'),alt=('alt','first')).reset_index(); a=a[a.n_het>=Q['min_het_donors']].merge(regmap,on='variant_id').merge(genes[['gene_id','symbol']],on='gene_id'); write(a,'intermediate/v3/xie/regulatory_snps.tsv')
if a.empty: stop('No common accessible promoter SNPs')
# Make a standards-compliant SNP VCF for motifbreakR. ID is our exact coordinate key.
with open('intermediate/v3/xie/regulatory_snps.vcf','w') as f:
    f.write('##fileformat=VCFv4.2\n##reference=GRCh37\n'); [f.write(f'##contig=<ID=chr{i}>\n') for i in range(1,23)]; f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n')
    for r in a.drop_duplicates('variant_id').sort_values(['chrom','pos']).itertuples(): f.write(f'chr{r.chrom}\t{r.pos}\t{r.variant_id}\t{r.ref}\t{r.alt}\t.\tPASS\t.\n')
