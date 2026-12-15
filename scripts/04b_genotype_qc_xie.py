"""Extract reliable phased heterozygotes at accessible promoters and ASE reporters.
Requires GRCh37 VCFs, one reviewed sample per donor. No imputation from RNA.
"""
from common import *
from bisect import bisect_right
import pysam
import argparse
import shutil
import subprocess
import multiprocessing as mp
import tempfile
import hashlib
import json
import time
from types import SimpleNamespace
from concurrent.futures import ProcessPoolExecutor, as_completed

parser = argparse.ArgumentParser()
parser.add_argument('--workers', type=int, default=4)
parser.add_argument('--limit', type=int, default=0)
parser.add_argument('--force', action='store_true')
args = parser.parse_args()

if args.workers < 1 or args.limit < 0:
    parser.error('Invalid workers or limit')

CACHE = Path('intermediate/v3/xie/genotype_by_donor')
CACHE.mkdir(parents=True, exist_ok=True)

m=read(C['genotype_manifest'],dtype=str).fillna(''); require_columns(m,['donor_id','vcf','vcf_sample','phase_mode','quality_field','genome'],'genotypes'); unique(m,['donor_id'],'genotypes')
ase = pd.read_csv(
    'intermediate/ase_pb.tsv',
    sep='\t',
    usecols=['donor_id', 'variant_id'],
    dtype=str
)
by_donor = ase.groupby('donor_id').variant_id.apply(set).to_dict()
del ase
# Merge accessible intervals per chromosome for fast membership tests.
bed=pd.read_csv('intermediate/v3/xie/Xie_temporal.bed',sep='\t',header=None,dtype={0:str}); intervals={}
for c,sub in bed.groupby(0):
    merged=[]
    for a,b in sorted(zip(sub[1],sub[2])):
        if merged and a<=merged[-1][1]: merged[-1][1]=max(b,merged[-1][1])
        else: merged.append([a,b])
    intervals[c]=([x[0] for x in merged],[x[1] for x in merged])
def accessible(c,pos):
    if c not in intervals: return False
    a,b=intervals[c]; i=bisect_right(a,pos-1)-1; return i>=0 and pos-1<b[i]

GENOTYPE_COLUMNS = [
    'donor_id', 'variant_id', 'chrom', 'pos',
    'ref', 'alt', 'rsid', 'gt', 'phase_block',
    'quality', 'is_reg', 'is_report'
]

AUDIT_COLUMNS = [
    'donor_id', 'ase_variants', 'matched_variants',
    'matched_het', 'phased_het_qc', 'concordance',
    'het_fraction', 'qc_fraction',
    'regulatory_het', 'pass'
]


def donor_signature(r):
    # Invalidate checkpoints when input files or
    # relevant settings have changed.
    paths = [
        Path(r.vcf),
        Path(r.vcf + '.tbi'),
        Path('intermediate/ase_pb.tsv'),
        Path('intermediate/v3/xie/Xie_temporal.bed'),
        Path(__file__),
        Path('scripts/common.py')
    ]

    return {
        'manifest': vars(r),
        'qc': Q,
        'files': {
            str(p): [p.stat().st_size, p.stat().st_mtime_ns]
            for p in paths
        }
    }


def make_regions(donor_id, output):
    # Start with accessible promoter intervals.
    regions = {}

    for c, (starts, ends) in intervals.items():
        regions[c] = list(zip(starts, ends))

    # Add every ASE reporter position for this donor.
    # Convert 1-based SNP coordinates to BED coordinates.
    for variant_id in by_donor[donor_id]:
        c, pos, ref, alt = variant_id.split('_')
        pos = int(pos)

        if autosome(c):
            regions.setdefault(c, []).append((pos - 1, pos))

    # Merge overlapping and adjacent intervals.
    # This avoids redundant indexed queries.
    with open(output, 'w') as f:
        for c in sorted(regions, key=int):
            merged = []

            for a, b in sorted(regions[c]):
                if merged and a <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], b)
                else:
                    merged.append([a, b])

            for a, b in merged:
                f.write(f'{c}\t{a}\t{b}\n')


def process_donor(r):
    started = time.monotonic()
    rows = []
    audit = []
    print(f'Processing {r.donor_id}', flush=True)
    if r.donor_id not in by_donor:
        raise RuntimeError(f'{r.donor_id}: no ASE observations')

    donor_dir = CACHE / r.donor_id
    donor_dir.mkdir(parents=True, exist_ok=True)

    genotype_file = donor_dir / 'genotypes.tsv'
    audit_file = donor_dir / 'qc.tsv'
    marker = donor_dir / 'complete.json'

    # Reuse completed results only if relevant inputs
    # and QC settings have not changed.
    signature = donor_signature(r)

    if not args.force and marker.exists():
        if (
            json.loads(marker.read_text()) == signature
            and genotype_file.is_file()
            and audit_file.is_file()
        ):
            print(f'{r.donor_id}: already completed', flush=True)
            return r.donor_id

    marker.unlink(missing_ok=True)

    if r.genome!='GRCh37' or r.phase_mode not in ('chromosome','PS'): stop(f'{r.donor_id}: verify genome/phase_mode')
    if Q['require_imputation_quality'] and not r.quality_field: stop(f'{r.donor_id}: choose verified INFO/FORMAT imputation quality field or explicitly change config')
    # Construct donor-specific query regions and extract
    # the corresponding records using the Tabix index.
    with tempfile.TemporaryDirectory(
        prefix='extract_', dir=donor_dir
    ) as tmp:

        region_file = Path(tmp) / 'regions.bed'
        subset_file = Path(tmp) / 'subset.bcf'

        make_regions(r.donor_id, region_file)

        subprocess.run([
            'bcftools', 'view',
            '-R', str(region_file),
            '--regions-overlap', '0',
            '-Ob',
            '-o', str(subset_file),
            r.vcf
        ], check=True)

        vf = pysam.VariantFile(str(subset_file))
    
    if r.vcf_sample not in vf.header.samples: stop(f'{r.donor_id}: VCF sample not found')
    if r.quality_field:
        scope,key=r.quality_field.split(':',1)
        if scope not in ('INFO','FORMAT') or key not in (vf.header.info if scope=='INFO' else vf.header.formats): stop(f'{r.donor_id}: invalid quality field')
    if 'GP' not in vf.header.formats:
        stop(f'{r.donor_id}: GP field missing')
    if 'IMP2' not in vf.header.info:
        stop(f'{r.donor_id}: IMP2 field missing')
    report=by_donor[r.donor_id]; found=set(); het=set(); good=set(); nr=0
    for v in vf:
        c=chrom(v.chrom)
        if not autosome(c) or len(v.ref)!=1 or not v.alts or len(v.alts)!=1 or len(v.alts[0])!=1 or any(a not in 'ACGT' for a in (v.ref,v.alts[0])): continue
        k=f'{c}_{v.pos}_{v.ref}_{v.alts[0]}'; is_report=k in report; is_reg=accessible(c,v.pos)
        if not (is_report or is_reg): continue
        s=v.samples[r.vcf_sample]; gt=s.get('GT')
        if is_report: found.add(k)
        if gt not in ((0,1),(1,0)): continue
        if is_report: het.add(k)
        if not s.phased or any(x!='PASS' for x in v.filter.keys()): continue
        # GP = P(0/0), P(0/1), P(1/1).
        gp = s.get('GP')

        if gp is None or len(gp) != 3:
            continue

        gp_het = gp[1]

        if gp_het is None or not np.isfinite(gp_het):
            continue

        if gp_het < float(np.float32(Q['min_het_gp'])):
            continue

        # IMP2 = allele frequency, info, certainty.
        imp = v.info.get('IMP2')

        if imp is None or len(imp) != 3:
            continue

        quality = imp[1]

        if quality is None or not np.isfinite(quality):
            continue

        if quality < float(np.float32(Q['min_imputation_r2'])):
            continue
        ps=s.get('PS') if 'PS' in vf.header.formats else None
        if r.phase_mode=='PS' and ps is None: continue
        phase=f'{c}:GLOBAL' if r.phase_mode=='chromosome' else f'{c}:{ps}'
        rows.append([r.donor_id,k,c,v.pos,v.ref,v.alts[0],v.id or '.',f'{gt[0]}|{gt[1]}',phase,quality,is_reg,is_report]); nr+=is_reg
        if is_report: good.add(k)
    vf.close()

    # Coordinate and allele compatibility.
    concord = len(found) / len(report) if report else 0

    # Heterozygosity is descriptive, not a donor exclusion rule.
    het_fraction = len(het) / len(found) if found else 0

    # Retention after genotype quality and phasing filters.
    qc_fraction = len(good) / len(het) if het else 0

    passed = (
        concord >= Q['min_genotype_concordance']
        and len(good) > 0
    )

    audit.append([
        r.donor_id, len(report), len(found),
        len(het), len(good), concord,
        het_fraction, qc_fraction, nr, passed
    ])

    print(
        f'{r.donor_id}: '
        f'match={concord:.2%}, '
        f'het={het_fraction:.2%}, '
        f'QC retention={qc_fraction:.2%}, '
        f'regulatory SNPs={nr}, '
        f'pass={passed}',
        flush=True
    )

    g = pd.DataFrame(rows, columns=GENOTYPE_COLUMNS)
    unique(g, ['donor_id', 'variant_id'], 'donor genotypes')

    a = pd.DataFrame(audit, columns=AUDIT_COLUMNS)

    write(g, genotype_file)
    write(a, audit_file)

    # Completion marker is written only after both TSVs
    # have been successfully generated.
    marker_tmp = marker.with_suffix('.tmp')
    marker_tmp.write_text(json.dumps(signature))
    marker_tmp.replace(marker)

    elapsed = time.monotonic() - started

    print(
        f'{r.donor_id}: saved {len(g):,} records '
        f'in {elapsed:.1f} seconds',
        flush=True
    )

    return r.donor_id


def main():
    started = time.monotonic()

    tasks = [
        SimpleNamespace(**r)
        for r in m.to_dict('records')
        if r['donor_id'] in by_donor
    ]

    if args.limit:
        tasks = tasks[:args.limit]

    print(
        f'Processing {len(tasks)} donors '
        f'with {args.workers} workers',
        flush=True
    )

    completed = 0

    with ProcessPoolExecutor(
        max_workers=args.workers,
        mp_context=mp.get_context('fork')
    ) as pool:

        futures = {
            pool.submit(process_donor, r): r.donor_id
            for r in tasks
        }

        for future in as_completed(futures):
            donor_id = future.result()
            completed += 1

            print(
                f'[{completed}/{len(tasks)}] '
                f'{donor_id} complete',
                flush=True
            )

    # Collect small donor-level QC tables.
    a = pd.concat([
        read(CACHE / r.donor_id / 'qc.tsv')
        for r in tasks
    ], ignore_index=True)

    # A benchmark must not overwrite the full pipeline
    # outputs with results from only a few donors.
    if args.limit:
        write(a, 'results/qc/xie/genotype_overlap_pilot.tsv')

        print(
            f'Pilot completed in '
            f'{time.monotonic() - started:.1f} seconds',
            flush=True
        )
        return

    write(a, 'results/qc/xie/genotype_overlap.tsv')

    passing = set(a.loc[a['pass'], 'donor_id'])

    if not passing:
        stop('No genotype donors passed QC')

    # Stream completed donor TSVs into the final file.
    # Never load the complete genotype table into RAM.
    output = Path('intermediate/v3/xie/phased_hets.tsv')
    temporary = output.with_suffix('.tsv.tmp')

    with open(temporary, 'w') as out:
        out.write('\t'.join(GENOTYPE_COLUMNS) + '\n')

        for r in tasks:
            if r.donor_id not in passing:
                continue

            path = CACHE / r.donor_id / 'genotypes.tsv'

            with open(path) as src:
                header = next(src).rstrip('\n').split('\t')

                if header != GENOTYPE_COLUMNS:
                    raise RuntimeError(f'Unexpected header: {path}')

                shutil.copyfileobj(src, out)

    temporary.replace(output)

    print(f'Passing donors: {len(passing)}/{len(tasks)}')
    print(f'Output: {output}')
    print(
        f'Total runtime: '
        f'{(time.monotonic() - started)/60:.2f} minutes',
        flush=True
    )


if __name__ == '__main__':
    main()
